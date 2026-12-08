library(shiny)
library(bslib)
library(ggplot2)
library(scales)

# ---- Data-generating mechanism ----------------------------------------------
make_covariates <- function(n, p1=.5, p2=.5, x3_mean=0, x3_sd=1) {
  data.frame(X1=rbinom(n,1,p1), X2=rbinom(n,1,p2), X3=rnorm(n,x3_mean,x3_sd))
}
linpred <- function(x, b1, b2) b1*x$X1 + b2*x$X2
calibrate_intercepts <- function(pC, rd, xref, b1, b2) {
  pT <- pC + rd
  if (!is.finite(pC) || !is.finite(pT) || pC<=0 || pC>=1 || pT<=0 || pT>=1)
    stop('Kontrollrisiko und Kontrollrisiko + RD müssen zwischen 0 und 1 liegen.')
  eta <- linpred(xref,b1,b2)
  c(b0c=uniroot(function(z) mean(plogis(z+eta))-pC,c(-20,20))$root,
    b0t=uniroot(function(z) mean(plogis(z+eta))-pT,c(-20,20))$root)
}
simulate_rct <- function(n,pC,rd,b1,b2,p1,p2) {
  xr <- make_covariates(40000,p1,p2)
  ints <- calibrate_intercepts(pC,rd,xr,b1,b2)
  x0 <- make_covariates(n,p1,p2); x1 <- make_covariates(n,p1,p2)
  y0 <- rbinom(n,1,plogis(ints['b0c']+linpred(x0,b1,b2)))
  y1 <- rbinom(n,1,plogis(ints['b0t']+linpred(x1,b1,b2)))
  dat <- rbind(transform(x0,A=0,Y=y0),transform(x1,A=1,Y=y1))
  list(data=dat, truth=c(RD=rd,RR=(pC+rd)/pC,
    `Marginal OR`=((pC+rd)/(1-pC-rd))/(pC/(1-pC))))
}
simulate_external <- function(n,pC,b1,b2,p1,p2,scenario,unobs_shift) {
  # Historical controls differ from the RCT according to the selected scenario.
  p2h <- if(scenario %in% c('Observed shift','Both shifts')) min(.95,max(.05,p2+.20)) else p2
  x3m <- if(scenario %in% c('Observed shift','Both shifts')) .60 else 0
  xh <- make_covariates(n,p1,p2h,x3m)
  xr <- make_covariates(40000,p1,p2)
  ints <- calibrate_intercepts(pC,0,xr,b1,b2)
  sh <- if(scenario %in% c('Unobserved shift','Both shifts')) unobs_shift else 0
  yh <- rbinom(n,1,plogis(ints['b0c']+sh+linpred(xh,b1,b2)))
  transform(xh,A=0,Y=yh)
}

# ---- Effect measures and g-computation --------------------------------------
effect_from_risks <- function(r1,r0,scale) {
  if(scale=='RD') return(r1-r0)
  if(scale=='RR') return(r1/r0)
  (r1/(1-r1))/(r0/(1-r0))
}
fit_logit <- function(dat,form) tryCatch(suppressWarnings(glm(form,data=dat,family=binomial())),error=function(e) NULL)
std_risks <- function(fit,dat) {
  d0<-dat; d1<-dat; d0$A<-0; d1$A<-1
  c(r0=mean(predict(fit,newdata=d0,type='response')),
    r1=mean(predict(fit,newdata=d1,type='response')))
}
gcomp_delta <- function(fit,dat,scale) {
  if(is.null(fit)) return(NULL)
  b<-coef(fit); V<-tryCatch(vcov(fit),error=function(e) NULL)
  if(is.null(V)||any(!is.finite(V))) return(NULL)
  d0<-dat; d1<-dat; d0$A<-0; d1$A<-1
  tt<-delete.response(terms(fit)); m0<-model.matrix(tt,d0); m1<-model.matrix(tt,d1)
  q0<-plogis(as.vector(m0%*%b)); q1<-plogis(as.vector(m1%*%b))
  r0<-mean(q0); r1<-mean(q1)
  g0<-colMeans(m0*as.vector(q0*(1-q0))); g1<-colMeans(m1*as.vector(q1*(1-q1)))
  if(scale=='RD') {est<-r1-r0; gr<-g1-g0}
  else if(scale=='RR') {est<-r1/r0; gr<-g1/r0-r1*g0/r0^2}
  else {est<-effect_from_risks(r1,r0,scale); gr<-est*(g1/(r1*(1-r1))-g0/(r0*(1-r0)))}
  vv<-as.numeric(t(gr)%*%V%*%gr)
  if(!is.finite(vv)||vv<=0) return(NULL)
  c(est=est,se=sqrt(vv))
}
gcomp_boot <- function(dat,scale,B,form=Y~A+score) {
  z<-rep(NA_real_,B)
  for(j in seq_len(B)) {
    dd<-do.call(rbind,lapply(split(dat,dat$A),function(x)x[sample.int(nrow(x),nrow(x),TRUE),,drop=FALSE]))
    ff<-fit_logit(dd,form)
    if(!is.null(ff)) {rr<-std_risks(ff,dd); z[j]<-effect_from_risks(rr['r1'],rr['r0'],scale)}
  }
  z<-z[is.finite(z)]
  if(length(z)<max(20,.6*B)) return(NULL)
  c(se=sd(z),lower=unname(quantile(z,.025)),upper=unname(quantile(z,.975)))
}

# Fit the external prognostic model in historical controls only. Predict in RCT.
add_external_score <- function(rct,hist) {
  fh<-fit_logit(hist,Y~X1+X2+X3)
  if(is.null(fh)) return(NULL)
  rct$score<-as.numeric(predict(fh,newdata=rct,type='response'))
  hist$score<-as.numeric(predict(fh,newdata=hist,type='response'))
  list(rct=rct,hist=hist,fit=fh)
}

# Propensity-score weights: historical controls weighted to resemble current RCT controls.
ps_weight_history <- function(rct,hist,cap=10) {
  cc<-rct[rct$A==0,c('X1','X2','X3')]; hh<-hist[,c('X1','X2','X3')]
  dd<-rbind(transform(cc,source=0),transform(hh,source=1))
  fp<-fit_logit(dd,source~X1+X2+X3)
  if(is.null(fp)) return(rep(1,nrow(hist)))
  ps<-pmin(.99,pmax(.01,predict(fp,newdata=hist,type='response')))
  # Density ratio f(RCT control)/f(historical) is inverse source odds.
  odds<-(1-ps)/ps
  w<-odds/mean(odds)
  pmin(cap,pmax(0,w))
}

# Fractional weighted counts; Kish ESS is reported as a diagnostic.
weighted_history_counts <- function(hist,w) {
  ess<-sum(w)^2/sum(w^2)
  # Rescale weights to their Kish ESS, so pseudo-count contribution is interpretable.
  ws<-w*(ess/sum(w))
  c(y=sum(ws*hist$Y),n=sum(ws),ess=ess)
}
post_prob_superiority <- function(yT,nT,yC,nC) {
  aT<-1+yT; bT<-1+nT-yT; aC<-1+yC; bC<-1+nC-yC
  tryCatch(integrate(function(x) dbeta(x,aT,bT)*pbeta(x,aC,bC),0,1,
                     subdivisions=100,rel.tol=1e-5)$value,error=function(e) NA_real_)
}

# ---- Analysis of one simulated RCT ------------------------------------------
analyse_trial <- function(rct,hist,scale,var_method,bootB,alpha,borrow,cap=10) {
  out<-list()
  # Unadjusted arm contrast
  yT<-sum(rct$Y[rct$A==1]); nT<-sum(rct$A==1)
  yC<-sum(rct$Y[rct$A==0]); nC<-sum(rct$A==0)
  rT<-yT/nT; rC<-yC/nC; eu<-effect_from_risks(rT,rC,scale)
  vT<-rT*(1-rT)/nT; vC<-rC*(1-rC)/nC
  seu<-if(scale=='RD') sqrt(vT+vC) else if(scale=='RR') abs(eu)*sqrt(vT/max(rT^2,1e-8)+vC/max(rC^2,1e-8)) else abs(eu)*sqrt(vT/max(rT^2*(1-rT)^2,1e-8)+vC/max(rC^2*(1-rC)^2,1e-8))
  out[['Unadjusted']]<-c(est=eu,se=seu)

  # Internal covariate adjustment and externally trained Super-Covariate.
  fi<-fit_logit(rct,Y~A+X1+X2+X3)
  if(!is.null(fi)) {
    ri<-std_risks(fi,rct); ei<-effect_from_risks(ri['r1'],ri['r0'],scale)
    vi<-gcomp_delta(fi,rct,scale)
    if(var_method=='Model-based delta (CPATE)' && !is.null(vi)) out[['Internal g-computation']]<-vi
    if(var_method=='Stratified bootstrap (MTE)') {
      # For a generic internal model bootstrap, use a score column equal to linear predictor.
      tmp<-rct
      # Refit the full baseline-adjusted model in each stratified bootstrap sample.
      fb<-gcomp_boot(tmp,scale,bootB,form=Y~A+X1+X2+X3)
      if(!is.null(fb)) out[['Internal g-computation']]<-c(est=ei,se=as.numeric(fb['se']))
    }
  }
  sc<-add_external_score(rct,hist)
  if(!is.null(sc)) {
    fe<-fit_logit(sc$rct,Y~A+score)
    if(!is.null(fe)) {
      re<-std_risks(fe,sc$rct); ee<-effect_from_risks(re['r1'],re['r0'],scale)
      ve<-gcomp_delta(fe,sc$rct,scale)
      if(var_method=='Model-based delta (CPATE)' && !is.null(ve)) out[['External Super-Covariate']]<-ve
      if(var_method=='Stratified bootstrap (MTE)') {
        fb<-gcomp_boot(sc$rct,scale,bootB)
        if(!is.null(fb)) out[['External Super-Covariate']]<-c(est=ee,se=as.numeric(fb['se']))
      }
    }
  }
  # PS-weighted fixed power-prior (FPP) Bayesian borrowing.
  w<-ps_weight_history(rct,hist,cap)
  hc<-weighted_history_counts(hist,w)
  yH<-hc['y']; nH<-hc['n']
  p0<-post_prob_superiority(yT,nT,yC,nC)
  p1<-post_prob_superiority(yT,nT,yC+borrow*yH,nC+borrow*nH)
  out[['Bayesian: no borrowing']]<-c(prob=max(p0,1-p0),ess=0)
  out[['Bayesian: PS-weighted FPP']]<-c(prob=max(p1,1-p1),ess=hc['ess'])
  list(estimates=out,ps_ess=as.numeric(hc['ess']),p_fpp=max(p1,1-p1),p_noborrow=max(p0,1-p0))
}

# Calibrate posterior-superiority cut-off under H0 using independent simulations.
calibrate_cutoff <- function(n,nsim,pC,b1,b2,p1,p2,scenario,unobs,borrow,cap,alpha,seed) {
  set.seed(seed+100000+n)
  pp<-rep(NA_real_,nsim)
  for(i in seq_len(nsim)) {
    rr<-simulate_rct(n,pC,0,b1,b2,p1,p2)$data
    hh<-simulate_external(max(2*n,100),pC,b1,b2,p1,p2,scenario,unobs)
    aa<-analyse_trial(rr,hh,'RD','Model-based delta (CPATE)',0,.05,borrow,cap)
    pp[i]<-aa$p_fpp
  }
  pp<-pp[is.finite(pp)]
  if(length(pp)<max(30,.5*nsim)) return(1)
  as.numeric(quantile(pp,1-alpha,names=FALSE,type=8))
}

# Find the minimum discount required to cross the calibrated efficacy threshold,
# and the largest discount retaining the decision. This is an FPP analogue,
# not a Robust-MAP/tipmap implementation.
fpp_tipping <- function(rct,hist,cutoff,cap,grid=seq(0,1,.05)) {
  yT<-sum(rct$Y[rct$A==1]); nT<-sum(rct$A==1)
  yC<-sum(rct$Y[rct$A==0]); nC<-sum(rct$A==0)
  w<-ps_weight_history(rct,hist,cap); hc<-weighted_history_counts(hist,w)
  pr0<-vapply(grid,function(a)post_prob_superiority(yT,nT,yC+a*hc['y'],nC+a*hc['n']),numeric(1))
  pr<-pmax(pr0,1-pr0)
  hit<-which(pr>cutoff)
  c(min_discount=if(length(hit)) min(grid[hit]) else NA_real_,
    max_discount=if(length(hit)) max(grid[hit]) else NA_real_)
}

# ---- Simulation engine -------------------------------------------------------
run_simulation <- function(ns,nsim,ncal,pC,rd,b1,b2,p1,p2,scale,var_method,bootB,
                           alpha,borrow,scenario,cal_scenario,unobs,cap,seed) {
  set.seed(seed)
  raw_list<-list(); tip_list<-list(); cal_list<-list(); k<-1
  for(n in ns) {
    cutoff<-calibrate_cutoff(n,ncal,pC,b1,b2,p1,p2,cal_scenario,unobs,borrow,cap,alpha,seed)
    cutoff_nb<-calibrate_cutoff(n,ncal,pC,b1,b2,p1,p2,cal_scenario,unobs,0,cap,alpha,seed+7919)
    cal_list[[as.character(n)]]<-c(FPP=cutoff,NoBorrow=cutoff_nb)
    for(i in seq_len(nsim)) {
      rr<-simulate_rct(n,pC,rd,b1,b2,p1,p2)
      hh<-simulate_external(max(2*n,100),pC,b1,b2,p1,p2,scenario,unobs)
      aa<-analyse_trial(rr$data,hh,scale,var_method,bootB,alpha,borrow,cap)
      truth<-rr$truth[scale]
      for(m in names(aa$estimates)) {
        z<-aa$estimates[[m]]
        if(m %in% c('Bayesian: no borrowing','Bayesian: PS-weighted FPP')) {
          decision_cutoff<-if(m=='Bayesian: no borrowing') cutoff_nb else cutoff
          reject<-is.finite(z['prob']) && z['prob']>decision_cutoff
          est<-if(m=='Bayesian: no borrowing') NA_real_ else NA_real_
          se<-NA_real_
        } else {
          est<-as.numeric(z['est']); se<-as.numeric(z['se'])
          null_effect<-if(scale=='RD') 0 else 1
          crit<-if(is.finite(se)&&se>0) abs((est-null_effect)/se)>qnorm(1-alpha/2) else NA
          reject<-isTRUE(crit)
        }
        raw_list[[k]]<-data.frame(n=n,sim=i,method=m,estimate=est,se=se,
          reject=as.numeric(reject),truth=as.numeric(truth),ps_ess=aa$ps_ess,
          posterior_prob=if(m %in% c('Bayesian: no borrowing','Bayesian: PS-weighted FPP')) as.numeric(z['prob']) else NA_real_)
        k<-k+1
      }
      tp<-fpp_tipping(rr$data,hh,cutoff,cap)
      tip_list[[length(tip_list)+1]]<-data.frame(n=n,sim=i,
        efficacy_min_discount=tp['min_discount'],decision_max_discount=tp['max_discount'])
    }
  }
  raw<-do.call(rbind,raw_list); tips<-do.call(rbind,tip_list)
  # Paired, replicate-level precision metrics versus the unadjusted estimator.
  ref<-raw[raw$method=='Unadjusted',c('n','sim','se')]; names(ref)[3]<-'se_ref'
  raw<-merge(raw,ref,by=c('n','sim'),all.x=TRUE)
  raw$ESSI<-ifelse(is.finite(raw$se)&raw$se>0&raw$se_ref>0,(raw$se_ref^2/raw$se^2)-1,NA_real_)
  raw$Delta_CI<-ifelse(is.finite(raw$se)&raw$se>0&raw$se_ref>0,1-raw$se/raw$se_ref,NA_real_)
  safe_mean<-function(x)if(any(is.finite(x)))mean(x,na.rm=TRUE) else NA_real_
  summ<-do.call(rbind,lapply(split(raw,list(raw$n,raw$method),drop=TRUE),function(d){
    ee<-d$estimate[is.finite(d$estimate)]; tr<-unique(d$truth)[1]
    data.frame(n=d$n[1],method=d$method[1],rejection=mean(d$reject,na.rm=TRUE),
      bias=if(length(ee))mean(ee)-tr else NA_real_,rmse=if(length(ee))sqrt(mean((ee-tr)^2)) else NA_real_,
      ESSI=safe_mean(d$ESSI),Delta_CI=safe_mean(d$Delta_CI),
      mean_se=safe_mean(d$se),mean_ps_ess=safe_mean(d$ps_ess),
      mcse=sqrt(mean(d$reject,na.rm=TRUE)*(1-mean(d$reject,na.rm=TRUE))/sum(!is.na(d$reject))))
  }))
  ts<-aggregate(cbind(efficacy_min_discount,decision_max_discount)~n,tips,
                function(x)if(all(is.na(x)))NA_real_ else mean(x,na.rm=TRUE))
  summ<-merge(summ,ts,by='n',all.x=TRUE)
  summ$calibrated_cutoff<-vapply(summ$n,function(nn)unname(cal_list[[as.character(nn)]]['FPP']),numeric(1))
  summ$calibrated_cutoff_no_borrow<-vapply(summ$n,function(nn)unname(cal_list[[as.character(nn)]]['NoBorrow']),numeric(1))
  list(raw=raw,summary=summ,tipping=tips,calibration=cal_list)
}

# ---- UI ----------------------------------------------------------------------
ui<-page_sidebar(
  title='Binary endpoints | Covariate adjustment and external borrowing – v7',
  sidebar=sidebar(width=390,
    accordion(
      accordion_panel('1. Data-generating mechanism',
        numericInput('pC','Marginal control response rate',.20,.02,.90,.01),
        numericInput('rd','Marginal risk difference',.15,-.80,.80,.01),
        selectInput('prognosis','Prognostic strength (X1 and X2)',c('None: OR 1.0'='1','Moderate: OR 1.5'='1.5','Strong: OR 3.0'='3'),selected='1.5'),
        numericInput('pX1','RCT prevalence X1',.50,.05,.95,.05),
        numericInput('pX2','RCT prevalence X2',.50,.05,.95,.05),
        helpText('X1/X2 are binary prognostic covariates. X3 is continuous and non-prognostic; it is included to create an observed covariate shift.')
      ),
      accordion_panel('2. External controls and borrowing',
        selectInput('scenario','Historical-control scenario',c('Compatible','Observed shift','Unobserved shift','Both shifts')),
        selectInput('cal_scenario','H0 calibration reference',c('Compatible external controls (reference)'='Compatible','Current selected shift scenario (oracle)'='current')),
        sliderInput('unobs','Unobserved historical logit shift',-1.5,1.5,.5,.05),
        sliderInput('borrow','FPP discount a',0,1,.5,.05),
        sliderInput('cap','Maximum PS weight',2,20,10,1),
        helpText('Historical X2 prevalence is shifted and X3 mean is shifted in observed-shift scenarios. Unobserved shift acts directly on the historical outcome logit.')
      ),
      accordion_panel('3. Estimand and inference',
        selectInput('scale','Marginal effect measure',c('Risk Difference'='RD','Risk Ratio'='RR','Marginal Odds Ratio'='Marginal OR')),
        selectInput('variance_method','G-computation variance / inference',c('Model-based delta (CPATE)','Stratified bootstrap (MTE)')),
        helpText('The external Super-Covariate is trained on historical controls only and then applied to RCT participants. It is not the same as a fully specified MAP/Robust-MAP model.')
      ),
      accordion_panel('4. Simulation',
        textInput('ns','RCT sample size per arm','30,60,90,120'),
        numericInput('nsim','Evaluation Monte-Carlo replicates',200,50,3000,50),
        numericInput('ncal','Independent H0 calibration replicates',200,50,2000,50),
        numericInput('bootB','Bootstrap replicates',40,20,300,10),
        numericInput('alpha','Frequentist two-sided alpha',.05,.001,.20,.005),
        numericInput('seed','Random seed',20261208,1,1e9,1),
        actionButton('run','Run simulation',class='btn-primary w-100')
      )
    )
  ),
  navset_card_tab(
    nav_panel('Graphical abstract',
      card(card_header('Simulation architecture'),
        fluidRow(
          column(4,card(card_header('RCT'),p(strong('Randomized trial')),p('X1 / X2 prognostic; X3 non-prognostic'),p('Treatment effect defined on marginal risk scale'))),
          column(4,card(card_header('External controls'),p(strong('Historical cohort')),p('Compatible / observed / unobserved / combined shifts'),p('Train prognostic score; estimate source propensity'))),
          column(4,card(card_header('Analysis'),p(strong('Compare methods')),p('Unadjusted / internal g-computation / external Super-Covariate'),p('PS-weighted FPP + calibrated decision + tipping point')))
        ),
        p('Precision is summarized using ESSI and ΔCI. Bayesian borrowing is an FPP benchmark; the tipping-point calculation is an FPP analogue and does not invoke the tipmap package.')
      )
    ),
    nav_panel('Results',
      layout_columns(
        card(card_header('Power / Type-I error'),plotOutput('power',height='330px')),
        card(card_header('Bias'),plotOutput('bias',height='330px')),
        col_widths=c(7,5)
      ),
      layout_columns(
        card(card_header('ESSI and ΔCI'),plotOutput('precision',height='330px')),
        card(card_header('FPP tipping-point sensitivity'),plotOutput('tipping',height='330px')),
        col_widths=c(6,6)
      ),
      card(card_header('Performance summary'),tableOutput('summary'))
    ),
    nav_panel('Interpretation',uiOutput('interpretation'))
  )
)

server<-function(input,output,session){
  result<-eventReactive(input$run,{
    ns<-sort(unique(suppressWarnings(as.integer(trimws(strsplit(input$ns,',',fixed=TRUE)[[1]])))))
    validate(need(length(ns)>0&&!anyNA(ns)&&all(ns>=10),'Bitte gültige Fallzahlen (mindestens 10 pro Arm) eingeben.'))
    validate(need(input$pC+input$rd>0.001&&input$pC+input$rd<.999,'Kontrollrisiko + RD muss zwischen 0 und 1 liegen.'))
    b<-rep(log(as.numeric(input$prognosis)),2)
    withProgress(message='Simulation und unabhängige H0-Kalibrierung',value=0,{
      cal_scenario<-if(input$cal_scenario=='current') input$scenario else 'Compatible'
      run_simulation(ns,input$nsim,input$ncal,input$pC,input$rd,b[1],b[2],input$pX1,input$pX2,
        input$scale,input$variance_method,input$bootB,input$alpha,input$borrow,input$scenario,cal_scenario,
        input$unobs,input$cap,input$seed)
    })
  })
  dsum<-reactive({req(result());result()$summary})
  output$power<-renderPlot({d<-dsum();ggplot(d,aes(n,rejection,color=method,group=method))+geom_line()+geom_point()+geom_hline(yintercept=input$alpha,linetype=2)+scale_y_continuous(limits=c(0,1),labels=percent_format())+labs(x='Patients per arm',y='Rejection probability',color=NULL)+theme_minimal()+theme(legend.position='bottom')})
  output$bias<-renderPlot({d<-dsum();ggplot(d,aes(n,bias,color=method,group=method))+geom_hline(yintercept=0,linetype=2)+geom_line()+geom_point()+labs(x='Patients per arm',y='Monte-Carlo bias',color=NULL)+theme_minimal()+theme(legend.position='bottom')})
  output$precision<-renderPlot({d<-dsum();dd<-d[d$method%in%c('Internal g-computation','External Super-Covariate'),];d1<-data.frame(n=dd$n,method=dd$method,metric='ESSI',value=dd$ESSI);d2<-data.frame(n=dd$n,method=dd$method,metric='ΔCI',value=dd$Delta_CI);dl<-rbind(d1,d2);ggplot(dl,aes(n,value,color=method,group=method))+geom_hline(yintercept=0,linetype=2)+geom_line()+geom_point()+facet_wrap(~metric,scales='free_y',ncol=2)+scale_y_continuous(labels=percent_format())+labs(x='Patients per arm',y='Relative gain',color=NULL)+theme_minimal()+theme(legend.position='bottom')})
  output$tipping<-renderPlot({req(result());d<-result()$tipping;ggplot(d,aes(efficacy_min_discount))+geom_histogram(binwidth=.05, boundary=0,na.rm=TRUE)+scale_x_continuous(limits=c(0,1),breaks=seq(0,1,.2))+labs(x='Minimum FPP discount a needed for efficacy decision',y='Number of simulated trials')+theme_minimal()})
  output$summary<-renderTable({d<-dsum();d<-d[,c('n','method','rejection','bias','rmse','ESSI','Delta_CI','mean_se','mean_ps_ess','efficacy_min_discount','decision_max_discount','calibrated_cutoff','calibrated_cutoff_no_borrow','mcse')];names(d)<-c('n/arm','Method','Rejection','Bias','RMSE','ESSI','ΔCI','Mean SE','Mean PS-ESS','Efficacy TP (min a)','Decision TP (max a)','FPP H0 cutoff','No-borrow H0 cutoff','MCSE');d},digits=3,striped=TRUE,hover=TRUE)
  output$interpretation<-renderUI({tagList(
    h4('Estimand and g-computation'),
    p(if(input$variance_method=='Model-based delta (CPATE)') 'Model-based delta inference conditions on the empirical RCT covariate distribution (CPATE-style).' else 'Stratified bootstrap resamples within randomized arms and incorporates variability in the empirical covariate distribution (MTE-oriented).'),
    p('RD and RR are collapsible under standard conditions; the marginal OR is not. All adjusted estimates are obtained by standardizing predicted risks under A=0 and A=1, rather than interpreting the conditional logistic treatment coefficient as a marginal effect.'),
    h4('External Super-Covariate and borrowing'),
    p('The prognostic model is fitted only in historical controls. Its predicted control risk is then used as a single baseline score in the RCT outcome model. The score may be misspecified or poorly transportable when historical outcome relationships differ.'),
    p('Historical controls are weighted by inverse odds of source membership to align their measured covariates with current RCT controls. The FPP uses fractional weighted historical counts, discounted by a. Kish ESS is reported as a diagnostic. Weighting cannot remove unobserved outcome shifts.'),
    h4('ESSI, ΔCI and tipping point'),
    p(HTML('ESSI = SE(reference)<sup>2</sup> / SE(adjusted)<sup>2</sup> − 1; ΔCI = 1 − SE(adjusted) / SE(reference). Both are computed per replicate against the unadjusted estimator and then averaged.')),
    p('The FPP efficacy tipping point is the smallest discount a on a 0–1 grid at which the two-sided posterior evidence max{P(pT>pC), P(pT<pC)} crosses the independently calibrated H0 threshold. The decision tipping point is the largest discount retaining that decision. These are FPP-specific sensitivity summaries, not outputs from the Robust-MAP tipmap package.'),
    p('The H0 cutoff is calibrated independently for each sample size. The calibration reference can be compatible external controls (reference calibration) or the currently selected shift scenario (oracle calibration). The evaluation simulations use the selected scenario. Under RD=0 the rejection probability is an empirical Type-I-error assessment.'),
    p('Caution: calibration uses a finite Monte-Carlo sample; increase calibration replicates for stable tail quantiles. The app is a simulation prototype and does not implement MAP/Robust MAP, a fully Bayesian covariate-adjusted model, or a formal regulatory analysis.')
  )})
}

shinyApp(ui,server)
