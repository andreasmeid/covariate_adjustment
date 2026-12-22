library(shiny)
library(bslib)
library(ggplot2)
library(scales)

# -----------------------------------------------------------------------------
# 1. Structure-preserving binary DGM calibration
# -----------------------------------------------------------------------------
# X1 ~ Bernoulli(0.30), X2 ~ N(0,1), independent.
# h(X) = (X1, X2, X1*X2^2)'
# v_hom = (0.6, 0.4, 0.25); v_het = (0, -1.1, 0).
# A common lambda scales both arm-specific score directions; separate
# intercepts are calibrated to preserve marginal risks mu0 and mu1.

V_HOM <- c(0.60, 0.40, 0.25)
V_HET <- c(0.00, -1.10, 0.00)

make_covariates <- function(n, p_x1 = 0.30, mean_x2 = 0, sd_x2 = 1) {
  x1 <- rbinom(n, 1, p_x1)
  x2 <- rnorm(n, mean_x2, sd_x2)
  data.frame(X1 = x1, X2 = x2, X12sq = x1 * x2^2)
}

feature_matrix <- function(dat) {
  cbind(X1 = dat$X1, X2 = dat$X2, X1X2sq = dat$X1 * dat$X2^2)
}

calibrate_alpha <- function(eta, lambda, mu) {
  uniroot(function(a) mean(plogis(a + lambda * eta)) - mu,
          interval = c(-100, 100), tol = 1e-9)$root
}

relative_mps <- function(eta, lambda, mu) {
  a <- calibrate_alpha(eta, lambda, mu)
  pp <- plogis(a + lambda * eta)
  mean((pp - mu)^2) / (mu * (1 - mu))
}

calibrate_dgm <- function(mu0, mu1, target_mps, xref) {
  H <- feature_matrix(xref)
  eta0 <- as.vector(H %*% V_HOM)
  eta1 <- as.vector(H %*% (V_HOM + V_HET))
  # With the continuous X2 score, the limiting relative MPS is 1.
  max_mps <- 1
  target <- min(target_mps, max_mps * 0.995)
  if (target <= 1e-10) lambda <- 0 else {
    upper <- 1
    while (relative_mps(eta0, upper, mu0) < target && upper < 100) upper <- upper * 2
    lambda <- uniroot(function(z) relative_mps(eta0, z, mu0) - target,
                      interval = c(0, upper), tol = 1e-7)$root
  }
  a0 <- calibrate_alpha(eta0, lambda, mu0)
  a1 <- calibrate_alpha(eta1, lambda, mu1)
  list(lambda = lambda, alpha0 = a0, alpha1 = a1,
       mps0 = relative_mps(eta0, lambda, mu0),
       mps1 = relative_mps(eta1, lambda, mu1),
       max_mps0 = max_mps)
}

make_dgm_parameters <- function(mu0, mu1, target_mps, seed_ref = 991) {
  set.seed(seed_ref)
  xref <- make_covariates(50000, 0.30, 0, 1)
  calibrate_dgm(mu0, mu1, target_mps, xref)
}

simulate_rct <- function(n, mu0, mu1, pars, null_type = "Weak marginal") {
  x0 <- make_covariates(n)
  x1 <- make_covariates(n)
  h0 <- feature_matrix(x0); h1 <- feature_matrix(x1)
  p0 <- plogis(pars$alpha0 + pars$lambda * as.vector(h0 %*% V_HOM))
  if (null_type == "Sharp") {
    # Sharp null: identical conditional risk function in both randomized arms.
    p1 <- plogis(pars$alpha0 + pars$lambda * as.vector(h1 %*% V_HOM))
  } else {
    # Alternative / weak marginal null: treatment-specific prognostic direction.
    p1 <- plogis(pars$alpha1 + pars$lambda * as.vector(h1 %*% (V_HOM + V_HET)))
  }
  d0 <- transform(x0, A = 0, Y = rbinom(n, 1, p0))
  d1 <- transform(x1, A = 1, Y = rbinom(n, 1, p1))
  list(data = rbind(d0, d1), truth = c(RD = mu1 - mu0, RR = mu1 / mu0,
       `Marginal OR` = (mu1 / (1 - mu1)) / (mu0 / (1 - mu0))))
}

simulate_external <- function(n, pars, mu0, scenario,
                              x1_shift = 0.20, x2_mean_shift = 0.50,
                              unobs_shift = 0.50) {
  observed <- scenario %in% c("Observed shift", "Both shifts")
  unobserved <- scenario %in% c("Unobserved shift", "Both shifts")
  p_hist <- min(0.95, max(0.05, 0.30 + if (observed) x1_shift else 0))
  m_hist <- if (observed) x2_mean_shift else 0
  hh <- make_covariates(n, p_hist, m_hist, 1)
  H <- feature_matrix(hh)
  shift <- if (unobserved) unobs_shift else 0
  ph <- plogis(pars$alpha0 + shift + pars$lambda * as.vector(H %*% V_HOM))
  transform(hh, A = 0, Y = rbinom(n, 1, ph))
}

# -----------------------------------------------------------------------------
# 2. Effect measures and g-computation
# -----------------------------------------------------------------------------
effect_from_risks <- function(r1, r0, scale) {
  if (scale == "RD") return(r1 - r0)
  if (scale == "RR") return(r1 / r0)
  (r1 / (1 - r1)) / (r0 / (1 - r0))
}

fit_logit <- function(dat, formula) {
  tryCatch(suppressWarnings(glm(formula, data = dat, family = binomial())),
           error = function(e) NULL)
}

std_risks <- function(fit, dat) {
  d0 <- dat; d1 <- dat; d0$A <- 0; d1$A <- 1
  c(r0 = mean(predict(fit, newdata = d0, type = "response")),
    r1 = mean(predict(fit, newdata = d1, type = "response")))
}

gcomp_delta <- function(fit, dat, scale) {
  if (is.null(fit)) return(NULL)
  b <- coef(fit); V <- tryCatch(vcov(fit), error = function(e) NULL)
  if (is.null(V) || any(!is.finite(V))) return(NULL)
  d0 <- dat; d1 <- dat; d0$A <- 0; d1$A <- 1
  tt <- delete.response(terms(fit))
  m0 <- model.matrix(tt, d0); m1 <- model.matrix(tt, d1)
  q0 <- plogis(as.vector(m0 %*% b)); q1 <- plogis(as.vector(m1 %*% b))
  r0 <- mean(q0); r1 <- mean(q1)
  g0 <- colMeans(m0 * as.vector(q0 * (1 - q0)))
  g1 <- colMeans(m1 * as.vector(q1 * (1 - q1)))
  if (scale == "RD") { est <- r1 - r0; gr <- g1 - g0 }
  else if (scale == "RR") { est <- r1 / r0; gr <- g1 / r0 - r1 * g0 / r0^2 }
  else { est <- effect_from_risks(r1, r0, scale)
         gr <- est * (g1 / (r1 * (1-r1)) - g0 / (r0 * (1-r0))) }
  vv <- as.numeric(t(gr) %*% V %*% gr)
  if (!is.finite(vv) || vv <= 0) return(NULL)
  c(est = est, se = sqrt(vv))
}

gcomp_boot <- function(dat, scale, B, formula) {
  vals <- rep(NA_real_, B)
  for (j in seq_len(B)) {
    dd <- do.call(rbind, lapply(split(dat, dat$A), function(z)
      z[sample.int(nrow(z), nrow(z), replace = TRUE), , drop = FALSE]))
    ff <- fit_logit(dd, formula)
    if (!is.null(ff)) {
      rr <- std_risks(ff, dd)
      vals[j] <- effect_from_risks(rr["r1"], rr["r0"], scale)
    }
  }
  vals <- vals[is.finite(vals)]
  if (length(vals) < max(20, 0.6 * B)) return(NULL)
  c(se = sd(vals))
}

# External prognostic score: trained only in historical controls.
add_external_score <- function(rct, hist) {
  fh <- fit_logit(hist, Y ~ X1 + X2 + I(X1 * X2^2))
  if (is.null(fh)) return(NULL)
  rct$score <- as.numeric(predict(fh, newdata = rct, type = "response"))
  list(rct = rct, fit = fh)
}

# Density-ratio weighting: reweight historical controls toward RCT controls.
ps_weight_history <- function(rct, hist, cap = 10) {
  cc <- rct[rct$A == 0, c("X1", "X2")]
  hh <- hist[, c("X1", "X2")]
  dd <- rbind(transform(cc, source = 0), transform(hh, source = 1))
  fp <- fit_logit(dd, source ~ X1 + X2)
  if (is.null(fp)) return(rep(1, nrow(hist)))
  ps <- pmin(0.99, pmax(0.01, predict(fp, newdata = hist, type = "response")))
  odds <- (1 - ps) / ps
  w <- odds / mean(odds)
  pmin(cap, pmax(0, w))
}

weighted_history_counts <- function(hist, w) {
  ess <- sum(w)^2 / sum(w^2)
  ws <- w * (ess / sum(w))
  c(y = sum(ws * hist$Y), n = sum(ws), ess = ess)
}

post_prob_superiority <- function(yT, nT, yC, nC) {
  aT <- 1 + yT; bT <- 1 + nT - yT
  aC <- 1 + yC; bC <- 1 + nC - yC
  tryCatch(integrate(function(x) dbeta(x, aT, bT) * pbeta(x, aC, bC),
                     0, 1, subdivisions = 80, rel.tol = 2e-5)$value,
           error = function(e) NA_real_)
}

# Posterior-mean plug-in estimate on the requested marginal effect scale.
# The arm-specific risks are posterior means under the Beta(1,1) benchmark.
posterior_mean_effect <- function(yT, nT, yC, nC, scale,
                                  hist_y = 0, hist_n = 0, discount = 0) {
  rT <- (1 + yT) / (2 + nT)
  rC <- (1 + yC + discount * hist_y) /
        (2 + nC + discount * hist_n)
  as.numeric(effect_from_risks(rT, rC, scale))
}

# -----------------------------------------------------------------------------
# 3. Analysis of one trial
# -----------------------------------------------------------------------------
analyse_trial <- function(rct, hist, scale, variance_method, bootB, alpha,
                          borrow, cap, do_internal, do_external, do_bayes, do_nb = FALSE) {
  out <- list()
  yT <- sum(rct$Y[rct$A == 1]); nT <- sum(rct$A == 1)
  yC <- sum(rct$Y[rct$A == 0]); nC <- sum(rct$A == 0)
  rT <- yT / nT; rC <- yC / nC
  eu <- effect_from_risks(rT, rC, scale)
  vT <- rT * (1-rT) / nT; vC <- rC * (1-rC) / nC
  seu <- if (scale == "RD") sqrt(vT + vC) else if (scale == "RR")
    abs(eu) * sqrt(vT / max(rT^2, 1e-8) + vC / max(rC^2, 1e-8)) else
    abs(eu) * sqrt(vT / max(rT^2*(1-rT)^2, 1e-8) + vC / max(rC^2*(1-rC)^2, 1e-8))
  out[["Unadjusted"]] <- c(est = eu, se = seu)

  # Correctly specified internal working model includes treatment interactions.
  if (do_internal) {
    fi <- fit_logit(rct, Y ~ A * (X1 + X2 + I(X1 * X2^2)))
    if (!is.null(fi)) {
      rr <- std_risks(fi, rct)
      ei <- effect_from_risks(rr["r1"], rr["r0"], scale)
      if (variance_method == "Model-based delta (CPATE)") {
        vi <- gcomp_delta(fi, rct, scale)
        if (!is.null(vi)) out[["Internal g-computation"]] <- vi
      } else {
        fb <- gcomp_boot(rct, scale, bootB, Y ~ A * (X1 + X2 + I(X1 * X2^2)))
        if (!is.null(fb)) out[["Internal g-computation"]] <- c(est = ei, se = fb["se"])
      }
    }
  }

  if (do_external) {
    sc <- add_external_score(rct, hist)
    if (!is.null(sc)) {
      fe <- fit_logit(sc$rct, Y ~ A * score)
      if (!is.null(fe)) {
        re <- std_risks(fe, sc$rct)
        ee <- effect_from_risks(re["r1"], re["r0"], scale)
        if (variance_method == "Model-based delta (CPATE)") {
          ve <- gcomp_delta(fe, sc$rct, scale)
          if (!is.null(ve)) out[["External Super-Covariate"]] <- ve
        } else {
          # Bootstrap RCT participants; the external score model is held fixed.
          fb <- gcomp_boot(sc$rct, scale, bootB, Y ~ A * score)
          if (!is.null(fb)) out[["External Super-Covariate"]] <- c(est = ee, se = fb["se"])
        }
      }
    }
  }

  ps_ess <- NA_real_; p_fpp <- p_nb <- NA_real_
  if (do_bayes || do_nb) {
    w <- ps_weight_history(rct, hist, cap)
    hc <- weighted_history_counts(hist, w)
    ps_ess <- as.numeric(hc["ess"])
    p0 <- post_prob_superiority(yT, nT, yC, nC)
    p1 <- post_prob_superiority(yT, nT, yC + borrow * hc["y"], nC + borrow * hc["n"])
    p_nb <- max(p0, 1-p0); p_fpp <- max(p1, 1-p1)
    e_nb <- posterior_mean_effect(yT, nT, yC, nC, scale)
    e_fpp <- posterior_mean_effect(yT, nT, yC, nC, scale,
                                   hist_y = hc["y"], hist_n = hc["n"],
                                   discount = borrow)
    if (do_nb) out[["Bayesian: no borrowing"]] <- c(prob = p_nb, est = e_nb, se = NA_real_, ess = 0)
    if (do_bayes) out[["Bayesian: PS-weighted FPP"]] <- c(prob = p_fpp, est = e_fpp, se = NA_real_, ess = ps_ess)
  }
  list(estimates = out, ps_ess = ps_ess, p_fpp = p_fpp, p_noborrow = p_nb)
}

# Efficient H0 calibration: one simulation loop produces both FPP and no-borrow
# posterior-evidence distributions; no frequentist g-computation is fitted.
calibrate_cutoffs <- function(n, ncal, mu0, pars, scenario, x1_shift,
                              x2_mean_shift, unobs_shift, borrow, cap,
                              alpha, seed, h0_type = "Weak marginal") {
  set.seed(seed + 100003L + n)
  p_fpp <- p_nb <- rep(NA_real_, ncal)
  # Match the evaluation null: weak marginal or sharp conditional null.
  pars_h0 <- pars
  if (h0_type == "Weak marginal") {
    xref0 <- make_covariates(50000, 0.30, 0, 1)
    eta1_h0 <- as.vector(feature_matrix(xref0) %*% (V_HOM + V_HET))
    pars_h0$alpha1 <- calibrate_alpha(eta1_h0, pars$lambda, mu0)
  } else {
    pars_h0$alpha1 <- pars_h0$alpha0
  }
  for (i in seq_len(ncal)) {
    rr <- simulate_rct(n, mu0, mu0, pars_h0, null_type = h0_type)$data
    hh <- simulate_external(max(2*n, 100), pars, mu0, scenario,
                            x1_shift, x2_mean_shift, unobs_shift)
    yT <- sum(rr$Y[rr$A == 1]); nT <- sum(rr$A == 1)
    yC <- sum(rr$Y[rr$A == 0]); nC <- sum(rr$A == 0)
    p0 <- post_prob_superiority(yT, nT, yC, nC)
    p_nb[i] <- max(p0, 1-p0)
    w <- ps_weight_history(rr, hh, cap)
    hc <- weighted_history_counts(hh, w)
    p1 <- post_prob_superiority(yT, nT, yC + borrow*hc["y"], nC + borrow*hc["n"])
    p_fpp[i] <- max(p1, 1-p1)
  }
  q <- function(z) {
    z <- z[is.finite(z)]
    if (length(z) < max(30, 0.5*ncal)) return(1)
    as.numeric(quantile(z, 1-alpha, names = FALSE, type = 8))
  }
  c(FPP = q(p_fpp), NoBorrow = q(p_nb))
}

fpp_tipping <- function(rct, hist, cutoff, cap, grid = seq(0, 1, 0.1)) {
  yT <- sum(rct$Y[rct$A == 1]); nT <- sum(rct$A == 1)
  yC <- sum(rct$Y[rct$A == 0]); nC <- sum(rct$A == 0)
  w <- ps_weight_history(rct, hist, cap)
  hc <- weighted_history_counts(hist, w)
  pr <- vapply(grid, function(a) {
    p <- post_prob_superiority(yT, nT, yC + a*hc["y"], nC + a*hc["n"])
    max(p, 1-p)
  }, numeric(1))
  hit <- which(pr > cutoff)
  c(min_discount = if (length(hit)) min(grid[hit]) else NA_real_,
    max_discount = if (length(hit)) max(grid[hit]) else NA_real_)
}

# -----------------------------------------------------------------------------
# 4. Simulation engine
# -----------------------------------------------------------------------------
run_simulation <- function(ns, nsim, ncal, mu0, mu1, target_mps, scale,
                           variance_method, bootB, alpha, borrow, scenario,
                           cal_scenario, x1_shift, x2_mean_shift, unobs_shift,
                           cap, do_internal, do_external, do_bayes,
                           do_tipping, seed, h0_type = "Weak marginal", do_nb = FALSE) {
  pars <- make_dgm_parameters(mu0, mu1, target_mps, seed + 17)
  set.seed(seed)
  raw_list <- list(); tip_list <- list(); cal_list <- list(); k <- 1
  for (n in ns) {
    if (do_bayes || do_nb) {
      cal_use <- if (cal_scenario == "current") scenario else "Compatible"
      cal_list[[as.character(n)]] <- calibrate_cutoffs(n, ncal, mu0, pars,
        cal_use, x1_shift, x2_mean_shift, unobs_shift, borrow, cap, alpha, seed,
        h0_type = h0_type)
    }
    for (scenario_type in c("H0", "Alternative")) {
      mu1_use <- if (scenario_type == "H0") mu0 else mu1
      pars_use <- pars
      if (scenario_type == "H0") {
        if (h0_type == "Weak marginal") {
          # Preserve treatment-specific prognostic heterogeneity, but calibrate
          # the treatment intercept to the same marginal risk as the control.
          xref0 <- make_covariates(50000, 0.30, 0, 1)
          eta1_h0 <- as.vector(feature_matrix(xref0) %*% (V_HOM + V_HET))
          pars_use$alpha1 <- calibrate_alpha(eta1_h0, pars$lambda, mu0)
        } else {
          pars_use$alpha1 <- pars_use$alpha0
        }
      }
      for (i in seq_len(nsim)) {
        rr <- simulate_rct(n, mu0, mu1_use, pars_use,
          null_type = if (scenario_type == "H0") h0_type else "Weak marginal")
        hh <- if (do_external || do_bayes || do_nb) {
          simulate_external(max(2*n, 100), pars, mu0, scenario,
                            x1_shift, x2_mean_shift, unobs_shift)
        } else NULL
        aa <- analyse_trial(rr$data, hh, scale, variance_method, bootB, alpha,
                            borrow, cap, do_internal, do_external, do_bayes, do_nb)
        truth <- as.numeric(rr$truth[scale])
        for (m in names(aa$estimates)) {
          z <- aa$estimates[[m]]
          is_bayes <- m %in% c("Bayesian: no borrowing", "Bayesian: PS-weighted FPP")
          if (is_bayes) {
            cut <- if (m == "Bayesian: no borrowing")
              cal_list[[as.character(n)]]["NoBorrow"] else
              cal_list[[as.character(n)]]["FPP"]
            reject <- is.finite(z["prob"]) && z["prob"] > cut
            est <- as.numeric(z["est"])
            se <- NA_real_
          } else {
            est <- as.numeric(z["est"]); se <- as.numeric(z["se"])
            null <- if (scale == "RD") 0 else 1
            reject <- is.finite(est) && is.finite(se) && se > 0 &&
              abs((est-null)/se) > qnorm(1-alpha/2)
          }
          covered <- if (!is_bayes && is.finite(est) && is.finite(se) && se > 0) {
            as.numeric(abs(est - truth) <= qnorm(1 - alpha/2) * se)
          } else NA_real_
          raw_list[[k]] <- data.frame(
            scenario = scenario_type, n = n, sim = i, method = m,
            estimate = est, se = se, reject = as.numeric(reject),
            covered = covered, truth = truth, ps_ess = aa$ps_ess
          )
          k <- k + 1
        }
        if (do_tipping && do_bayes && scenario_type == "Alternative") {
          tp <- fpp_tipping(rr$data, hh, cal_list[[as.character(n)]]["FPP"], cap)
          tip_list[[length(tip_list)+1]] <- data.frame(
            n = n, sim = i, min_discount = tp["min_discount"],
            max_discount = tp["max_discount"])
        }
      }
    }
  }
  raw <- do.call(rbind, raw_list)
  ref <- raw[raw$method == "Unadjusted", c("scenario", "n", "sim", "se")]
  names(ref)[4] <- "se_ref"
  raw <- merge(raw, ref, by = c("scenario", "n", "sim"), all.x = TRUE)
  raw$ESSI <- ifelse(is.finite(raw$se) & raw$se > 0 & raw$se_ref > 0,
                     raw$se_ref^2/raw$se^2 - 1, NA_real_)
  safe_mean <- function(x) if (any(is.finite(x))) mean(x, na.rm=TRUE) else NA_real_
  summ <- do.call(rbind, lapply(
    split(raw, list(raw$scenario, raw$n, raw$method), drop=TRUE), function(d) {
      ee <- d$estimate[is.finite(d$estimate)]; tr <- unique(d$truth)[1]
      data.frame(scenario=d$scenario[1], n=d$n[1], method=d$method[1],
        rejection=safe_mean(d$reject), true_effect=tr,
        mean_estimate=if(length(ee)) mean(ee) else NA_real_,
        bias=if(length(ee)) mean(ee)-tr else NA_real_,
        rmse=if(length(ee)) sqrt(mean((ee-tr)^2)) else NA_real_,
        ESSI=safe_mean(d$ESSI), coverage=safe_mean(d$covered),
        mean_se=safe_mean(d$se), mean_ps_ess=safe_mean(d$ps_ess),
        mcse=sqrt(safe_mean(d$reject)*(1-safe_mean(d$reject))/
                    sum(!is.na(d$reject))))
    }))
  rownames(summ) <- NULL
  tips <- if (length(tip_list)) do.call(rbind, tip_list) else NULL
  if (!is.null(tips)) {
    tip_summary <- aggregate(cbind(min_discount, max_discount) ~ n, tips,
      function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm=TRUE))
  } else tip_summary <- NULL
  list(raw=raw, summary=summ, tipping=tips, tipping_summary=tip_summary,
       calibration=cal_list, dgm=pars)
}

# -----------------------------------------------------------------------------
# 5. User interface
# -----------------------------------------------------------------------------
ui <- page_sidebar(
  title = "SAS-STAT presentation: Binary endpoints | Covariate adjustment and external borrowing",
  sidebar = sidebar(
    width = 390,
    accordion(
      tags$details(
        tags$summary("1. Data-generating mechanism"),
        div(class="p-3",
          numericInput("mu0", "Marginal control outcome risk (μ0)", 0.4, 0.02, 0.98, 0.01),
          numericInput("mu1", "Marginal treatment outcome risk (μ1)", 0.2, 0.02, 0.98, 0.01),
          sliderInput("mps", "Target relative MPS in control arm", 0, 0.80, 0.18, 0.01)
        )
      ),
      accordion_panel("2. External controls and borrowing",
        selectInput("scenario", "Historical-control scenario",
          c("Compatible", "Observed shift", "Unobserved shift", "Both shifts")),
        selectInput("cal_scenario", "H0 calibration reference",
          c("Compatible external controls (reference)"="Compatible",
            "Current selected shift scenario (oracle)"="current")),
        sliderInput("x1_shift", "Observed shift: X1 prevalence increase", 0, 0.60, 0.20, 0.05),
        sliderInput("x2_shift", "Observed shift: X2 mean shift", -2, 2, 0.50, 0.05),
        sliderInput("unobs", "Unobserved historical logit shift", -1.5, 1.5, 0.50, 0.05),
        helpText("Selecting a scenario resets these three sliders to its default shift values. You can then edit each value manually."),
        sliderInput("borrow", "Fixed Power Prior discount (a)", 0, 1, 0.50, 0.05),
        sliderInput("cap", "Maximum propensity-score weight", 2, 20, 10, 1),
        helpText("Observed shifts alter the historical distribution of measured baseline covariates. The unobserved shift changes the historical outcome logit without changing measured covariates.")
      ),
      accordion_panel("3. Estimand, methods and inference",
        selectInput("scale", "Marginal effect measure",
          c("Risk Difference"="RD", "Risk Ratio"="RR", "Marginal Odds Ratio"="Marginal OR")),
        selectInput("variance_method", "G-computation variance / inference",
          c("Model-based delta (CPATE)", "Stratified bootstrap (MTE)")),
        checkboxInput("do_internal", "Internal covariate-adjusted g-computation", TRUE),
        checkboxInput("do_external", "External Super-Covariate analysis", TRUE),
        checkboxInput("do_bayes", "Bayesian borrowing (Fixed Power Prior)", TRUE),
        checkboxInput("do_nb", "Bayesian: no borrowing (benchmark)", FALSE),
        checkboxInput("do_tipping", "Optional FPP tipping-point analysis", FALSE),
        helpText("For faster runs, disable methods not currently needed. Tipping-point analysis is optional and only runs when Bayesian borrowing is enabled.")
      ),
      accordion_panel("4. Simulation settings",
        selectInput("h0_type", "H0 diagnostic",
          c("Weak marginal null (retains effect heterogeneity)" = "Weak marginal",
            "Sharp null (identical conditional risks)" = "Sharp")),
        textInput("ns", "RCT sample size per arm", "50,75,100"),
        numericInput("nsim", "Evaluation Monte-Carlo replicates", 500, 20, 3000, 20),
        numericInput("ncal", "Independent H0 calibration replicates", 100, 30, 2000, 10),
        numericInput("bootB", "Bootstrap replicates (if selected)", 100, 20, 300, 10),
        numericInput("alpha", "Two-sided alpha", 0.05, 0.001, 0.20, 0.005),
        numericInput("seed", "Random seed", 20261208, 1, 1e9, 1)
      )
    ),
    div(class="run-button-wrap",
        actionButton("run", "Run simulation", class="btn-primary w-100 btn-lg")),
    tags$style(HTML(".run-button-wrap { position: sticky; bottom: 0; z-index: 100; background: var(--bslib-sidebar-bg, var(--bs-body-bg)); padding: 12px 0 6px 0; margin-top: 8px; border-top: 1px solid var(--bs-border-color); }")),
    tags$style(HTML(".ga{display:flex;flex-direction:column;gap:6px;} .ga-row{display:flex;align-items:stretch;gap:10px;} .ga-box{flex:1 1 0;border:1px solid #cfd8e3;border-radius:10px;padding:12px 14px;background:#f7f9fc;} .ga-box ul{margin:6px 0 0 0;padding-left:18px;font-size:0.92rem;} .ga-title{font-weight:600;font-size:1.05rem;display:flex;align-items:center;gap:8px;} .ga-num{display:inline-flex;align-items:center;justify-content:center;width:26px;height:26px;border-radius:50%;background:#0072B2;color:#fff;font-size:0.9rem;} .ga-b2{background:#fdf6ee;} .ga-b5{background:#eef8f3;} .ga-arrow{align-self:center;font-size:2rem;color:#6c7a89;} .ga-down{text-align:center;font-size:2rem;color:#6c7a89;line-height:1;} .legend-sticky{position:sticky;top:0;z-index:50;background:var(--bs-body-bg);padding:6px 0 8px 0;margin-bottom:6px;border-bottom:1px solid var(--bs-border-color);} .method-legend{display:flex;flex-wrap:wrap;align-items:center;gap:8px 22px;font-size:1.05rem;} .legend-label{font-weight:600;} .legend-item{display:inline-flex;align-items:center;gap:7px;} .legend-swatch{display:inline-block;width:26px;height:6px;border-radius:3px;}"))
  ),
  navset_card_tab(
    nav_panel("Overview",
      card(card_header("Graphical abstract | From data generation to performance assessment"),
        div(class = "ga",
          div(class = "ga-row",
            div(class = "ga-box ga-b1", div(class = "ga-title", span(class = "ga-num", "1"), "Randomized trial"),
              tags$ul(tags$li("X1 binary, X2 continuous baseline covariate"),
                      tags$li("Arm-specific logistic risks, common calibrated scale λ, separate intercepts"),
                      tags$li("Marginal risks μ0, μ1 preserved; heterogeneity allowed"))),
            div(class = "ga-arrow", HTML("&rarr;")),
            div(class = "ga-box ga-b2", div(class = "ga-title", span(class = "ga-num", "2"), "Historical external controls"),
              tags$ul(tags$li("Compatible data or measured / unmeasured shifts"),
                      tags$li("Prognostic score trained in historical controls; source propensity weights"),
                      tags$li("Weighted history discounted by a Fixed Power Prior")))),
          div(class = "ga-down", HTML("&darr;")),
          div(class = "ga-row",
            div(class = "ga-box ga-b3", div(class = "ga-title", span(class = "ga-num", "3"), "Analysis methods"),
              tags$ul(tags$li("Unadjusted comparison"), tags$li("Internal g-computation"),
                      tags$li("External Super-Covariate"), tags$li("Bayesian FPP (no-borrowing benchmark optional)"))),
            div(class = "ga-arrow", HTML("&rarr;")),
            div(class = "ga-box ga-b4", div(class = "ga-title", span(class = "ga-num", "4"), "Inference"),
              tags$ul(tags$li("Marginal RD, RR or OR"), tags$li("CPATE delta method or MTE bootstrap"),
                      tags$li("Independent H0 calibration of Bayesian decisions"))),
            div(class = "ga-arrow", HTML("&rarr;")),
            div(class = "ga-box ga-b5", div(class = "ga-title", span(class = "ga-num", "5"), "Performance"),
              tags$ul(tags$li("Power / Type-I error"), tags$li("Bias, RMSE, coverage"),
                      tags$li("ESSI vs. unadjusted"), tags$li("Optional FPP tipping point"))))),
        p(class = "text-muted mt-3", "Core DGM follows the illustrative structure-preserving calibration example in Hammerschmied, Stock & Schnuerch (2026); the historical-shift scenarios and external-control analyses are additional app extensions.")
      )
    ),
    nav_panel("Results",
      div(style="height: calc(100vh - 190px); overflow-y: auto; padding-right: 8px;",
        div(class = "legend-sticky", uiOutput("common_legend")),
        fluidRow(
          column(7,
            card(card_header("Power under the selected alternative"), plotOutput("power", height="360px")),
            card(card_header("Type-I error under the selected H0"), plotOutput("type1", height="360px"))
          ),
          column(5,
            card(card_header("Effective sample size increase (ESSI)"), plotOutput("precision", height="300px")),
            card(card_header("True vs estimated marginal treatment effect"), plotOutput("effect_compare", height="300px"))
          )
        ),
        card(card_header("Performance summary: H0 and alternative"), tableOutput("summary")),
        uiOutput("tipping_text")
      )
    ),
    nav_panel("Interpretation", uiOutput("interpretation"))
  )
)

# -----------------------------------------------------------------------------
# 6. Server
# -----------------------------------------------------------------------------
server <- function(input, output, session) {
  observeEvent(input$scenario, {
    defaults <- switch(input$scenario,
      "Compatible" = c(0, 0, 0),
      "Observed shift" = c(0.20, 0.50, 0),
      "Unobserved shift" = c(0, 0, 0.50),
      "Both shifts" = c(0.20, 0.50, 0.50))
    updateSliderInput(session, "x1_shift", value=defaults[1])
    updateSliderInput(session, "x2_shift", value=defaults[2])
    updateSliderInput(session, "unobs", value=defaults[3])
  }, ignoreInit=FALSE)
  output$dgm_info <- renderUI({
    req(input$mu0, input$mu1, input$mps)
    if (input$mu0 <= 0 || input$mu0 >= 1 || input$mu1 <= 0 || input$mu1 >= 1) return(NULL)
    pp <- tryCatch(make_dgm_parameters(input$mu0, input$mu1, input$mps, 123), error=function(e) NULL)
    if (is.null(pp)) return(helpText("The requested MPS could not be calibrated for these marginal risks."))
    tagList(p(strong(sprintf("Calibrated lambda: %.3f", pp$lambda))),
      p(sprintf("Achieved control-arm relative MPS: %.3f", pp$mps0)),
      p(sprintf("Treatment-arm relative MPS: %.3f", pp$mps1)))
  })

  result <- eventReactive(input$run, {
    ns <- sort(unique(suppressWarnings(as.integer(trimws(strsplit(input$ns, ",", fixed=TRUE)[[1]])))))
    validate(need(length(ns)>0 && !anyNA(ns) && all(ns>=10), "Please enter valid sample sizes (at least 10 per arm)."))
    validate(need(input$mu0>0 && input$mu0<1 && input$mu1>0 && input$mu1<1, "Marginal risks must lie between 0 and 1."))
    validate(need(input$do_internal || input$do_external || input$do_bayes || input$do_nb, "Select at least one analysis method."))
    validate(need(!input$do_tipping || input$do_bayes, "Tipping-point analysis requires Bayesian borrowing."))
    withProgress(message="Running simulation", value=0, {
      run_simulation(ns, input$nsim, input$ncal, input$mu0, input$mu1, input$mps,
        input$scale, input$variance_method, input$bootB, input$alpha,
        input$borrow, input$scenario,
        if (input$cal_scenario == "current") "current" else "Compatible",
        input$x1_shift, input$x2_shift, input$unobs, input$cap,
        input$do_internal, input$do_external, input$do_bayes,
        input$do_tipping, input$seed, input$h0_type, input$do_nb)
    })
  })
  dsum <- reactive({ req(result()); result()$summary })

  method_cols <- c(
    "Unadjusted" = "#222222",
    "External Super-Covariate" = "#0072B2",
    "Internal g-computation" = "#D55E00",
    "Bayesian: no borrowing" = "#009E73",
    "Bayesian: PS-weighted FPP" = "#CC79A7"
  )
  dodge_n <- function(d, frac = 0.07) {
    ns <- sort(unique(d$n))
    step <- if (length(ns) > 1) min(diff(ns)) * frac else 1
    meths <- intersect(names(method_cols), unique(as.character(d$method)))
    k <- length(meths)
    off <- (seq_len(k) - (k + 1) / 2) * step
    d$n_plot <- d$n + off[match(as.character(d$method), meths)]
    attr(d, "wd") <- step * 0.9
    d
  }
  x_dodged <- function(d) scale_x_continuous(breaks = sort(unique(d$n)))

  output$type1 <- renderPlot({
    d <- dsum()
    d <- d[d$scenario == "H0", , drop=FALSE]
    validate(need(nrow(d)>0, "No H0 evaluation results are available."))
    d <- dodge_n(d)
    ggplot(d, aes(n_plot, rejection, color=method, group=method)) +
      geom_errorbar(aes(ymin=pmax(0, rejection - 1.96*mcse),
                        ymax=pmin(1, rejection + 1.96*mcse)),
                    width=attr(d, "wd"), linewidth=0.45) +
      geom_line(linewidth=0.6, alpha=0.6) + geom_point(size=2) + x_dodged(d) +
      geom_hline(yintercept=input$alpha, linetype=2) +
      scale_color_manual(values=method_cols, drop=FALSE) +
      scale_y_continuous(limits=c(0,0.20), breaks=seq(0,0.20,0.05),
                         labels=percent_format(accuracy=1)) +
      labs(x="Patients per arm", y="Type-I error",
           subtitle="Error bars: approximate 95% Monte Carlo intervals") +
      theme_minimal(base_size=13) + theme(legend.position="none")
  })
  output$power <- renderPlot({
    d <- dsum()
    d <- d[d$scenario == "Alternative", , drop=FALSE]
    validate(need(nrow(d)>0, "No alternative-scenario results are available."))
    d <- dodge_n(d)
    ggplot(d, aes(n_plot, rejection, color=method, group=method)) +
      geom_errorbar(aes(ymin=pmax(0, rejection - 1.96*mcse),
                        ymax=pmin(1, rejection + 1.96*mcse)),
                    width=attr(d, "wd"), linewidth=0.45) +
      geom_line(linewidth=0.6, alpha=0.6) + geom_point(size=2) + x_dodged(d) +
      scale_color_manual(values=method_cols, drop=FALSE) +
      scale_y_continuous(limits=c(0.20,1), breaks=seq(0.20,1,0.20),
                         labels=percent_format(accuracy=1)) +
      labs(x="Patients per arm", y="Power",
           subtitle="Error bars: approximate 95% Monte Carlo intervals") +
      theme_minimal(base_size=13) + theme(legend.position="none")
  })
  output$effect_compare <- renderPlot({
    d <- dsum()
    d <- d[d$scenario=="Alternative" & is.finite(d$mean_estimate), , drop=FALSE]
    validate(need(nrow(d)>0, "No comparable marginal point estimates are available."))
    truth <- unique(d$true_effect)
    d <- dodge_n(d)
    ggplot(d, aes(n_plot, mean_estimate, color=method, group=method)) +
      geom_hline(yintercept=truth[1], linetype=2, linewidth=0.7) +
      geom_errorbar(aes(ymin=mean_estimate - 1.96*mean_se, ymax=mean_estimate + 1.96*mean_se),
                    width=attr(d, "wd"), linewidth=0.4, na.rm=TRUE) +
      geom_line(linewidth=0.5, alpha=0.6) + geom_point(size=1.8) + x_dodged(d) +
      scale_color_manual(values=method_cols,drop=FALSE) +
      labs(x="Patients per arm",y="Mean estimated marginal effect",
           subtitle=paste0("Dashed line: true DGM effect = ", signif(truth[1], 4), "; bars: mean estimate +/- 1.96 x mean SE (where available)")) +
      theme_minimal(base_size=10) + theme(legend.position="none")
  })
  output$precision <- renderPlot({
    d <- dsum()
    dd <- d[d$scenario=="Alternative" &
      d$method %in% c("Unadjusted","Internal g-computation","External Super-Covariate"),,drop=FALSE]
    validate(need(nrow(dd)>0,"Enable at least one frequentist estimator to display ESSI."))
    dd <- dodge_n(dd)
    ggplot(dd,aes(n_plot,ESSI,color=method,group=method)) +
      geom_hline(yintercept=0,linetype=2) +
      geom_line(linewidth=0.5, alpha=0.6) + geom_point(size=2) + x_dodged(dd) +
      scale_color_manual(values=method_cols,drop=FALSE) +
      scale_y_continuous(labels=percent_format()) +
      labs(x="Patients per arm",y="ESSI") +
      theme_minimal(base_size=10) + theme(legend.position="none")
  })
  output$common_legend <- renderUI({
    present <- intersect(names(method_cols), unique(as.character(dsum()$method)))
    div(class = "method-legend",
      span(class = "legend-label", "Methods:"),
      lapply(present, function(m)
        span(class = "legend-item",
             span(class = "legend-swatch", style = paste0("background:", method_cols[[m]], ";")), m)))
  })
  output$summary <- renderTable({
    d <- dsum()[,c("scenario","n","method","rejection","true_effect",
                   "mean_estimate","bias","rmse","ESSI","coverage","mean_se",
                   "mean_ps_ess","mcse")]
    names(d) <- c("Scenario","n/arm","Method","Rejection probability",
      "True marginal effect","Mean estimate","MC bias","RMSE","ESSI",
      "Wald CI coverage","Mean SE","PS-weight ESS","MCSE")
    d
  },digits=3,striped=TRUE,hover=TRUE)

  output$tipping_text <- renderUI({
    req(result())
    if (is.null(result()$tipping_summary)) return(NULL)
    z <- result()$tipping_summary
    bits <- paste(sprintf("n=%s: mean minimum discount for efficacy = %s; mean maximum discount retaining the decision = %s",
      z$n, ifelse(is.na(z$min_discount), "not reached", sprintf("%.2f", z$min_discount)),
      ifelse(is.na(z$max_discount), "not reached", sprintf("%.2f", z$max_discount))), collapse="; ")
    card(card_header("Optional FPP tipping-point summary"),
      p("The tipping-point analysis is an FPP-specific sensitivity analogue, not a Robust-MAP tipmap analysis."),
      p(bits))
  })

  output$interpretation <- renderUI({
    tagList(
      h4("Data-generating mechanism"),
      p("The core DGM follows the illustrative structure-preserving calibration example in Hammerschmied, Stock & Schnuerch (2026). It uses X1 ~ Bernoulli(0.30), X2 ~ N(0,1), h(X) = (X1, X2, X1·X2²), v_hom = (0.6, 0.4, 0.25) and v_het = (0, −1.1, 0). A common coefficient multiplier is calibrated to the requested control-arm relative MPS; arm-specific intercepts preserve the selected marginal risks."),
      #helpText("Illustrative DGM: X1 ~ Bernoulli(0.30), X2 ~ N(0,1), h(X) = (X1, X2, X1·X2²), v_hom = (0.6, 0.4, 0.25), v_het = (0, −1.1, 0). The target relative MPS sets prognostic strength in the control arm. A common multiplier λ scales the prognostic coefficients; arm-specific intercepts are recalibrated to preserve the selected marginal outcome risks. A larger MPS does not guarantee a larger precision gain for every effect measure."),
      uiOutput("dgm_info"),
      h4("Estimand and inference"),
      p(if(input$variance_method == "Model-based delta (CPATE)") "The model-based delta method conditions on the empirical RCT covariate distribution (CPATE-style)." else "The stratified bootstrap resamples RCT participants within randomized arms and incorporates variation in the empirical covariate distribution (MTE-oriented). For the external score analysis, the trained historical score model is held fixed in this bootstrap."),
      p("Y=1 denotes the event coded as the outcome, not necessarily a favourable response. Thus, with the defaults μ0=0.55 and μ1=0.15, the event is less frequent under treatment. Choose μ0 and μ1 according to the intended event direction. RD and RR are collapsible under standard conditions; the marginal OR is non-collapsible. Adjusted effects are obtained by standardizing predicted risks under A=0 and A=1."),
      h4("External controls and Bayesian borrowing"),
      p("The external Super-Covariate is a predicted control-outcome risk trained in historical controls only. Historical controls are reweighted toward current RCT controls using inverse odds of source membership. Weighted historical information is discounted by a in a Fixed Power Prior (FPP). The Kish effective sample size is reported as a diagnostic."),
      p("The Bayesian procedure is a beta-binomial FPP benchmark with a calibrated posterior-evidence threshold. It is not a MAP/Robust-MAP implementation, and it is not the tipmap package."),
      h4("Monte Carlo bias and precision"),
      p("The true-vs-estimated plot compares the DGM-based marginal treatment effect with the mean estimated marginal effect across replicates. It includes the frequentist estimators and Bayesian methods. Bayesian point estimates are posterior-mean plug-in contrasts: posterior mean treatment and control risks are transformed to the selected marginal RD, RR or OR. The table additionally reports Monte Carlo bias (mean estimate minus truth), RMSE and empirical Wald-CI coverage for frequentist methods. Bayesian coverage is not shown because posterior credible intervals are not yet implemented. Error bars in the power and Type-I-error plots show approximate 95% Monte Carlo intervals."),
      p(HTML("ESSI = SE(reference)<sup>2</sup> / SE(adjusted)<sup>2</sup> − 1. The unadjusted estimator is the reference (ESSI = 0); ESSI is shown for the unadjusted, internal g-computation and external Super-Covariate frequentist estimators. Bayesian methods are excluded because their posterior uncertainty is not directly comparable to the frequentist standard-error-based ESSI used here.")),
      h4("H0 evaluation, Type-I error and Bayesian calibration"),
      p("For every sample size, the app runs two independent evaluation scenarios: H0 and the selected alternative. The H0 diagnostic can be set to a weak marginal null or a sharp null. The H0 plot estimates the Type-I error of every enabled method; the alternative plot estimates power."),
      p("Under the weak marginal null, the treatment-arm prognostic score direction (including the specified prognostic heterogeneity) is retained, while the treatment intercept is recalibrated to make the marginal risks equal. Under the sharp null, both arms have the same conditional risk function at every covariate profile. Comparing both diagnostics helps identify whether elevated rejection under H0 is linked to effect heterogeneity / the weak-null variance problem or also occurs under the sharp null."),
      p("Separately, Bayesian posterior-evidence cutoffs are calibrated using an independent H0 simulation set. The calibration reference is either compatible historical controls or the current shift scenario (oracle calibration). Calibration simulations are not reused as the H0 evaluation simulations."),
      h4("List of abbreviations"),
      tableOutput("abbr_table"),
      h4("Interpretation cautions"),
      p("The empirical ESSI describes finite-sample standard-error precision relative to the unadjusted estimator; it is not the asymptotic precision-gain potential itself. The external score bootstrap conditions on the fitted historical score model. The observed-shift scenarios change measured covariate distributions; the unobserved shift cannot be corrected by propensity weighting. The sharp-null / weak-null comparison is a diagnostic, not a proof that a variance estimator is valid; inspect Type-I error together with Monte Carlo error, coverage and convergence."),
      p("The optional tipping-point analysis varies the FPP discount a and identifies where the calibrated posterior decision changes. It is a transparent FPP-specific analogue, not the Robust-MAP-based tipmap procedure.")
    )
  })
  output$abbr_table <- renderTable({
    data.frame(Abbreviation=c("DGM", "ESSI", "FPP", "MPS", "MTE", "CPATE", "PS", "RD", "RR", "OR", "RCT", "H0"),
      Meaning=c("Data-generating mechanism", "Effective sample size increase", "Fixed Power Prior", "Marginal prognostic strength", "Marginal treatment effect", "Conditional population average treatment effect", "Propensity score", "Risk difference", "Risk ratio", "Odds ratio", "Randomized controlled trial", "Null hypothesis"))
  }, striped=TRUE, bordered=FALSE, spacing="s")
}

shinyApp(ui, server)
