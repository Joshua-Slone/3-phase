rm(list = ls())

set.seed(20260905)
library(dplyr)
library(survey)
library(stratallo)


# -----------------------------
# Fixed simulation settings
# -----------------------------
N      <- 50000
n      <- 2400
n1     <- 800
Nsims <- 1000
Nstrat <- 3

prob <- c(0.3, 0.15, 0.4)
N1   <- c(8500, 18500, 23000)

target_n2 <- n1 * Nstrat + n

dgm_grid <- data.frame(
  scenario = c(
    "DGM A",
    "DGM B",
    "DGM C",
    "DGM D",
    "DGM E",
    "DGM F"
  ),
  
  ## ---------------------------------------------------------
  ## Phase-2 sensitivity: Y* relative to Y
  ## ---------------------------------------------------------
  sens2_1 = c(.95, .99, .99, .95, .98, .95),
  sens2_2 = c(.95, .84, .84, .86, .88, .95),
  sens2_3 = c(.95, .99, .99, .96, .98, .95),
  
  ## ---------------------------------------------------------
  ## Phase-2 false-positive rate: Y* relative to Y
  ## ---------------------------------------------------------
  fpr2_1 = c(.05, .01, .01, .05, .02, .05),
  fpr2_2 = c(.05, .16, .16, .14, .12, .05),
  fpr2_3 = c(.05, .01, .01, .04, .02, .05),
  
  ## ---------------------------------------------------------
  ## Phase-1 sensitivity: Y** relative to Y*
  ## ---------------------------------------------------------
  sens1_1 = c(.90, .45, .45, .72, .62, .70),
  sens1_2 = c(.70, .72, .75, .86, .84, .70),
  sens1_3 = c(.99, .85, .85, .62, .70, .99),
  
  ## ---------------------------------------------------------
  ## Phase-1 false-positive rate: Y** relative to Y*
  ## ---------------------------------------------------------
  fpr1_1 = c(.10, .55, .55, .28, .38, .30),
  fpr1_2 = c(.30, .28, .25, .14, .16, .30),
  fpr1_3 = c(.01, .15, .15, .38, .30, .01)
)

inf.fun <- function(fit) {
  dm <- model.matrix(fit)
  Ihat <- (t(dm) %*% (dm * fit$fitted.values * (1 - fit$fitted.values))) / nrow(dm)
  infl <- (dm * resid(fit, type = "response")) %*% solve(Ihat)
  infl
}

round_allocation <- function(x, total, lower, upper) {
  
  x <- as.numeric(x)
  
  out <- floor(x)
  
  out <- pmax(out, lower)
  out <- pmin(out, upper)
  
  remainder <- total - sum(out)
  
  if (remainder > 0) {
    
    frac <- x - floor(x)
    
    eligible <-
      which(out < upper)
    
    ord <-
      eligible[
        order(
          frac[eligible],
          decreasing = TRUE
        )
      ]
    
    for (j in seq_len(remainder)) {
      out[ord[j]] <- out[ord[j]] + 1
    }
  }
  
  if (remainder < 0) {
    
    frac <- x - floor(x)
    
    eligible <-
      which(out > lower)
    
    ord <-
      eligible[
        order(
          frac[eligible],
          decreasing = FALSE
        )
      ]
    
    for (j in seq_len(abs(remainder))) {
      out[ord[j]] <- out[ord[j]] - 1
    }
  }
  
  stopifnot(
    sum(out) == total,
    all(out >= lower),
    all(out <= upper)
  )
  
  out
}

run_threephase_GR <- function(
    dat,
    R_phase2,
    w_phase1,
    w_phase2,
    IF_phase2
) {
  
  ###############################################################
  ## Stage 1:
  ## Phase 1 -> Phase 2 calibration
  ###############################################################
  
  design1 <- twophase(
    id      = list(~1, ~1),
    weights = list(
      ~1,
      as.formula(paste0("~", w_phase1))
    ),
    strata  = list(NULL, ~strat),
    data    = dat,
    subset  = as.formula(
      paste0("~", R_phase2, " == 1")
    ),
    method  = "approx"
  )
  
  cal1 <- survey::calibrate(
    design1,
    formula = ~INF4_1,
    phase   = 2,
    calfun  = "raking"
  )
  
  idx2 <- dat[[R_phase2]] == 1
  idx3 <- dat$R == 1
  
  ## Stage-1 calibrated Phase-2 weights
  dat$w2_stage1 <- NA_real_
  
  dat$w2_stage1[idx2] <-
    1 / cal1$prob
  
  
  ###############################################################
  ## Stage 2:
  ## recursively carry Stage-1 calibrated weights forward
  ###############################################################
  
  ## Conditional Phase-3 design weight d3
  d3 <- dat[[w_phase2]]
  
  ## Base Phase-3 weight:
  ## w2_cal * d3
  dat$w3_base <- NA_real_
  
  dat$w3_base[idx2] <-
    dat$w2_stage1[idx2] *
    d3[idx2]
  
  
  ###############################################################
  ## Stage-2 calibration target
  ##
  ## Weighted Phase-2 total using Stage-1 calibrated weights
  ###############################################################
  
  S2_name <-
    paste0(IF_phase2, "_1")
  
  ## Include intercept because ~IF_phase2_1 includes one
  pop_stage2 <- c(
    `(Intercept)` =
      sum(dat$w2_stage1[idx2]),
    
    aux =
      sum(
        dat$w2_stage1[idx2] *
          dat[[S2_name]][idx2]
      )
  )
  
  names(pop_stage2)[2] <- S2_name
  
  
  ###############################################################
  ## Treat realized Phase 2 as the universe and Phase 3
  ## as its subsample, but use cumulative base weights
  ###############################################################
  
  dat_stage2 <-
    dat[idx2, ]
  
  design2 <- svydesign(
    ids = ~1,
    weights = ~w3_base,
    data = dat_stage2[
      dat_stage2$R == 1,
    ]
  )
  
  form2 <-
    as.formula(
      paste0("~", S2_name)
    )
  
  cal2 <- survey::calibrate(
    design2,
    formula    = form2,
    population = pop_stage2,
    calfun     = "raking"
  )
  
  
  ###############################################################
  ## Final Phase-3 recursive calibrated weights
  ###############################################################
  
  dat$w_cal <- NA_real_
  
  dat$w_cal[idx3] <-
    weights(cal2)
  
  #######################
  
  ## Alternative Phase-3 calibration:
  ## Carry forward the calibrated auxiliary total,
  ## but not the calibrated Phase-2 weights.
  
  dat_alt <- dat[idx3, ]
  
  dat_alt$w3_base_alt <-
    dat_alt[[w_phase1]] *
    dat_alt[[w_phase2]]
  
  design2_alt <- svydesign(
    ids = ~1,
    weights = ~w3_base_alt,
    data = dat_alt
  )
  
  cal2_alt <- survey::calibrate(
    design2_alt,
    formula = form2,
    population = pop_stage2,
    calfun = "raking"
  )
  
  dat_alt$w_cal_alt <- weights(cal2_alt)
  
  fit_alt <- glm(
    Y ~ 1,
    data = dat_alt,
    weights = w_cal_alt,
    family = quasibinomial()
  )
  
  ## Alternative calibration checks
  check_alt <- c(
    N = abs(
      sum(dat_alt$w_cal_alt) -
        pop_stage2[1]
    ) / abs(pop_stage2[1]),
    
    S2 = abs(
      sum(dat_alt$w_cal_alt * dat_alt[[S2_name]]) -
        pop_stage2[2]
    ) / max(
      1,
      sum(abs(
        dat$w2_stage1[idx2] *
          dat[[S2_name]][idx2]
      ))
    )
  )
  
  stopifnot(
    all(is.finite(check_alt)),
    max(check_alt) < 1e-6
  )
  
  #######################
  
  ## ---------------------------------------------------------
  ## Variant-B calibration checks
  ## ---------------------------------------------------------
  
  
  target_S2 <-
    sum(
      dat$w2_stage1[idx2] *
        dat[[S2_name]][idx2]
    )
  
  final_S2 <-
    sum(
      dat$w_cal[idx3] *
        dat[[S2_name]][idx3]
    )
  
  target_N <-
    sum(
      dat$w2_stage1[idx2]
    )
  
  final_N <-
    sum(
      dat$w_cal[idx3]
    )
  
  check_S2 <-
    final_S2 - target_S2
  
  check_N <-
    final_N - target_N
  
  target_S1 <-
    sum(dat$INF4_1)
  
  final_S1_stage1 <-
    sum(
      dat$w2_stage1[idx2] *
        dat$INF4_1[idx2]
    )
  
  check_S1 <-
    final_S1_stage1 -
    target_S1
  
  scale_S1 <-
    sum(abs(dat$INF4_1))
  
  scale_S2 <-
    sum(
      abs(
        dat$w2_stage1[idx2] *
          dat[[S2_name]][idx2]
      )
    )
  
  rel_check_S1 <-
    check_S1 /
    max(1, scale_S1)
  
  rel_check_N <-
    check_N /
    abs(target_N)
  
  rel_check_S2 <-
    check_S2 /
    max(1, scale_S2)
  ###############################################################
  ## Final estimating equation
  ###############################################################
  
  dat_p3 <-
    dat[idx3, ]
  
  fit <- glm(
    Y ~ 1,
    data = dat_p3,
    weights = w_cal,
    family = quasibinomial()
  )
  
  
  ###############################################################
  ## Return
  ###############################################################
  
  list(
    fit = fit,
    fit_alt = fit_alt,
    dat = dat,
    cal1 = cal1,
    cal2 = cal2,
    cal2_alt = cal2_alt,
    pop_stage2 = pop_stage2,
    rel_check_S2 = rel_check_S2,
    rel_check_N = rel_check_N,
    rel_check_S1 = rel_check_S1,
    max_cal_error_alt = max(check_alt)
  )
}


make_ys_yss <- function(
    Y1,
    sens_ys,
    fpr_ys,
    sens_yss,
    fpr_yss
) {
  
  Ys1 <- Y1
  
  Ys1[Y1 == 1] <-
    rbinom(
      sum(Y1 == 1),
      1,
      sens_ys
    )
  
  Ys1[Y1 == 0] <-
    rbinom(
      sum(Y1 == 0),
      1,
      fpr_ys
    )
  
  Yss1 <- Ys1
  
  Yss1[Ys1 == 1] <-
    rbinom(
      sum(Ys1 == 1),
      1,
      sens_yss
    )
  
  Yss1[Ys1 == 0] <-
    rbinom(
      sum(Ys1 == 0),
      1,
      fpr_yss
    )
  
  list(
    Ys = Ys1,
    Yss = Yss1
  )
}

new_design_results <-
  data.frame()

estimator_comparison <- data.frame()

paired_estimates <- data.frame()

for (g in seq_len(nrow(dgm_grid))) {
  
  ## Phase-2 measurement mechanism: Y* | Y
  sens_ys <- c(
    dgm_grid$sens2_1[g],
    dgm_grid$sens2_2[g],
    dgm_grid$sens2_3[g]
  )
  
  fpr_ys <- c(
    dgm_grid$fpr2_1[g],
    dgm_grid$fpr2_2[g],
    dgm_grid$fpr2_3[g]
  )
  
  ## Phase-1 measurement mechanism: Y** | Y*
  sens_yss <- c(
    dgm_grid$sens1_1[g],
    dgm_grid$sens1_2[g],
    dgm_grid$sens1_3[g]
  )
  
  fpr_yss <- c(
    dgm_grid$fpr1_1[g],
    dgm_grid$fpr1_2[g],
    dgm_grid$fpr1_3[g]
  )
  
  scenario <- dgm_grid$scenario[g]
  
  sqerr_covopt <- rep(NA_real_, Nsims)
  sqerr_resid  <- rep(NA_real_, Nsims)
  sqerr_na     <- rep(NA_real_, Nsims)
  sqerr_bal    <- rep(NA_real_, Nsims)
  
  true_beta_store <- rep(NA_real_, Nsims)
  
  max_cal_error_store <- rep(NA_real_, Nsims)
  
  cal_warn_store <- rep(FALSE, Nsims)
  
  theory_RE_bal_store <-
    rep(NA_real_, Nsims)
  
  ns_covopt_store <-
    matrix(NA_real_, Nsims, Nstrat)
  
  ns_resid_store <-
    matrix(NA_real_, Nsims, Nstrat)
  
  ns_na_store <-
    matrix(NA_real_, Nsims, Nstrat)
  
  Qhat_store <-
    matrix(NA_real_, Nsims, Nstrat)
  
  var_e2_store <-
    matrix(NA_real_, Nsims, Nstrat)
  
  cov_e3e2_store <-
    matrix(NA_real_, Nsims, Nstrat)
  
  theory_RE_first_order_store <-
    rep(NA_real_, Nsims)
  
  V3_store <-
    rep(NA_real_, Nsims)
  
  baseline_fraction_V2_store <-
    rep(NA_real_, Nsims)
  
  Q_nonpos_store <-
    matrix(FALSE, Nsims, Nstrat)
  
  theory_RE_cov_store <-
    rep(NA_real_, Nsims)
  
  theory_RE_resid_store <-
    rep(NA_real_, Nsims)
  
  coefs_covopt <-
    rep(NA_real_, Nsims)
  
  coefs_resid <-
    rep(NA_real_, Nsims)
  
  coefs_na <-
    rep(NA_real_, Nsims)
  
  ns_bal_store <-
    matrix(NA_real_, Nsims, Nstrat)
  
  coefs_bal <-
    rep(NA_real_, Nsims)
  
  coefs_covopt_alt <- rep(NA_real_, Nsims)
  coefs_na_alt     <- rep(NA_real_, Nsims)
  coefs_bal_alt    <- rep(NA_real_, Nsims)
  coefs_resid_alt  <- rep(NA_real_, Nsims)
  
  for (i in 1:Nsims) {
    
    strat <- vector("list", Nstrat)
    Yss   <- vector("list", Nstrat)
    Ys    <- vector("list", Nstrat)
    Y     <- vector("list", Nstrat)

    for (j in 1:Nstrat) {
      
      Y[[j]] <- Y1 <- rbinom(
        n = N1[j],
        size = 1,
        prob = prob[j]
      )
      
      strat[[j]] <- rep(j, N1[j])
      
      ys_out <- make_ys_yss(
        Y1 = Y1,
        sens_ys = sens_ys[j],
        fpr_ys = fpr_ys[j],
        sens_yss = sens_yss[j],
        fpr_yss = fpr_yss[j]
      )
      
      Ys[[j]]  <- ys_out$Ys
      Yss[[j]] <- ys_out$Yss
    }
    
    Y     <- unlist(Y)
    strat <- unlist(strat)
    Yss   <- unlist(Yss)
    Ys    <- unlist(Ys)

    true_beta_store[i] <-
      qlogis(mean(Y))
    
    dat <- data.frame(Y, Ys, Yss, strat)
    
    ########################################################################################################################################################################
    
    
    ##### ****Can try sampling first wave of phase3 which is also phase2 from code below****
    gp1 <- sample(which(dat$strat==1), size = n1, replace = FALSE)
    gp2 <- sample(which(dat$strat==2), size = n1, replace = FALSE)
    gp3 <- sample(which(dat$strat==3), size = n1, replace = FALSE)
    
    ## Sampling indicator (R == 1 is sampled).
    dat$R <- 0
    dat$R[c(gp1,gp2,gp3)] <- 1
    
    ## Remove data we do not have access to in phase-2 and phase-3
    dat1 <- dat
    dat1$Ys[dat1$R == 0] <- NA
    dat1$Y[dat1$R == 0]  <- NA
    
    ###################################################################################################
    ###################################################################################################
    ###################################################################################################   
    
    #### *********** USE ACTUAL DESIGN WEIGHTS HERE *************
    
    ## doing phase-1 weighted IF for method, can also get IF for all and then filter for R==1 or just IF for R==1
    
    mi_mod = glm(Yss ~ 1, data= dat1,family = quasibinomial())
    naiveInfl3 =  inf.fun(mi_mod)
    colnames(naiveInfl3)=paste("INF1_", 1:ncol(naiveInfl3), sep="")
    
    dat1=cbind(dat1,naiveInfl3)
    
    dd1=dat1[dat1$R==1,]
    dd1$w_init <- N1[dd1$strat] / n1
    
    #########################################################################################################
    #########################################################################################################
    ### Sampling design with weighted IF
    ### phase-2 wave-1 weighted IF
    
    mi_mod = glm(Ys ~ 1, weights = w_init, data= dd1,family = quasibinomial())
    
    naiveInfl3 =  inf.fun(mi_mod)
    colnames(naiveInfl3)=paste("INF2_", 1:ncol(naiveInfl3), sep="")
    
    ###################################################################################################
    ###################################################################################################
    ### phase-3 weighted IF
    
    mi_mod1 = glm(Y ~ 1,  weights = w_init, data= dd1, family = quasibinomial())
    
    naiveInfl4 =  inf.fun(mi_mod1)
    colnames(naiveInfl4)=paste("INF3_", 1:ncol(naiveInfl4), sep="")
    
    ###################################################################################################
    ### list of datasets with IF
    dd2=cbind(dd1,naiveInfl3,naiveInfl4)
    
    
    ## ---------------------------------------------------------
    ## S1 residual components
    ## ---------------------------------------------------------
    
    phase3_on_phase2 <- lm(
      INF3_1 ~ INF2_1,
      weights = w_init,
      data = dd2
    )
    
    dd2$IF3hat <-
      fitted(phase3_on_phase2)
    
    phase3hat_on_phase1 <- lm(
      IF3hat ~ INF1_1,
      weights = w_init,
      data = dd2
    )
    
    dd2$IF3hat_phase1 <-
      fitted(phase3hat_on_phase1)
    
    dd2$e3_hat <-
      dd2$INF3_1 -
      dd2$IF3hat
    
    dd2$e2_hat <-
      dd2$IF3hat -
      dd2$IF3hat_phase1
    
    ## ---------------------------------------------------------
    ## Covariance-adjusted optimal allocation
    ##
    ## Q_k = Var(e2_hat) + 2 Cov(e3_hat, e2_hat)
    ## ---------------------------------------------------------
    
    var_e3 <- rep(NA_real_, Nstrat)
    var_e2 <- rep(NA_real_, Nstrat)
    cov_e3e2 <- rep(NA_real_, Nstrat)
    Qhat <- rep(NA_real_, Nstrat)
    
    for (k in seq_len(Nstrat)) {
      
      idx_k <- dd2$strat == k
      var_e3[k] <-
        var(
          dd2$e3_hat[idx_k],
          na.rm = TRUE
        )
      var_e2[k] <-
        var(
          dd2$e2_hat[idx_k],
          na.rm = TRUE
        )
      
      cov_e3e2[k] <-
        cov(
          dd2$e3_hat[idx_k],
          dd2$e2_hat[idx_k],
          use = "complete.obs"
        )
      
      Qhat[k] <-
        var_e2[k] +
        2 * cov_e3e2[k]
    }
    V3_hat <-
      sum(
        N1^2 *
          (
            1 / n1 -
              1 / N1
          ) *
          var_e3
      )
    
    V3_store[i] <-
      V3_hat
    nonpos_Q <- Qhat <= 0
    
    Q_nonpos_store[i, ] <- nonpos_Q

    ##############################################################################################################################################
    ##############################################################################################################################################
    ##############################################################################################################################################
    
    ## ---------------------------------------------------------
    ## 1. Phase-2 Neyman allocation
    ## ---------------------------------------------------------
    
    sd_phase2 <- numeric(Nstrat)
    
    for (k in seq_len(Nstrat)) {
      
      sd_phase2[k] <-
        sd(
          dd2$INF2_1[
            dd2$strat == k
          ]
        )
    }
    
    out_na <- opt(
      n = target_n2,
      A = N1 * sd_phase2,
      m = rep(n1, Nstrat),
      M = N1
    )
    
    n2_na <- round_allocation(
      out_na,
      total = target_n2,
      lower = rep(n1, Nstrat),
      upper = N1
    )
    
    ns_na <- n2_na - n1
    
    ##############################################################################################################################################
    
    
    ## ---------------------------------------------------------
    ## NEW: covariance-adjusted optimal allocation
    ## ---------------------------------------------------------
    
    ## ---------------------------------------------------------
    ## Covariance-adjusted optimal allocation
    ##
    ## Q_k > 0:
    ##   allocate according to N_k * sqrt(Q_k)
    ##
    ## Q_k <= 0:
    ##   fix total Phase-2 sample at its lower bound n1
    ##   and allocate the remaining sample among Q_k > 0 strata
    ## ---------------------------------------------------------
    
    n2_total = target_n2
    
    active_Q <- which(Qhat > 0)
    
    ## Start every stratum at its existing Phase-2 sample size
    n2_covopt <- rep(n1, Nstrat)
    
    if (length(active_Q) == 0) {
      
      stop(
        paste0(
          "All Qhat values are nonpositive in scenario ",
          scenario,
          ", replicate ",
          i,
          ". Full bounded optimization is required."
        )
      )
      
    } else {
      
      ## Total sample remaining after fixing Q <= 0 strata
      ## at their lower bounds
      n_remaining <-
        n2_total -
        sum(n2_covopt[nonpos_Q])
      
      ## Optimize over the positive-Q strata only
      score_active <-
        N1[active_Q] *
        sqrt(Qhat[active_Q])
    
      out_covopt <- opt(
        n = n_remaining,
        A = score_active,
        m = rep(n1, length(active_Q)),
        M = N1[active_Q]
      )
      
      n2_covopt[active_Q] <-
        round_allocation(
          out_covopt,
          total = n_remaining,
          lower = rep(n1, length(active_Q)),
          upper = N1[active_Q]
        ) }
    
    ## Additional wave-2 sample sizes
    ns_covopt <-
      n2_covopt - n1
    
    stopifnot(
      sum(ns_covopt) == n,
      all(ns_covopt >= 0),
      all(n1 + ns_covopt <= N1)
    )
    
    if (any(nonpos_Q)) {
      stopifnot(
        all(ns_covopt[nonpos_Q] == 0)
      )
    }
    
    
    ##############################################################################################################################################
    
    
    ## Residual-only bounded Neyman allocation
    out_resid <- opt(
      n = target_n2,
      A = N1 * sqrt(var_e2),
      m = rep(n1, Nstrat),
      M = N1
    )
    
    n2_resid <-
      round_allocation(
        out_resid,
        total = target_n2,
        lower = rep(n1, Nstrat),
        upper = N1
      )
    
    ns_resid <-
      n2_resid - n1
        #########################################################################################################
    
    
    ## ---------------------------------------------------------
    ## Balanced stratified allocation
    ## ---------------------------------------------------------
    
    ns_bal <- rep(n %/% Nstrat, Nstrat)
    
    ## Distribute remainder if n is not divisible by Nstrat
    if (sum(ns_bal) < n) {
      ns_bal[
        seq_len(n - sum(ns_bal))
      ] <-
        ns_bal[
          seq_len(n - sum(ns_bal))
        ] + 1L
    }
    
    n2_bal <- n1 + ns_bal
    
    stopifnot(
      sum(ns_bal) == n,
      all(ns_bal >= 0),
      all(n2_bal <= N1)
    )
    
    
    
    
    VQ_covopt <- sum(
      N1^2 *
        (1 / n2_covopt - 1 / N1) *
        Qhat
    )
    
    VQ_resid <- sum(
      N1^2 *
        (1 / n2_resid - 1 / N1) *
        Qhat
    )
    
    VQ_na <- sum(
      N1^2 *
        (1 / n2_na - 1 / N1) *
        Qhat
    )
    
    VQ_bal <- sum(
      N1^2 *
        (1 / n2_bal - 1 / N1) *
        Qhat
    )
    
    stopifnot(
      VQ_covopt <= VQ_resid + 1e-8,
      VQ_covopt <= VQ_na    + 1e-8,
      VQ_covopt <= VQ_bal   + 1e-8
    )
    
    theory_RE_cov_store[i] <-
      VQ_na / VQ_covopt
    
    theory_RE_resid_store[i] <-
      VQ_resid / VQ_covopt
    
    theory_RE_bal_store[i] <-
      VQ_bal / VQ_covopt
    
    theory_RE_first_order_store[i] <-
      (
        V3_hat +
          VQ_na
      ) /
      (
        V3_hat +
          VQ_covopt
      )
    
    baseline_fraction_V2_store[i] <-
      VQ_na /
      (
        V3_hat +
          VQ_na
      )
    
    ## =========================================================
    ## Common random ordering for Phase-2 wave-2 sampling
    ##
    ## Each design retains its correct marginal stratified
    ## SRSWOR, while using the same random ordering within
    ## strata to improve precision of design comparisons.
    ## =========================================================
    
    wave2_order <- vector("list", Nstrat)
    
    for (t in seq_len(Nstrat)) {
      
      eligible_t <-
        which(
          dat1$strat == t &
            dat1$R == 0
        )
      
      wave2_order[[t]] <-
        sample(
          eligible_t,
          length(eligible_t),
          replace = FALSE
        )
    }
    
    ## ---------------------------------------------------------
    ## Sample additional Phase-2 records:
    ## covariance-adjusted optimal design
    ## ---------------------------------------------------------
    
    ## =========================================================
    ## Sample additional Phase-2 observations
    ## =========================================================
    
    ## Opt
    sp_covopt <- integer(0)
    
    for (t in seq_len(Nstrat)) {
      
      sp_t <-
        head(
          wave2_order[[t]],
          ns_covopt[t]
        )
      
      sp_covopt <-
        c(
          sp_covopt,
          sp_t
        )
    }
    
    dat1$R_covopt_add <- 0L
    dat1$R_covopt_add[sp_covopt] <- 1L
    
    
    ## RESID
    sp_resid <- integer(0)
    
    for (t in seq_len(Nstrat)) {
      
      sp_t <-
        head(
          wave2_order[[t]],
          ns_resid[t]
        )
      
      sp_resid <-
        c(
          sp_resid,
          sp_t
        )
    }
    
    dat1$R_resid_add <- 0L
    dat1$R_resid_add[sp_resid] <- 1L
    
    
    ## P2
    sp_na <- integer(0)
    
    for (t in seq_len(Nstrat)) {
      
      sp_t <-
        head(
          wave2_order[[t]],
          ns_na[t]
        )
      
      sp_na <-
        c(
          sp_na,
          sp_t
        )
    }
    
    dat1$R_na_add <- 0L
    dat1$R_na_add[sp_na] <- 1L
    
    
    ## BAL
    sp_bal <- integer(0)
    
    for (t in seq_len(Nstrat)) {
      
      sp_t <-
        head(
          wave2_order[[t]],
          ns_bal[t]
        )
      
      sp_bal <-
        c(
          sp_bal,
          sp_t
        )
    }
    
    dat1$R_bal_add <- 0L
    dat1$R_bal_add[sp_bal] <- 1L
    
    ## =========================================================
    ## Final Phase-2 indicators
    ## =========================================================
    
    dat1$R_C <- as.integer(
      dat1$R == 1 |
        dat1$R_covopt_add == 1
    )
    
    dat1$R_resid <- as.integer(
      dat1$R == 1 |
        dat1$R_resid_add == 1
    )
    
    dat1$R_na <- as.integer(
      dat1$R == 1 |
        dat1$R_na_add == 1
    )
    
    dat1$R_bal <- as.integer(
      dat1$R == 1 |
        dat1$R_bal_add == 1
    )
    
    stopifnot(
      sum(dat1$R_C)     == target_n2,
      sum(dat1$R_resid) == target_n2,
      sum(dat1$R_na)    == target_n2,
      sum(dat1$R_bal)   == target_n2
    )
  
    
    ## =========================================================
    ## Store allocations and diagnostics
    ## =========================================================
    
    ns_covopt_store[i, ] <- ns_covopt
    ns_resid_store[i, ]  <- ns_resid
    ns_na_store[i, ]     <- ns_na
    ns_bal_store[i, ] <- ns_bal
    Qhat_store[i, ]     <- Qhat
    var_e2_store[i, ]   <- var_e2
    cov_e3e2_store[i, ] <- cov_e3e2
    
    
    ## =========================================================
    ## Reveal Phase-2 variables
    ## =========================================================
    
    dat1$YsC <- NA_real_
    dat1$YsC[
      dat1$R_C == 1
    ] <- Ys[
      dat1$R_C == 1
    ]
    
    dat1$Ys_resid <- NA_real_
    dat1$Ys_resid[
      dat1$R_resid == 1
    ] <- Ys[
      dat1$R_resid == 1
    ]
    
    dat1$Ys_na <- NA_real_
    dat1$Ys_na[
      dat1$R_na == 1
    ] <- Ys[
      dat1$R_na == 1
    ]
    
    
    dat1$Ys_bal <- NA_real_
    
    dat1$Ys_bal[
      dat1$R_bal == 1
    ] <- Ys[
      dat1$R_bal == 1
    ]
    
    ## =========================================================
    ## Design weights
    ## =========================================================
    
    ## COV
    wC1_strat <- N1 / n2_covopt
    dat1$wC1 <- wC1_strat[dat1$strat]
    
    wC2_strat <- n2_covopt / n1
    
    dat1$wC2 <- NA_real_
    dat1$wC2[
      dat1$R_C == 1
    ] <- wC2_strat[
      dat1$strat[
        dat1$R_C == 1
      ]
    ]
    
    
    ## RESID
    w_resid1_strat <- N1 / n2_resid
    dat1$w_resid1 <- w_resid1_strat[dat1$strat]
    
    w_resid2_strat <- n2_resid / n1
    
    dat1$w_resid2 <- NA_real_
    dat1$w_resid2[
      dat1$R_resid == 1
    ] <- w_resid2_strat[
      dat1$strat[
        dat1$R_resid == 1
      ]
    ]
    
    
    ## NA
    w_na1_strat <- N1 / n2_na
    dat1$w_na1 <- w_na1_strat[dat1$strat]
    
    w_na2_strat <- n2_na / n1
    
    dat1$w_na2 <- NA_real_
    dat1$w_na2[
      dat1$R_na == 1
    ] <- w_na2_strat[
      dat1$strat[
        dat1$R_na == 1
      ]
    ]
    
    
    ## BAL
    w_bal1_strat <-
      N1 / n2_bal
    
    dat1$w_bal1 <-
      w_bal1_strat[
        dat1$strat
      ]
    
    w_bal2_strat <-
      n2_bal / n1
    
    dat1$w_bal2 <- NA_real_
    
    dat1$w_bal2[
      dat1$R_bal == 1
    ] <-
      w_bal2_strat[
        dat1$strat[
          dat1$R_bal == 1
        ]
      ]
    ###################################################################################################
    ###################################################################################################
    
    ## Retrieve the phase-1 IF to use in calibration 
    dat2 = dat1 |> mutate(INF1_1=NULL,INF2_1=NULL,INF3_1=NULL)
    mi_mod3 = glm(Yss ~ 1, data= dat2, family = quasibinomial)
    
    naiveInfl4 =  inf.fun(mi_mod3)
    colnames(naiveInfl4)=paste("INF4_", 1:ncol(naiveInfl4), sep="")
    dat2=cbind(dat2,naiveInfl4)
    
    ###################################################################################################
    
    ## ---------------------------------------------------------
    ## Phase-2 IF: covariance-adjusted design
    ## ---------------------------------------------------------
    
    mi_mod_cov <- glm(
      YsC ~ 1,
      data = dat2[dat2$R_C == 1, ],
      weights = wC1,
      family = quasibinomial()
    )
    
    naiveInfl_cov <-
      inf.fun(mi_mod_cov)
    
    colnames(naiveInfl_cov) <-
      paste(
        "INFC_",
        1:ncol(naiveInfl_cov),
        sep = ""
      )
    
    dat2$INFC_1 <- NA_real_
    
    dat2$INFC_1[
      dat2$R_C == 1
    ] <-
      naiveInfl_cov[, 1]
    
    
    ###################################################################################################
    ### phase-2 opt IF
    
    mi_mod_resid <- glm(
      Ys_resid ~ 1,
      data = dat2[
        dat2$R_resid == 1,
      ],
      weights = w_resid1,
      family = quasibinomial()
    )
    
    IF_resid <-
      inf.fun(mi_mod_resid)
    
    dat2$IFRES_1 <- NA_real_
    
    dat2$IFRES_1[
      dat2$R_resid == 1
    ] <- IF_resid[, 1]
    
    ###################################################################################################
    ### phase-2 NA IF
    
    mi_mod_na <- glm(
      Ys_na ~ 1,
      data = dat2[
        dat2$R_na == 1,
      ],
      weights = w_na1,
      family = quasibinomial()
    )
    
    IF_na <-
      inf.fun(mi_mod_na)
    
    dat2$IFNA_1 <- NA_real_
    
    dat2$IFNA_1[
      dat2$R_na == 1
    ] <- IF_na[, 1]
    
    
    ## ---------------------------------------------------------
    ## Phase-2 IF: balanced design
    ## ---------------------------------------------------------
    
    mi_mod_bal <- glm(
      Ys_bal ~ 1,
      data = dat2[
        dat2$R_bal == 1,
      ],
      weights = w_bal1,
      family = quasibinomial()
    )
    
    IF_bal <-
      inf.fun(mi_mod_bal)
    
    dat2$IFBAL_1 <- NA_real_
    
    dat2$IFBAL_1[
      dat2$R_bal == 1
    ] <- IF_bal[, 1]
    
    #################################################################################################################################    
    #################################################################################################################################
    #################################################################################################################################
    ### Improved design using IFs residuals 
    
    out_resid <- run_threephase_GR(
      dat = dat2,
      R_phase2 = "R_resid",
      w_phase1 = "w_resid1",
      w_phase2 = "w_resid2",
      IF_phase2 = "IFRES"
    )
    
    coefs_resid[i] <-
      coef(out_resid$fit)[1]
    
    
    
    #################################################################################################################################    
    #################################################################################################################################    
    
    
    out_na <- run_threephase_GR(
      dat = dat2,
      R_phase2 = "R_na",
      w_phase1 = "w_na1",
      w_phase2 = "w_na2",
      IF_phase2 = "IFNA"
    )
    
    coefs_na[i] <-
      coef(out_na$fit)[1]
    
    #################################################################################################################################    
    #################################################################################################################################    
    
    out_covopt <- run_threephase_GR(
      dat = dat2,
      R_phase2 = "R_C",
      w_phase1 = "wC1",
      w_phase2 = "wC2",
      IF_phase2 = "INFC"
    )

    coefs_covopt[i] <-
      coef(
        out_covopt$fit
      )[1]
    
    #################################################################################################################################    
    #################################################################################################################################    
    
    out_bal <- run_threephase_GR(
      dat = dat2,
      R_phase2 = "R_bal",
      w_phase1 = "w_bal1",
      w_phase2 = "w_bal2",
      IF_phase2 = "IFBAL"
    )
    
    coefs_bal[i] <-
      coef(out_bal$fit)[1]
    
    coefs_covopt_alt[i] <- coef(out_covopt$fit_alt)[1]
    coefs_na_alt[i]     <- coef(out_na$fit_alt)[1]
    coefs_bal_alt[i]    <- coef(out_bal$fit_alt)[1]
    coefs_resid_alt[i]  <- coef(out_resid$fit_alt)[1]
    
    cal_checks <- c(
      COV_S1   = abs(out_covopt$rel_check_S1),
      COV_N    = abs(out_covopt$rel_check_N),
      COV_S2   = abs(out_covopt$rel_check_S2),
      COV_ALT  = out_covopt$max_cal_error_alt,
      
      RESID_S1  = abs(out_resid$rel_check_S1),
      RESID_N   = abs(out_resid$rel_check_N),
      RESID_S2  = abs(out_resid$rel_check_S2),
      RESID_ALT = out_resid$max_cal_error_alt,
      
      NA_S1   = abs(out_na$rel_check_S1),
      NA_N    = abs(out_na$rel_check_N),
      NA_S2   = abs(out_na$rel_check_S2),
      NA_ALT  = out_na$max_cal_error_alt,
      
      BAL_S1  = abs(out_bal$rel_check_S1),
      BAL_N   = abs(out_bal$rel_check_N),
      BAL_S2  = abs(out_bal$rel_check_S2),
      BAL_ALT = out_bal$max_cal_error_alt
    )
    
    if (max(cal_checks) > 1e-6) {
      
      cat(
        "\nCALIBRATION CHECK > 1e-6",
        "\nScenario:", g,
        "\nReplicate:", i,
        "\n",
        paste(
          names(cal_checks),
          format(cal_checks, scientific = TRUE),
          collapse = "\n"
        ),
        "\n"
      )
    }
    
    max_cal_error_store[i] <- max(cal_checks)
    cal_warn_store[i] <- max(cal_checks) > 1e-6
    
    sqerr_covopt[i] <-
      (coefs_covopt[i] - true_beta_store[i])^2
    
    sqerr_resid[i] <-
      (coefs_resid[i] - true_beta_store[i])^2
    
    sqerr_na[i] <-
      (coefs_na[i] - true_beta_store[i])^2
    
    sqerr_bal[i] <-
      (coefs_bal[i] - true_beta_store[i])^2
    
    if (i %% 250 == 0) {
      cat("\nScenario", g, "Iter:", i)
    }
    
  }
  
  stopifnot(
    all(is.finite(coefs_covopt)),
    all(is.finite(coefs_na)),
    all(is.finite(coefs_bal)),
    all(is.finite(coefs_resid)),
    all(is.finite(coefs_covopt_alt)),
    all(is.finite(coefs_na_alt)),
    all(is.finite(coefs_bal_alt)),
    all(is.finite(coefs_resid_alt))
  )
  paired_estimates <- bind_rows(
    paired_estimates,
    data.frame(
      scenario = scenario,
      replicate = seq_len(Nsims),
      truth = true_beta_store,
      
      Opt_original = coefs_covopt,
      Opt_alternative = coefs_covopt_alt,
      
      P2_original = coefs_na,
      P2_alternative = coefs_na_alt,
      
      Balanced_original = coefs_bal,
      Balanced_alternative = coefs_bal_alt,
      
      Residual_original = coefs_resid,
      Residual_alternative = coefs_resid_alt,
      
      max_cal_error = max_cal_error_store
    )
  )
  var_covopt <-
    var(
      coefs_covopt,
      na.rm = TRUE
    )
  
  var_resid <-
    var(
      coefs_resid,
      na.rm = TRUE
    )
  
  var_na <-
    var(
      coefs_na,
      na.rm = TRUE
    )
  
  var_bal <-
    var(
      coefs_bal,
      na.rm = TRUE
    )
  
    mean_theory_RE_NA_COV <-
      mean(
        theory_RE_cov_store,
        na.rm = TRUE
      )
    
    sd_theory_RE_NA_COV <-
      sd(
        theory_RE_cov_store,
        na.rm = TRUE
      )
    
    mean_theory_RE_RESID_COV <-
      mean(
        theory_RE_resid_store,
        na.rm = TRUE
      )
    
    sd_theory_RE_RESID_COV <-
      sd(
        theory_RE_resid_store,
        na.rm = TRUE
      )

    
    compare_estimators <- function(original, alternative,
                                   truth, design) {
      
      difference <- alternative - original
      
      mse_diff <-
        (alternative - truth)^2 -
        (original - truth)^2
      
      data.frame(
        scenario = scenario,
        design = design,
        
        bias_original = mean(original - truth),
        bias_alternative = mean(alternative - truth),
        
        var_original = var(original),
        var_alternative = var(alternative),
        
        RE_alternative =
          var(original) / var(alternative),
        
        correlation =
          cor(original, alternative),
        
        mean_difference =
          mean(difference),
        
        sd_difference =
          sd(difference),
        
        RMSE_difference =
          sqrt(mean(difference^2)),
        
        relative_RMSE_difference =
          sqrt(mean(difference^2)) / sd(original),
        
        mean_MSE_difference =
          mean(mse_diff),
        
        MCSE_MSE_difference =
          sd(mse_diff) / sqrt(length(mse_diff))
      )
    }
    
    estimator_comparison <- bind_rows(
      estimator_comparison,
      
      compare_estimators(
        coefs_covopt, coefs_covopt_alt,
        true_beta_store, "Opt"
      ),
      
      compare_estimators(
        coefs_na, coefs_na_alt,
        true_beta_store, "P2"
      ),
      
      compare_estimators(
        coefs_bal, coefs_bal_alt,
        true_beta_store, "Balanced"
      ),
      
      compare_estimators(
        coefs_resid, coefs_resid_alt,
        true_beta_store, "Residual"
      )
    )
    
    new_design_results <-
      rbind(
        new_design_results,
        data.frame(
          scenario = scenario,
          
          ## Phase-2 error mechanism
          sens2_1 = sens_ys[1],
          sens2_2 = sens_ys[2],
          sens2_3 = sens_ys[3],
          
          fpr2_1 = fpr_ys[1],
          fpr2_2 = fpr_ys[2],
          fpr2_3 = fpr_ys[3],
          
          ## Phase-1 error mechanism
          sens1_1 = sens_yss[1],
          sens1_2 = sens_yss[2],
          sens1_3 = sens_yss[3],
          
          fpr1_1 = fpr_yss[1],
          fpr1_2 = fpr_yss[2],
          fpr1_3 = fpr_yss[3],
          
          Theory_RE_NA_COV =
            mean_theory_RE_NA_COV,
          
          SD_Theory_RE_NA_COV =
            sd_theory_RE_NA_COV,
          
          Theory_RE_RESID_COV =
            mean_theory_RE_RESID_COV,
          
          SD_Theory_RE_RESID_COV =
            sd_theory_RE_RESID_COV,
          
          Theory_RE_BAL_COV =
            mean(theory_RE_bal_store, na.rm = TRUE),
          
          SD_Theory_RE_BAL_COV =
            sd(theory_RE_bal_store, na.rm = TRUE),
          
          var_covopt = var_covopt,
          var_resid  = var_resid,
          var_na     = var_na,
          var_bal    = var_bal,
          
          Emp_RE_RESID_COV =
            var_resid / var_covopt,
          
          Emp_RE_NA_COV =
            var_na / var_covopt,
          
          Emp_RE_BAL_COV =
            var_bal / var_covopt,
          
          Emp_RE_RESID_COV_alt =
            var(coefs_resid_alt) / var(coefs_covopt_alt),
          
          Emp_RE_NA_COV_alt =
            var(coefs_na_alt) / var(coefs_covopt_alt),
          
          Emp_RE_BAL_COV_alt =
            var(coefs_bal_alt) / var(coefs_covopt_alt),
          
          Pred_RE_first_order =
            mean(
              theory_RE_first_order_store,
              na.rm = TRUE
            ),
          
          SD_Pred_RE_first_order =
            sd(
              theory_RE_first_order_store,
              na.rm = TRUE
            ),
          
          Baseline_fraction_V2 =
            mean(
              baseline_fraction_V2_store,
              na.rm = TRUE
            ),
          
          Mean_V3 =
            mean(
              V3_store,
              na.rm = TRUE
            ),
          
          Q1 = mean(Qhat_store[, 1], na.rm = TRUE),
          Q2 = mean(Qhat_store[, 2], na.rm = TRUE),
          Q3 = mean(Qhat_store[, 3], na.rm = TRUE),
          
          cov32_1 =
            mean(cov_e3e2_store[, 1], na.rm = TRUE),
          
          cov32_2 =
            mean(cov_e3e2_store[, 2], na.rm = TRUE),
          
          cov32_3 =
            mean(cov_e3e2_store[, 3], na.rm = TRUE),
          
          Qnonpos1 =
            mean(Q_nonpos_store[, 1]),
          
          Qnonpos2 =
            mean(Q_nonpos_store[, 2]),
          
          Qnonpos3 =
            mean(Q_nonpos_store[, 3]),
          
          add_cov1 =
            mean(ns_covopt_store[, 1]),
          
          add_cov2 =
            mean(ns_covopt_store[, 2]),
          
          add_cov3 =
            mean(ns_covopt_store[, 3]),
          
          add_resid1 =
            mean(ns_resid_store[, 1]),
          
          add_resid2 =
            mean(ns_resid_store[, 2]),
          
          add_resid3 =
            mean(ns_resid_store[, 3]),
          
          add_na1 =
            mean(ns_na_store[, 1]),
          
          add_na2 =
            mean(ns_na_store[, 2]),
          
          add_na3 =
            mean(ns_na_store[, 3]),
          
          add_bal1 =
            mean(ns_bal_store[, 1]),
          
          add_bal2 =
            mean(ns_bal_store[, 2]),
          
          add_bal3 =
            mean(ns_bal_store[, 3]),
          
          max_cal_error =
            max(max_cal_error_store, na.rm = TRUE),
          
          true_beta =
            mean(true_beta_store),
          
          mean_covopt =
            mean(coefs_covopt),
          
          mean_resid =
            mean(coefs_resid),
          
          mean_na =
            mean(coefs_na),
          
          mean_bal =
            mean(coefs_bal),
          
          bias_covopt =
            mean(coefs_covopt - true_beta_store),
          
          bias_resid =
            mean(coefs_resid - true_beta_store),
          
          bias_na =
            mean(coefs_na - true_beta_store),
          
          bias_bal =
            mean(coefs_bal - true_beta_store),
          cal_warn_rate = mean(cal_warn_store),
          mean_sqerr_covopt =
            mean(sqerr_covopt, na.rm = TRUE),
          
          mean_sqerr_resid =
            mean(sqerr_resid, na.rm = TRUE),
          
          mean_sqerr_na =
            mean(sqerr_na, na.rm = TRUE),
          
          mean_sqerr_bal =
            mean(sqerr_bal, na.rm = TRUE),
          
          ## Paired mean squared-error differences:
          ## positive values favor Opt
          mean_sqerrdiff_P2_Opt =
            mean(
              sqerr_na - sqerr_covopt,
              na.rm = TRUE
            ),
          
          mean_sqerrdiff_RESID_Opt =
            mean(
              sqerr_resid - sqerr_covopt,
              na.rm = TRUE
            ),
          
          mean_sqerrdiff_BAL_Opt =
            mean(
              sqerr_bal - sqerr_covopt,
              na.rm = TRUE
            ),
          se_sqerrdiff_P2_Opt =
            sd(
              sqerr_na - sqerr_covopt,
              na.rm = TRUE
            ) / sqrt(Nsims),
          
          se_sqerrdiff_RESID_Opt =
            sd(
              sqerr_resid - sqerr_covopt,
              na.rm = TRUE
            ) / sqrt(Nsims),
          
          se_sqerrdiff_BAL_Opt =
            sd(
              sqerr_bal - sqerr_covopt,
              na.rm = TRUE
            ) / sqrt(Nsims)
        )
      )
}






## =========================================================
## Figure 3: empirical relative variance across heterogeneous
## measurement-error DGMs
## =========================================================

library(ggplot2)
library(dplyr)
library(tidyr)

fig3_dat <-
  new_design_results |>
  dplyr::mutate(
    DGM = sub(
      "^DGM ",
      "",
      as.character(scenario)
    )
  ) |>
  dplyr::select(
    DGM,
    Emp_RE_NA_COV_alt,
    Emp_RE_BAL_COV_alt
  ) |>
  tidyr::pivot_longer(
    cols = c(
      Emp_RE_NA_COV_alt,
      Emp_RE_BAL_COV_alt
    ),
    names_to = "Design",
    values_to = "RelativeVariance"
  ) |>
  dplyr::mutate(
    Design = dplyr::recode(
      Design,
      Emp_RE_NA_COV_alt = "P2",
      Emp_RE_BAL_COV_alt = "Balanced"
    ),
    DGM = factor(
      DGM,
      levels = c(
        "F", "E", "D", "C", "B", "A"
      )
    )
  )


fig3 <-
  ggplot(
    fig3_dat,
    aes(
      x = RelativeVariance,
      y = DGM,
      colour = Design,
      shape = Design
    )
  ) +

  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    linewidth = 0.5,
    colour = "black"
  ) +

  geom_point(
    size = 3.2
  ) +

  scale_colour_manual(
    values = c(
      "P2" = "#D81B1B",
      "Balanced" = "#2E6CCB"
    )
  ) +

  scale_shape_manual(
    values = c(
      "P2" = 16,
      "Balanced" = 15
    )
  ) +

  scale_x_continuous(
    name = "Empirical relative efficiency",
    expand = expansion(
      mult = c(0.03, 0.05)
    )
  ) +

  scale_y_discrete(
    name = "Data-generating mechanism"
  ) +

  labs(
    colour = NULL,
    shape = NULL
  ) +

  theme_bw(
    base_size = 12
  ) +

  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.key = element_blank(),

    panel.grid.major.y =
      element_line(
        colour = "grey85"
      ),

    panel.grid.major.x =
      element_blank(),

    panel.grid.minor =
      element_blank(),

    panel.border =
      element_rect(
        linewidth = 0.7
      ),

    axis.title =
      element_text(
        face = "bold"
      ),

    axis.text =
      element_text(
        colour = "black"
      ),

    plot.margin =
      margin(
        8, 12, 8, 8
      )
  )


fig3




pdf("/Users/joshslone/Desktop/PhD/Research/3-phase/Paper/fig3_new.pdf",width = 8,height=5.5)

fig3

dev.off() #turn off develop



print(
  estimator_comparison |>
    select(
      scenario, design,
      bias_original, bias_alternative,
      RE_alternative,
      correlation,
      relative_RMSE_difference
    ) |>
    as.data.frame(),
  row.names = FALSE,
  digits = 5
)

new_design_results |>
  select(
    scenario,
    Emp_RE_NA_COV,
    Emp_RE_NA_COV_alt,
    Emp_RE_BAL_COV,
    Emp_RE_BAL_COV_alt,
    Emp_RE_RESID_COV,
    Emp_RE_RESID_COV_alt,
    max_cal_error,
    cal_warn_rate
  ) |>
  as.data.frame() |>
  print(row.names = FALSE, digits = 5)


stopifnot(
  nrow(estimator_comparison) == 24,
  nrow(new_design_results) == 6,
  nrow(paired_estimates) == 6 * Nsims
)

saveRDS(
  list(
    estimator_comparison = estimator_comparison,
    new_design_results = new_design_results,
    paired_estimates = paired_estimates,
    Nsims = Nsims
  ),
  "/Users/joshslone/Desktop/PhD/Research/3-phase/Code/Results/fig3_estimator_comparison_1000.rds"
)