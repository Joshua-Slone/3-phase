rm(list = ls())

set.seed(1234)

library(dplyr)
library(survey)
library(stratallo)


# -----------------------------
# Fixed simulation settings
# -----------------------------
N      <- 50000
n1     <- 800
Nsims  <- 1000
Nstrat <- 3

prob <- c(0.3, 0.15, 0.4)
N1   <- c(8500, 18500, 23000)

## Additional Phase-2 wave-2 audit budgets
audit_grid <- c(0,1200,2400)

n_budget <- length(audit_grid)

## Existing Phase-2 wave-1 / Phase-3 sample size
initial_n2 <- n1 * Nstrat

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
  ## Carry forward the calibrated auxiliary total,
  ## but retain the original overall Phase-3 design weights
  ###############################################################
  
  ## Conditional Phase-3 design weight d3
  d3 <- dat[[w_phase2]]
  
  ## Base Phase-3 weight:
  ## d2 * d3 = 1 / pi_i
  dat$w3_base <- NA_real_
  
  dat$w3_base[idx2] <-
    dat[[w_phase1]][idx2] *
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
    dat = dat,
    cal1 = cal1,
    cal2 = cal2,
    pop_stage2 = pop_stage2,
    rel_check_S2 = rel_check_S2,
    rel_check_N = rel_check_N,
    rel_check_S1 = rel_check_S1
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

audit_results <-
  data.frame()

for (g in seq_len(nrow(dgm_grid))) {
  
  ## ---------------------------------------------------------
  ## Phase-2 measurement mechanism: Y* | Y
  ## ---------------------------------------------------------
  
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
  
  
  ## ---------------------------------------------------------
  ## Phase-1 measurement mechanism: Y** | Y*
  ## ---------------------------------------------------------
  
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

  ## ---------------------------------------------------------
  ## Audit-budget diagnostics
  ## ---------------------------------------------------------
  
  max_cal_error_store <- rep(NA_real_, Nsims)
  
  Qhat_store <-
    matrix(
      NA_real_,
      Nsims,
      Nstrat
    )
  
  var_e2_store <-
    matrix(
      NA_real_,
      Nsims,
      Nstrat
    )
  
  cov_e3e2_store <-
    matrix(
      NA_real_,
      Nsims,
      Nstrat
    )
  
  Q_nonpos_store <-
    matrix(
      FALSE,
      Nsims,
      Nstrat
    )
  
  pred_RE_component_store <-
    matrix(
      NA_real_,
      nrow = Nsims,
      ncol = n_budget
    )
  
  pred_RE_total_store <-
    matrix(
      NA_real_,
      nrow = Nsims,
      ncol = n_budget
    )
  
  coef_budget_store <-
    matrix(
      NA_real_,
      nrow = Nsims,
      ncol = n_budget
    )
  
  VQ_budget_store <-
    matrix(
      NA_real_,
      nrow = Nsims,
      ncol = n_budget
    )
  
  VA_store <-
    rep(
      NA_real_,
      Nsims
    )
  
  rho_Q_store <- rep(NA_real_, Nsims)
  
  allocation_budget_store <-
    array(
      NA_real_,
      dim = c(
        Nsims,
        n_budget,
        Nstrat
      )
    )
  
  true_beta_store <-
    rep(NA_real_, Nsims)
  
  scenario <- dgm_grid$scenario[g]
  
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
    
    VA_hat <-
      sum(
        N1^2 *
          (1 / n1 - 1 / N1) *
          var_e3
      )
    
    VA_store[i] <- VA_hat
    
    nonpos_Q <- Qhat <= 0
    
    Q_nonpos_store[i, ] <- nonpos_Q

    var_e2_store[i, ] <- var_e2
    
    ## =========================================================
    ## Audit-budget analysis
    ##
    ## Qhat is estimated ONCE from Phase-2 wave-1 / Phase-3
    ## and held fixed across all candidate audit budgets.
    ## =========================================================
    
    ## =========================================================
    ## Common random ordering for Phase-2 wave-2 sampling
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
    
    
    ## Existing Phase-2 allocation at b = 0
    n2_initial <- rep(n1, Nstrat)
    
    ## Allocation-dependent variance with no additional audits
    VQ_initial <-
      sum(
        N1^2 *
          (1 / n2_initial - 1 / N1) *
          Qhat
      )
    
    ## Predicted total first-order variance at b = 0
    Vtotal_initial <-
      VA_hat +
      VQ_initial
    rho_Q_store[i] <-
      VQ_initial / Vtotal_initial
    
    for (bb in seq_along(audit_grid)) {
      
      b <- audit_grid[bb]
      
      ## Final total Phase-2 sample size under this audit budget
      target_n2_b <-
        initial_n2 + b
      
      ## -------------------------------------------------------
      ## Optimal bounded allocation for this audit budget
      ## -------------------------------------------------------
      
      
      ## -------------------------------------------------------
      ## Optimal bounded allocation for this audit budget
      ## -------------------------------------------------------
      
      if (b == 0) {
        
        ## No additional Phase-2 sampling:
        ## final Phase-2 sample equals wave-1 / Phase-3 sample
        n2_opt_b <-
          n2_initial
        
      } else {
        
        active_Q <-
          which(Qhat > 0)
        
        nonpos_Q <-
          Qhat <= 0
        
        ## Begin with every stratum at its existing
        ## Phase-2 wave-1 sample size
        n2_opt_b <-
          rep(
            n1,
            Nstrat
          )
        
        if (length(active_Q) == 0) {
          
          stop(
            paste0(
              "All Qhat values are nonpositive in scenario ",
              scenario,
              ", replicate ",
              i,
              ". Positive audit budget cannot be allocated."
            )
          )
          
        } else {
          
          ## Strata with Qhat <= 0 remain at the lower bound.
          ## Allocate the complete remaining final Phase-2 sample
          ## across strata with Qhat > 0.
          n_remaining_b <-
            target_n2_b -
            sum(
              n2_opt_b[nonpos_Q]
            )
          
          score_active <-
            N1[active_Q] *
            sqrt(
              Qhat[active_Q]
            )
          
          out_opt_b <-
            opt(
              n = n_remaining_b,
              A = score_active,
              m = rep(
                n1,
                length(active_Q)
              ),
              M = N1[active_Q]
            )
          
          n2_opt_b[active_Q] <-
            round_allocation(
              out_opt_b,
              total = n_remaining_b,
              lower = rep(
                n1,
                length(active_Q)
              ),
              upper = N1[active_Q]
            )
        }
      }
      
      ## Additional wave-2 allocation
      ns_opt_b <-
        n2_opt_b - n1
      
      stopifnot(
        sum(ns_opt_b) == b,
        sum(n2_opt_b) == initial_n2 + b,
        all(ns_opt_b >= 0),
        all(n2_opt_b >= n1),
        all(n2_opt_b <= N1)
      )
      
      if (b == 0) {
        stopifnot(
          all(n2_opt_b == n1),
          all(ns_opt_b == 0)
        )
      }
      
      allocation_budget_store[
        i,
        bb,
      ] <- ns_opt_b
      
      
      ## -------------------------------------------------------
      ## Predicted allocation-dependent variance
      ## -------------------------------------------------------
      
      VQ_b <-
        sum(
          N1^2 *
            (1 / n2_opt_b - 1 / N1) *
            Qhat
        )
      
      VQ_budget_store[
        i,
        bb
      ] <- VQ_b
      
      
      ## -------------------------------------------------------
      ## Predicted RE:
      ## allocation-dependent component only
      ## -------------------------------------------------------
      
      pred_RE_component_store[
        i,
        bb
      ] <-
        VQ_initial / VQ_b
      
      
      ## -------------------------------------------------------
      ## Predicted RE:
      ## total first-order variance
      ## -------------------------------------------------------
      
      pred_RE_total_store[
        i,
        bb
      ] <-
        Vtotal_initial /
        (
          VA_hat +
            VQ_b
        )
      
      
      ## -------------------------------------------------------
      ## Select additional Phase-2 records
      ## -------------------------------------------------------
      
      sp_opt_b <-
        integer(0)
      
      for (t in seq_len(Nstrat)) {
        
        sp_t <-
          head(
            wave2_order[[t]],
            ns_opt_b[t]
          )
        
        sp_opt_b <-
          c(
            sp_opt_b,
            sp_t
          )
      }
      
      R_opt_b <-
        as.integer(
          dat1$R == 1
        )
      
      R_opt_b[sp_opt_b] <- 1L
      
      Ys_opt_b <-
        rep(
          NA_real_,
          nrow(dat1)
        )
      
      Ys_opt_b[
        R_opt_b == 1
      ] <-
        Ys[
          R_opt_b == 1
        ]
      
      
      ## Phase-1 -> Phase-2 design weight
      w1_strat_b <-
        N1 / n2_opt_b
      
      w1_b <-
        w1_strat_b[
          dat1$strat
        ]
      
      
      ## Conditional Phase-2 -> Phase-3 design weight
      w2_strat_b <-
        n2_opt_b / n1
      
      w2_b <-
        rep(
          NA_real_,
          nrow(dat1)
        )
      
      w2_b[
        R_opt_b == 1
      ] <-
        w2_strat_b[
          dat1$strat[
            R_opt_b == 1
          ]
        ]
      
      dat_budget <- dat1
      
      dat_budget$R_budget  <- R_opt_b
      dat_budget$Ys_budget <- Ys_opt_b
      dat_budget$w1_budget <- w1_b
      dat_budget$w2_budget <- w2_b
      
      dat_budget <-
        dat_budget |>
        dplyr::select(
          -any_of(
            c(
              "INF1_1",
              "INF2_1",
              "INF3_1"
            )
          )
        )
      
      mi_mod3 <-
        glm(
          Yss ~ 1,
          data = dat_budget,
          family = quasibinomial()
        )
      
      IF_phase1_budget <-
        inf.fun(mi_mod3)
      
      dat_budget$INF4_1 <-
        IF_phase1_budget[, 1]
      
      mi_mod_budget <-
        glm(
          Ys_budget ~ 1,
          data = dat_budget[
            dat_budget$R_budget == 1,
          ],
          weights = w1_budget,
          family = quasibinomial()
        )
      
      IF_budget <-
        inf.fun(
          mi_mod_budget
        )
      
      dat_budget$IFBUDGET_1 <-
        NA_real_
      
      dat_budget$IFBUDGET_1[
        dat_budget$R_budget == 1
      ] <-
        IF_budget[, 1]
      
      out_budget <-
        run_threephase_GR(
          dat = dat_budget,
          R_phase2 = "R_budget",
          w_phase1 = "w1_budget",
          w_phase2 = "w2_budget",
          IF_phase2 = "IFBUDGET"
        )
      budget_cal_checks <-
        c(
          S1 = abs(out_budget$rel_check_S1),
          N  = abs(out_budget$rel_check_N),
          S2 = abs(out_budget$rel_check_S2)
        )
      
      if (max(budget_cal_checks) > 1e-6) {
        
        warning(
          paste0(
            "Calibration check > 1e-6: scenario ",
            scenario,
            ", replication ",
            i,
            ", additional n2 = ",
            b
          )
        )
      }
      coef_budget_store[
        i,
        bb
      ] <-
        coef(
          out_budget$fit
        )[1]
    }
    
    
    if (i %% 250 == 0) {
      cat("\nScenario", g, "Iter:", i)
    }
    
  }
  
  ## =========================================================
  ## Summarize audit-budget results
  ## =========================================================
  
  baseline_col <-
    which(
      audit_grid == 0
    )
  
  var_budget <-
    apply(
      coef_budget_store,
      2,
      var,
      na.rm = TRUE
    )
  
  emp_RE_budget <-
    var_budget[baseline_col] /
    var_budget
  
  
  mean_pred_component <-
    colMeans(
      pred_RE_component_store,
      na.rm = TRUE
    )
  
  mean_pred_total <-
    colMeans(
      pred_RE_total_store,
      na.rm = TRUE
    )
  
    audit_results_g <-
      data.frame(
        scenario = scenario,
        sens2_1 = sens_ys[1],
        sens2_2 = sens_ys[2],
        sens2_3 = sens_ys[3],
        
        fpr2_1 = fpr_ys[1],
        fpr2_2 = fpr_ys[2],
        fpr2_3 = fpr_ys[3],
        
        sens1_1 = sens_yss[1],
        sens1_2 = sens_yss[2],
        sens1_3 = sens_yss[3],
        
        fpr1_1 = fpr_yss[1],
        fpr1_2 = fpr_yss[2],
        fpr1_3 = fpr_yss[3],
        additional_n2 = audit_grid,
        Qnonpos1 =
          mean(
            Q_nonpos_store[, 1]
          ),
        
        Qnonpos2 =
          mean(
            Q_nonpos_store[, 2]
          ),
        
        Qnonpos3 =
          mean(
            Q_nonpos_store[, 3]
          ),
        
        Pred_RE_component =
          mean_pred_component,
        
        Pred_RE_total =
          mean_pred_total,
        
        Emp_RE =
          emp_RE_budget,
        
        Emp_variance =
          var_budget,
        
        mean_add_stratum1 =
          apply(
            allocation_budget_store[, , 1],
            2,
            mean,
            na.rm = TRUE
          ),
        
        mean_add_stratum2 =
          apply(
            allocation_budget_store[, , 2],
            2,
            mean,
            na.rm = TRUE
          ),
        
        mean_add_stratum3 =
          apply(
            allocation_budget_store[, , 3],
            2,
            mean,
            na.rm = TRUE
          ),Baseline_fraction_VQ =
          mean(
            rho_Q_store,
            na.rm = TRUE
          )
      )     

audit_results <-
  rbind(
    audit_results,
    audit_results_g
  )

}

saveRDS(
  audit_results,
  "/Users/joshslone/Desktop/PhD/Research/3-phase/Code/Results/audit_results_1.rds"
)


## =========================================================
## Smoke-test output
## =========================================================

print(
  audit_results
)

## Check that mean stratum allocations sum to each budget
audit_results <-
  audit_results |>
  mutate(
    mean_add_total =
      mean_add_stratum1 +
      mean_add_stratum2 +
      mean_add_stratum3
  )

print(
  audit_results |>
    select(
      scenario,
      additional_n2,
      Pred_RE_component,
      Pred_RE_total,
      Emp_RE,
      Emp_variance,
      mean_add_stratum1,
      mean_add_stratum2,
      mean_add_stratum3,
      mean_add_total
    )
)


## =========================================================
## Predicted and empirical efficiency with increasing
## Phase-2 wave-2 sample size
## =========================================================

library(dplyr)
library(tidyr)
library(ggplot2)


## ---------------------------------------------------------
## Plotting data
## ---------------------------------------------------------

fig_budget_dat <-
  audit_results |>
  mutate(
    DGM = factor(
      scenario,
      levels = paste0(
        "DGM ",
        LETTERS[1:6]
      )
    )
  ) |>
  select(
    DGM,
    additional_n2,
    Pred_RE_component,
    Pred_RE_total,
    Emp_RE
  ) |>
  pivot_longer(
    cols = c(
      Pred_RE_component,
      Pred_RE_total,
      Emp_RE
    ),
    names_to = "Quantity",
    values_to = "RE"
  ) |>
  mutate(
    Quantity = recode(
      Quantity,
      Pred_RE_component =
        "Predicted allocation-dependent",
      Pred_RE_total =
        "Predicted first-order",
      Emp_RE =
        "Empirical"
    ),
    Quantity = factor(
      Quantity,
      levels = c(
        "Empirical",
        "Predicted first-order",
        "Predicted allocation-dependent"
      )
    )
  )


## ---------------------------------------------------------
## Figure
## ---------------------------------------------------------

fig_budget_dat1 = fig_budget_dat |> filter(Quantity != "Predicted allocation-dependent")

fig_budget <-
  ggplot(
    fig_budget_dat1,
    aes(
      x = additional_n2,
      y = RE,
      group = Quantity,
      linetype = Quantity,
      shape = Quantity
    )
  ) +
  
  ## Reference: no efficiency gain
  geom_hline(
    yintercept = 1,
    linetype = "dotted",
    linewidth = 0.4
  ) +
  
  geom_line(
    linewidth = 0.65
  ) +
  
  geom_point(
    size = 2.3
  ) +
  
  facet_wrap(
    ~DGM,
    nrow = 2
  ) +
  
  scale_x_continuous(
    breaks = c(
      0,
      1200,
      2400
    ),
    labels = c(
      "0",
      "1,200",
      "2,400"
    )
  ) +

labs(
  x = "Additional Phase-2 sample",
  y = "Relative efficiency",
  linetype = NULL,
  shape = NULL
)+
  
  theme_classic(
    base_size = 11
  ) +
  
  theme(
    legend.position = "top",
    legend.box = "horizontal",
    
    strip.background = element_rect(
      fill = NA,
      linewidth = 0.5
    ),
    
    strip.text = element_text(
      size = 10
    ),
    
    axis.title = element_text(
      size = 11
    ),
    
    axis.text = element_text(
      size = 9.5
    ),
    
    panel.spacing = unit(
      0.8,
      "lines"
    ),
    
    plot.margin = margin(
      8,
      10,
      8,
      8
    )
  )




fig_budget <-
  ggplot(
    fig_budget_dat1,
    aes(
      x = additional_n2,
      y = RE,
      group = Quantity,
      linetype = Quantity,
      shape = Quantity
    )
  ) +
  
  ## Reference: no efficiency gain
  geom_hline(
    yintercept = 1,
    linetype = "dotted",
    linewidth = 0.4
  ) +
  
  geom_line(
    linewidth = 0.7
  ) +
  
  geom_point(
    size = 2.5
  ) +
  
  facet_wrap(
    ~DGM,
    nrow = 2
  ) +
  
  scale_x_continuous(
    breaks = c(
      0,
      1200,
      2400
    ),
    labels = c(
      "0",
      "1,200",
      "2,400"
    ),
    expand = expansion(
      mult = c(0.04, 0.04)
    )
  ) +
  
  scale_y_continuous(
    breaks = seq(
      1,
      2,
      by = 0.25
    ),
    limits = c(
      0.97,
      2.02
    ),
    labels = scales::label_number(
      accuracy = 0.01
    ),
    expand = expansion(
      mult = c(0, 0)
    )
  ) +
  
  labs(
    x = "Phase-2 wave-2 sample",
    y = "Relative efficiency",
    linetype = NULL,
    shape = NULL
  ) +
  
  theme_classic(
    base_size = 11
  ) +
  
  theme(
    legend.position = "top",
    legend.box = "horizontal",
    
    strip.background = element_rect(
      fill = NA,
      linewidth = 0.5
    ),
    
    strip.text = element_text(
      size = 10
    ),
    
    axis.title = element_text(
      size = 11
    ),
    
    axis.text = element_text(
      size = 9.5
    ),
    
    panel.spacing = unit(
      0.8,
      "lines"
    ),
    
    plot.margin = margin(
      8,
      10,
      8,
      8
    )
  )

pdf("/Users/joshslone/Desktop/PhD/Research/3-phase/Paper/fig_budget_1.pdf",width = 8,height=5.5)

fig_budget

dev.off() #turn off develop
