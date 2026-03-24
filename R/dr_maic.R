#' Doubly Robust MAIC Estimation
#'
#' Estimates a population-adjusted treatment effect using the doubly robust
#' (augmented) MAIC estimator. This combines inverse probability weighting
#' (MAIC) with outcome regression (parametric g-computation / STC) into a
#' single estimator that is consistent if *either* the weight model *or*
#' the outcome model is correctly specified.
#'
#' @details
#' **Statistical framework:**
#'
#' Let study A (index) provide IPD with outcome \eqn{Y_i} and covariates
#' \eqn{X_i}, and study B (comparator) provide AgD with outcome summary
#' statistic \eqn{\hat{\theta}_B}. MAIC weights \eqn{\omega_i} target the
#' covariate distribution of population B.
#'
#' Three estimators are implemented:
#'
#' **(1) Standard MAIC (IPW):**
#' \deqn{\hat{\theta}_{MAIC} = \frac{\sum_i \omega_i Y_i}{\sum_i \omega_i}}
#'
#' **(2) Standardised Treatment Comparison / g-computation (STC):**
#' \deqn{\hat{\theta}_{STC} = \frac{\sum_i \omega_i \hat{m}(X_i)}{\sum_i \omega_i}}
#' where \eqn{\hat{m}(X_i) = \hat{E}[Y \mid X_i]} from an outcome regression
#' model fitted on the IPD.
#'
#' **(3) Doubly Robust / Augmented estimator (DR-MAIC):**
#' \deqn{\hat{\theta}_{DR} = \hat{\theta}_{STC} + \frac{\sum_i \omega_i (Y_i - \hat{m}(X_i))}{\sum_i \omega_i}}
#'
#' The DR estimator equals the MAIC estimator plus a bias-correction term
#' based on outcome model residuals, weighted towards population B. It is
#' consistent if either (i) the weights \eqn{\omega_i} correctly balance
#' covariates (outcome model may be misspecified), or (ii) the outcome model
#' \eqn{\hat{m}} is correctly specified (weights may be misspecified) —
#' the double robustness property (Lunceford and Davidian, 2004; Tan, 2010;
#' Remiro-Azocar, 2022).
#'
#' The indirect treatment comparison is then:
#' \deqn{\hat{\Delta} = \hat{\theta}_{DR,A} - \hat{\theta}_B}
#'
#' For binary outcomes the comparison can be on the risk difference, log-risk
#' ratio, or log-odds ratio scale. For time-to-event outcomes, the log-hazard
#' ratio is estimated via a weighted Cox model (or Weibull regression).
#'
#' **Alignment with guidelines:**
#' - NICE DSU TSD 18 (Phillippo et al., 2016; 2020)
#' - Cochrane Handbook Chapter 23 (Dias et al.)
#' - ISPOR Task Force on Indirect Treatment Comparisons
#' - Remiro-Azócar et al. (2022) *Statistics in Medicine*
#'
#' @param maic_weights An object of class `"maic_weights"` from [compute_weights()].
#' @param outcome_var Character string; name of the outcome column in the IPD.
#' @param outcome_type Character string; type of outcome:
#'   `"binary"` (default), `"continuous"`, or `"tte"` (time-to-event).
#' @param time_var Character string; for `outcome_type = "tte"`, the name of
#'   the time variable in the IPD.
#' @param comparator_estimate Numeric; the outcome estimate from the comparator
#'   (AgD) study B. For binary outcomes, a proportion; for TTE, a median survival
#'   or log-HR depending on `effect_measure`.
#' @param comparator_se Numeric; standard error of `comparator_estimate`.
#'   Used for variance estimation of the ITC.
#' @param effect_measure Character string; scale for the treatment effect:
#'   `"RD"` (risk difference), `"RR"` (risk ratio), `"OR"` (odds ratio),
#'   `"HR"` (hazard ratio). Default is `"OR"` for binary, `"HR"` for TTE,
#'   `"MD"` (mean difference) for continuous.
#' @param outcome_model_formula A formula for the outcome regression model.
#'   If `NULL` (default), uses all matched covariates as predictors.
#' @param outcome_model_family GLM family for outcome model. Default `binomial()`
#'   for binary outcomes, `gaussian()` for continuous.
#' @param additional_covariates Character vector of additional prognostic
#'   covariates to include in the outcome model (beyond matched variables).
#'   These improve efficiency but are not required for the DR property.
#' @param alpha Significance level for confidence intervals. Default 0.05.
#'
#' @return A list of class `"dr_maic"` containing:
#' \describe{
#'   \item{`theta_maic`}{MAIC (IPW) estimate in population B.}
#'   \item{`theta_stc`}{STC (g-computation) estimate in population B.}
#'   \item{`theta_dr`}{Doubly robust estimate in population B.}
#'   \item{`theta_comparator`}{Comparator estimate (from AgD).}
#'   \item{`itc_maic`}{Indirect treatment comparison (MAIC): A vs B effect.}
#'   \item{`itc_stc`}{Indirect treatment comparison (STC): A vs B effect.}
#'   \item{`itc_dr`}{Indirect treatment comparison (DR): A vs B effect.}
#'   \item{`effect_measure`}{Effect measure used.}
#'   \item{`outcome_model`}{Fitted outcome model object.}
#'   \item{`residuals`}{Outcome model residuals (Y_i - m_hat_i).}
#'   \item{`dr_correction`}{The augmentation term (STC correction).}
#'   \item{`maic_weights`}{The `maic_weights` object used.}
#'   \item{`n`}{Original sample size.}
#'   \item{`ess`}{Effective sample size.}
#' }
#'
#' @references
#' Remiro-Azócar A, Heath A, Baio G. (2022). Methods for population-adjusted
#' indirect comparisons in health technology appraisal. *Medical Decision Making*,
#' 42(3), 386-401.
#'
#' Lunceford JK, Davidian M. (2004). Stratification and weighting via the
#' propensity score in estimation of causal treatment effects. *Statistics
#' in Medicine*, 23(19), 2937-2960.
#'
#' Tan Z. (2010). Bounded, efficient and doubly robust estimation with inverse
#' weighting. *Biometrika*, 97(3), 661-682.
#'
#' Phillippo DM, Ades AE, Dias S, et al. (2016). *NICE DSU Technical Support
#' Document 18: Methods for population-adjusted indirect comparisons in
#' submissions to NICE*.
#'
#' @examples
#' \donttest{
#' data(nsclc_ipd)
#' data(nsclc_agd)
#'
#' # Step 1: Compute weights
#' w <- compute_weights(
#'   ipd            = nsclc_ipd,
#'   target_moments = c(age = nsclc_agd$mean_age,
#'                      ecog   = nsclc_agd$prop_ecog1,
#'                      smoker = nsclc_agd$prop_smoker),
#'   match_vars     = c("age", "ecog", "smoker")
#' )
#'
#' # Step 2: DR-MAIC for binary outcome
#' res <- dr_maic(
#'   maic_weights         = w,
#'   outcome_var          = "response",
#'   outcome_type         = "binary",
#'   comparator_estimate  = nsclc_agd$response_rate,
#'   comparator_se        = nsclc_agd$response_se,
#'   effect_measure       = "OR"
#' )
#' print(res)
#' summary(res)
#'
#' }
#' @export
dr_maic <- function(maic_weights,
                    outcome_var,
                    outcome_type            = c("binary", "continuous", "tte"),
                    time_var                = NULL,
                    comparator_estimate,
                    comparator_se           = NULL,
                    effect_measure          = NULL,
                    outcome_model_formula   = NULL,
                    outcome_model_family    = NULL,
                    additional_covariates   = NULL,
                    alpha                   = 0.05) {

  outcome_type <- match.arg(outcome_type)

  if (!inherits(maic_weights, "maic_weights"))
    stop("`maic_weights` must be a `maic_weights` object from compute_weights().")

  ipd        <- maic_weights$ipd
  w_norm     <- maic_weights$weights
  match_vars <- maic_weights$match_vars
  n          <- nrow(ipd)

  if (!outcome_var %in% names(ipd))
    stop("Outcome variable '", outcome_var, "' not found in IPD.")

  Y <- ipd[[outcome_var]]

  ## ---- Default effect measure ----------------------------------------------
  if (is.null(effect_measure)) {
    effect_measure <- switch(outcome_type,
                             binary     = "OR",
                             continuous = "MD",
                             tte        = "HR")
  }

  ## ---- Step 1: Standard MAIC (IPW) estimate --------------------------------
  if (outcome_type == "tte") {
    if (is.null(time_var))
      stop("For TTE outcomes, `time_var` must be specified.")
    time_data <- ipd[[time_var]]
    # Weighted Cox model
    surv_form    <- as.formula(paste0("Surv(", time_var, ",", outcome_var, ") ~ 1"))
    cox_null     <- survival::coxph(surv_form, data = ipd, weights = w_norm * n)
    theta_maic   <- coef(cox_null)[1]   # log-HR relative to unweighted
    # For TTE MAIC: weighted KM-based restricted mean survival or median
    # Here we store weighted cumulative hazard
    theta_maic   <- .weighted_median_survival(time_data, Y, w_norm)
  } else {
    # Weighted mean of outcome
    theta_maic   <- sum(w_norm * Y)
  }

  ## ---- Step 2: Outcome regression model (STC / g-computation) -------------
  pred_vars <- c(match_vars, additional_covariates)
  pred_vars <- pred_vars[pred_vars %in% names(ipd)]

  if (is.null(outcome_model_formula)) {
    if (outcome_type == "tte") {
      outcome_model_formula <- as.formula(
        paste0("Surv(", time_var, ",", outcome_var, ") ~ ",
               paste(pred_vars, collapse = " + ")))
    } else {
      outcome_model_formula <- as.formula(
        paste0(outcome_var, " ~ ", paste(pred_vars, collapse = " + ")))
    }
  }

  if (is.null(outcome_model_family)) {
    outcome_model_family <- switch(outcome_type,
                                   binary     = binomial(link = "logit"),
                                   continuous = gaussian(),
                                   tte        = NULL)
  }

  outcome_model <- tryCatch({
    if (outcome_type == "tte") {
      survival::coxph(outcome_model_formula, data = ipd)
    } else {
      glm(outcome_model_formula, data = ipd, family = outcome_model_family)
    }
  }, error = function(e) {
    stop("Outcome model failed: ", e$message,
         "\n  Check that all variables in outcome_model_formula exist in the IPD.")
  })

  ## ---- Generate predictions ------------------------------------------------
  if (outcome_type == "tte") {
    # Weighted baseline hazard from Cox; predict survival at target population
    m_hat  <- predict(outcome_model, type = "risk")   # relative risk
    # For DR correction, use linear predictor residuals
    resid_outcome <- Y - (1 - exp(-m_hat))            # approximate
  } else {
    m_hat         <- predict(outcome_model, type = "response")
    resid_outcome <- Y - m_hat
  }

  ## ---- STC estimate (g-computation) ----------------------------------------
  # E_B[m(X)] ≈ weighted mean of predictions (MAIC weights target B)
  theta_stc <- sum(w_norm * m_hat)

  ## ---- DR-MAIC estimator ---------------------------------------------------
  # theta_DR = theta_STC + weighted_mean(residuals)
  # This equals theta_MAIC when model is perfect (residuals → 0)
  # and equals theta_STC when weights are perfect (correction → 0)
  dr_correction <- sum(w_norm * resid_outcome)
  theta_dr      <- theta_stc + dr_correction

  ## ---- Indirect Treatment Comparison ---------------------------------------
  theta_B <- comparator_estimate

  # Transform to effect scale
  itc_maic <- .compute_itc(theta_maic, theta_B, effect_measure)
  itc_stc  <- .compute_itc(theta_stc,  theta_B, effect_measure)
  itc_dr   <- .compute_itc(theta_dr,   theta_B, effect_measure)

  ## ---- Variance estimation -------------------------------------------------
  # Sandwich variance for DR estimator (approximate)
  var_dr    <- .dr_variance(Y, m_hat, w_norm, theta_dr, outcome_type)
  var_B     <- if (!is.null(comparator_se)) comparator_se^2 else NA_real_

  # For ITC: Var(theta_A - theta_B) = Var(theta_A) + Var(theta_B) [independence]
  var_itc_dr   <- var_dr + ifelse(is.na(var_B), 0, var_B)
  se_itc_dr    <- sqrt(var_itc_dr)

  z_alpha <- qnorm(1 - alpha / 2)

  ci_lower <- itc_dr - z_alpha * se_itc_dr
  ci_upper <- itc_dr + z_alpha * se_itc_dr

  ## ---- Return ---------------------------------------------------------------
  out <- structure(
    list(
      theta_maic          = theta_maic,
      theta_stc           = theta_stc,
      theta_dr            = theta_dr,
      theta_comparator    = theta_B,
      itc_maic            = itc_maic,
      itc_stc             = itc_stc,
      itc_dr              = itc_dr,
      se_dr               = sqrt(var_dr),
      se_itc_dr           = se_itc_dr,
      ci_lower            = ci_lower,
      ci_upper            = ci_upper,
      effect_measure      = effect_measure,
      outcome_type        = outcome_type,
      outcome_model       = outcome_model,
      m_hat               = m_hat,
      residuals           = resid_outcome,
      dr_correction       = dr_correction,
      maic_weights        = maic_weights,
      n                   = n,
      ess                 = maic_weights$ess,
      alpha               = alpha
    ),
    class = "dr_maic"
  )

  invisible(out)
}


#' @export
print.dr_maic <- function(x, ...) {
  cat("\n=== Doubly Robust MAIC (drMAIC) ===\n")
  cat(sprintf("  Outcome type      : %s\n", x$outcome_type))
  cat(sprintf("  Effect measure    : %s\n", x$effect_measure))
  cat(sprintf("  ESS               : %.1f / %d\n", x$ess, x$n))
  cat("\n  Estimates in target (B) population:\n")
  cat(sprintf("    MAIC (IPW)      : %.4f\n", x$theta_maic))
  cat(sprintf("    STC (g-comp)    : %.4f\n", x$theta_stc))
  cat(sprintf("    DR-MAIC         : %.4f\n", x$theta_dr))
  cat(sprintf("    DR correction   : %.4f\n", x$dr_correction))
  cat(sprintf("    Comparator (B)  : %.4f\n", x$theta_comparator))
  cat("\n  Indirect Treatment Comparison (A vs B):\n")
  lbl <- x$effect_measure
  cat(sprintf("    MAIC ITC (%s)    : %.4f\n", lbl, x$itc_maic))
  cat(sprintf("    STC  ITC (%s)    : %.4f\n", lbl, x$itc_stc))
  cat(sprintf("    DR   ITC (%s)    : %.4f  [SE=%.4f]\n",
              lbl, x$itc_dr, x$se_itc_dr))
  if (!is.na(x$ci_lower)) {
    ci_pct <- round(100 * (1 - x$alpha))
    if (x$effect_measure %in% c("OR", "RR", "HR")) {
      cat(sprintf("    %d%% CI (exp scale): [%.4f, %.4f]\n",
                  ci_pct, exp(x$ci_lower), exp(x$ci_upper)))
    } else {
      cat(sprintf("    %d%% CI            : [%.4f, %.4f]\n",
                  ci_pct, x$ci_lower, x$ci_upper))
    }
  }
  cat("\n")
  invisible(x)
}


#' @export
summary.dr_maic <- function(object, ...) {
  cat("\n=== DR-MAIC Model Summary ===\n")
  print(object)
  cat("--- Outcome model (STC component) ---\n")
  if (inherits(object$outcome_model, "glm")) {
    print(summary(object$outcome_model)$coefficients)
  } else if (inherits(object$outcome_model, "coxph")) {
    print(summary(object$outcome_model)$coef)
  }
  cat("\n--- DR augmentation diagnostics ---\n")
  cat(sprintf("  DR correction term         : %.6f\n", object$dr_correction))
  cat(sprintf("  |DR - MAIC| / MAIC         : %.2f%%\n",
              100 * abs(object$theta_dr - object$theta_maic) / abs(object$theta_maic)))
  cat(sprintf("  |DR - STC|  / STC          : %.2f%%\n",
              100 * abs(object$theta_dr - object$theta_stc) / abs(object$theta_stc)))
  cat("  (Large discordance suggests model misspecification in at least one component)\n")
  invisible(object)
}


## ---------------------------------------------------------------------------
## Internal helpers
## ---------------------------------------------------------------------------

# Compute ITC on specified effect scale
.compute_itc <- function(theta_A, theta_B, measure) {
  switch(measure,
    RD  = theta_A - theta_B,
    MD  = theta_A - theta_B,
    RR  = log(theta_A) - log(theta_B),
    OR  = log(theta_A / (1 - theta_A)) - log(theta_B / (1 - theta_B)),
    HR  = theta_A - theta_B,   # both on log scale
    stop("Unknown effect_measure: ", measure)
  )
}

# Sandwich variance for DR estimator
.dr_variance <- function(Y, m_hat, w_norm, theta_dr, outcome_type) {
  # Influence function: psi_i = w_i * (Y_i - theta_DR)
  # Sandwich: V = (1/n^2) * sum(w_i^2 * (Y_i - theta_DR)^2)
  n      <- length(Y)
  psi    <- w_norm * (Y - theta_dr)
  v_hat  <- sum(psi^2)    # sum of squared influence functions
  v_hat / n               # variance of mean
}

# Weighted median survival (for TTE MAIC summary)
.weighted_median_survival <- function(time, event, w_norm) {
  ord       <- order(time)
  t_sorted  <- time[ord]
  e_sorted  <- event[ord]
  w_sorted  <- w_norm[ord]
  cum_haz   <- cumsum(w_sorted * e_sorted)
  surv      <- exp(-cum_haz / sum(w_sorted))
  # Weighted median survival time
  idx       <- which(surv <= 0.5)[1]
  if (!is.na(idx)) t_sorted[idx] else max(t_sorted)
}
