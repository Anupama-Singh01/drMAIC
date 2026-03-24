#' drMAIC: Doubly Robust Matching-Adjusted Indirect Comparison
#'
#' @description
#' The `drMAIC` package implements doubly robust (DR) and standard MAIC
#' methods for population-adjusted indirect treatment comparisons (ITC) in
#' health technology appraisal (HTA). It is designed for settings where:
#' - One trial provides individual patient data (IPD)
#' - One or more comparators provide only aggregate data (AgD)
#' - A population-adjusted ITC is required for payer/HTA submissions
#'
#' @section Core workflow:
#' 1. **[compute_weights()]**: Estimate MAIC weights via entropy balancing
#' 2. **[dr_maic()]**: Compute standard MAIC, STC, and DR-MAIC estimates
#' 3. **[maic_diagnostics()]**: Assess covariate balance and weight quality
#' 4. **[bootstrap_ci()]**: Non-parametric bootstrap confidence intervals
#' 5. **[sensitivity_analysis()]**: E-values, trimming, LOVO analyses
#' 6. **[nice_report()]**: NICE/HTA submission-ready formatted output
#'
#' @section Statistical methods:
#' The doubly robust estimator combines inverse probability weighting (MAIC)
#' with outcome regression (STC/g-computation):
#' \deqn{\hat\theta_{DR} = \hat\theta_{STC} + \sum_i \omega_i(Y_i - \hat m(X_i))}
#' This estimator is consistent if either the weight model or the outcome
#' regression model is correctly specified.
#'
#' @section Guideline alignment:
#' - **NICE DSU TSD 18**: Weight estimation, ESS, balance assessment
#' - **Cochrane Handbook Chapter 23**: Transitivity, consistency assumptions
#' - **ISPOR Task Force**: Sensitivity analysis, uncertainty reporting
#' - **Remiro-Azocar et al. (2022)**: DR estimation framework
#'
#' @references
#' Phillippo DM, Ades AE, Dias S, et al. (2016).
#' *NICE DSU Technical Support Document 18*.
#'
#' Remiro-Azocar A, Heath A, Baio G. (2022).
#' Methods for population-adjusted indirect comparisons in HTA.
#' *Statistics in Medicine*, 41(28), 5558-5569.
#'
#' Signorovitch JE, Wu EQ, Yu AP, et al. (2010).
#' Comparative effectiveness without head-to-head trials.
#' *PharmacoEconomics*, 28(10), 935-945.
#'
#' @keywords internal
#' @importFrom stats as.formula binomial coef complete.cases formula
#'   gaussian glm median optim predict qnorm quantile reorder sd
#' @importFrom boot boot boot.ci
#' @importFrom ggplot2 aes annotate element_blank element_text
#'   geom_histogram geom_hline geom_line geom_point geom_segment
#'   geom_vline ggplot labs scale_colour_gradient scale_colour_manual
#'   scale_shape_manual scale_x_continuous theme theme_bw
#' @importFrom survival coxph Surv
"_PACKAGE"

#' Check Assumptions for DR-MAIC
#'
#' Runs a structured check of the key assumptions required for valid DR-MAIC
#' inference, aligned with NICE DSU TSD 18 and Cochrane guidance.
#'
#' @param maic_weights A `maic_weights` object from [compute_weights()].
#' @param dr_maic_result Optional `dr_maic` object for outcome model checks.
#' @param ess_threshold Minimum acceptable ESS% threshold. Default 30.
#' @param smd_threshold Maximum acceptable |SMD| after weighting. Default 0.1.
#'
#' @return A data frame summarising assumption check results (invisibly).
#'   Prints a structured checklist to the console.
#'
#' @export
check_assumptions <- function(maic_weights,
                               dr_maic_result  = NULL,
                               ess_threshold   = 30,
                               smd_threshold   = 0.1) {

  cat("\n=== DR-MAIC Assumption Checklist ===\n")
  cat("(NICE DSU TSD 18 | Cochrane Handbook Ch.23 | ISPOR)\n\n")

  checks <- list()

  ## A1: ESS adequacy
  ess_ok  <- maic_weights$ess_pct >= ess_threshold
  checks[["ESS"]] <- list(
    assumption = "A1. Adequate ESS (positivity / overlap)",
    status     = ifelse(ess_ok, "PASS", "FAIL"),
    detail     = sprintf("ESS = %.1f (%.1f%%), threshold = %.0f%%",
                         maic_weights$ess, maic_weights$ess_pct, ess_threshold),
    guidance   = "NICE TSD 18 Section 3.2"
  )

  ## A2: Covariate balance
  smd_ok  <- all(abs(maic_weights$balance_after) < smd_threshold)
  worst   <- names(which.max(abs(maic_weights$balance_after)))
  checks[["Balance"]] <- list(
    assumption = "A2. Covariate balance achieved",
    status     = ifelse(smd_ok, "PASS", "FAIL"),
    detail     = sprintf("Worst |SMD| = %.4f for '%s', threshold = %.2f",
                         max(abs(maic_weights$balance_after)), worst, smd_threshold),
    guidance   = "NICE TSD 18 Section 3.4 | Austin and Stuart (2015)"
  )

  ## A3: Weight convergence
  conv_ok <- maic_weights$convergence == 0
  checks[["Convergence"]] <- list(
    assumption = "A3. Weight optimisation converged",
    status     = ifelse(conv_ok, "PASS", "WARN"),
    detail     = sprintf("Convergence code: %d", maic_weights$convergence),
    guidance   = "NICE TSD 18 Section 3.1"
  )

  ## A4: Outcome model (if dr_maic provided)
  if (!is.null(dr_maic_result)) {
    corr    <- abs(dr_maic_result$dr_correction)
    corr_p  <- corr / max(abs(dr_maic_result$theta_dr), 0.001)
    mod_ok  <- corr_p < 0.1
    checks[["OutcomeModel"]] <- list(
      assumption = "A4. Outcome model / DR augmentation term",
      status     = ifelse(mod_ok, "PASS", "WARN"),
      detail     = sprintf("DR correction = %.5f (%.1f%% of estimate)",
                           corr, 100 * corr_p),
      guidance   = "Remiro-Azocar et al. (2022)"
    )
  }

  ## Print checklist
  for (nm in names(checks)) {
    ck  <- checks[[nm]]
    sym <- switch(ck$status, PASS = "[PASS]", FAIL = "[FAIL]", WARN = "[WARN]")
    cat(sprintf("  %s  %s\n", sym, ck$assumption))
    cat(sprintf("         Detail   : %s\n", ck$detail))
    cat(sprintf("         Reference: %s\n\n", ck$guidance))
  }

  n_fail <- sum(sapply(checks, function(x) x$status == "FAIL"))
  n_warn <- sum(sapply(checks, function(x) x$status == "WARN"))
  cat(sprintf("  Summary: %d PASS | %d WARN | %d FAIL\n",
              length(checks) - n_fail - n_warn, n_warn, n_fail))
  if (n_fail > 0)
    cat("  ACTION REQUIRED: Failed assumptions may invalidate the ITC.\n")
  if (n_warn > 0)
    cat("  REVIEW REQUIRED: Warnings should be discussed in limitations.\n")

  result_df <- do.call(rbind, lapply(checks, function(x)
    data.frame(Assumption = x$assumption, Status = x$status,
               Detail = x$detail, Reference = x$guidance,
               stringsAsFactors = FALSE)))
  invisible(result_df)
}
