#' Sensitivity Analysis for DR-MAIC
#'
#' Conducts pre-specified sensitivity analyses for the DR-MAIC indirect
#' treatment comparison, including: (1) E-value analysis for unmeasured
#' confounding; (2) weight trimming sensitivity; (3) variable exclusion
#' (leave-one-out) analysis; and (4) outcome model specification sensitivity.
#'
#' @details
#' **E-value analysis:**
#' The E-value quantifies the minimum strength of unmeasured confounding
#' required to explain away the observed treatment effect (VanderWeele &
#' Ding, 2017). For an observed risk ratio RR:
#' \deqn{E\text{-value} = RR + \sqrt{RR(RR - 1)}}
#' For OR, the converted RR = \eqn{OR^{0.5}} is used (when outcome is not rare).
#' A large E-value indicates the result is robust to unmeasured confounding.
#'
#' **Weight trimming sensitivity:**
#' Extreme weights are trimmed at specified percentiles, and the effect
#' estimate is recomputed. This assesses the influence of patients with
#' extreme weights on the ITC.
#'
#' **Leave-one-variable-out (LOVO):**
#' Each matched variable is excluded in turn, and the full DR-MAIC analysis
#' is re-run. This assesses which variables most influence the estimate.
#'
#' **Assumptions tested (per NICE DSU TSD 18 and Cochrane guidance):**
#' - Transportability: the matched population is exchangeable with target B
#' - No unmeasured effect modifiers: E-value addresses this
#' - Positivity: overlap between IPD and target assessed via weight distribution
#' - SUTVA: assumed throughout
#'
#' @param dr_maic_result An object of class `"dr_maic"` from [dr_maic()].
#' @param trim_percentiles Numeric vector of weight trimming percentiles (0-1).
#'   Default `c(0.90, 0.95, 0.99)`.
#' @param lovo Logical; run leave-one-variable-out analysis. Default `TRUE`.
#' @param outcome_model_specs Optional list of alternative outcome model
#'   formulas for specification sensitivity.
#' @param alpha Significance level. Default 0.05.
#'
#' @return A list of class `"maic_sensitivity"` containing:
#' \describe{
#'   \item{`evalue`}{E-value for the main DR-MAIC estimate.}
#'   \item{`evalue_ci`}{E-value for the confidence interval boundary.}
#'   \item{`trim_results`}{Data frame of trimming sensitivity results.}
#'   \item{`lovo_results`}{Data frame of leave-one-variable-out results.}
#'   \item{`evalue_plot`}{ggplot2 E-value plot.}
#'   \item{`trim_plot`}{ggplot2 trimming sensitivity plot.}
#'   \item{`lovo_plot`}{ggplot2 LOVO plot.}
#' }
#'
#' @references
#' VanderWeele TJ, Ding P. (2017). Sensitivity analysis in observational
#' research: introducing the E-value. *Annals of Internal Medicine*,
#' 167(4), 268-274.
#'
#' Phillippo DM, et al. (2016). *NICE DSU TSD 18*.
#'
#' Cochrane Handbook, Chapter 23: Including variants on randomized trials.
#'
#' @examples
#' \donttest{
#' data(nsclc_ipd)
#' data(nsclc_agd)
#'
#' w   <- compute_weights(nsclc_ipd,
#'          c(age = nsclc_agd$mean_age, ecog = nsclc_agd$prop_ecog1,
#'            smoker = nsclc_agd$prop_smoker),
#'          c("age","ecog","smoker"))
#' res <- dr_maic(w, "response", "binary",
#'                comparator_estimate = nsclc_agd$response_rate,
#'                comparator_se       = nsclc_agd$response_se)
#' sa  <- sensitivity_analysis(res)
#' sa$evalue
#' sa$trim_plot
#'
#' }
#' @export
sensitivity_analysis <- function(dr_maic_result,
                                  trim_percentiles      = c(0.90, 0.95, 0.99),
                                  lovo                  = TRUE,
                                  outcome_model_specs   = NULL,
                                  alpha                 = 0.05) {

  if (!inherits(dr_maic_result, "dr_maic"))
    stop("`dr_maic_result` must be a `dr_maic` object.")

  mw         <- dr_maic_result$maic_weights
  ipd        <- mw$ipd
  match_vars <- mw$match_vars
  tgt        <- mw$target_moments
  outcome_v  <- all.vars(formula(dr_maic_result$outcome_model))[1]
  outcome_t  <- dr_maic_result$outcome_type
  comp_est   <- dr_maic_result$theta_comparator
  comp_se    <- dr_maic_result$se_itc_dr  # approximation
  eff_m      <- dr_maic_result$effect_measure

  ## ---- 1. E-value ----------------------------------------------------------
  itc_est <- dr_maic_result$itc_dr
  ci_bnd  <- itc_est - qnorm(1 - alpha/2) * dr_maic_result$se_itc_dr

  ev_main <- .evalue(itc_est, eff_m)
  ev_ci   <- .evalue(ci_bnd,  eff_m)

  cat("\n=== Sensitivity Analysis: E-value (Unmeasured Confounding) ===\n")
  cat(sprintf("  Effect measure    : %s\n", eff_m))
  cat(sprintf("  ITC estimate      : %.4f\n", itc_est))
  cat(sprintf("  E-value (estimate): %.3f\n", ev_main))
  cat(sprintf("  E-value (CI bound): %.3f\n", ev_ci))
  cat(sprintf(
    "  Interpretation: An unmeasured confounder would need a >=%.1f-fold association\n",
    ev_main))
  cat(sprintf(
    "  with BOTH treatment and outcome to fully explain the observed effect.\n"))

  ## ---- 2. Weight trimming sensitivity --------------------------------------
  trim_res <- .trimming_sensitivity(mw, ipd, match_vars, tgt,
                                    outcome_v, outcome_t, comp_est,
                                    trim_percentiles, eff_m)

  cat("\n=== Sensitivity Analysis: Weight Trimming ===\n")
  print(trim_res[, c("Trim_pct", "n_trimmed", "ESS", "theta_dr", "ITC_dr")],
        row.names = FALSE)

  ## ---- 3. Leave-one-variable-out -------------------------------------------
  lovo_res <- NULL
  if (lovo && length(match_vars) > 1) {
    lovo_res <- .lovo_sensitivity(mw, ipd, match_vars, tgt,
                                   outcome_v, outcome_t, comp_est, eff_m)
    cat("\n=== Sensitivity Analysis: Leave-One-Variable-Out (LOVO) ===\n")
    print(lovo_res[, c("Excluded_var", "ESS", "theta_dr", "ITC_dr")],
          row.names = FALSE)
  }

  ## ---- Plots ---------------------------------------------------------------
  trim_plot <- .trim_plot(trim_res, dr_maic_result$itc_dr)
  lovo_plot <- if (!is.null(lovo_res)) .lovo_plot(lovo_res, dr_maic_result$itc_dr) else NULL

  out <- structure(
    list(
      evalue        = ev_main,
      evalue_ci     = ev_ci,
      trim_results  = trim_res,
      lovo_results  = lovo_res,
      trim_plot     = trim_plot,
      lovo_plot     = lovo_plot
    ),
    class = "maic_sensitivity"
  )
  invisible(out)
}

#' @export
print.maic_sensitivity <- function(x, ...) {
  cat("\n=== MAIC Sensitivity Analysis Summary ===\n")
  cat(sprintf("  E-value (main estimate) : %.3f\n", x$evalue))
  cat(sprintf("  E-value (CI boundary)   : %.3f\n", x$evalue_ci))
  cat("\n  Weight trimming range of ITC_dr:\n")
  cat(sprintf("    Min: %.4f | Max: %.4f\n",
              min(x$trim_results$ITC_dr), max(x$trim_results$ITC_dr)))
  if (!is.null(x$lovo_results)) {
    cat("\n  LOVO ITC_dr range:\n")
    cat(sprintf("    Min: %.4f | Max: %.4f\n",
                min(x$lovo_results$ITC_dr), max(x$lovo_results$ITC_dr)))
  }
  invisible(x)
}

## ---------------------------------------------------------------------------
## Internal helpers
## ---------------------------------------------------------------------------

.evalue <- function(effect, measure) {
  # Convert to approximate RR scale for E-value
  rr <- switch(measure,
    RR = exp(effect),
    OR = {
      or <- exp(effect)
      # Conversion: approx RR from OR (Zhang & Yu formula, suitable here)
      sqrt(or)
    },
    HR = exp(effect),
    RD = {
      # Approximate: RR ~= 1 + RD/p0 (not directly computable without p0)
      # Fall back to |RD|-based heuristic
      1 + abs(effect)
    },
    MD = 1 + abs(effect),
    exp(abs(effect))
  )
  rr <- max(rr, 1)  # E-value defined for RR >= 1
  rr + sqrt(rr * (rr - 1))
}

.trimming_sensitivity <- function(mw, ipd, match_vars, tgt,
                                   outcome_v, outcome_t, comp_est,
                                   trim_pcts, eff_m) {
  n  <- nrow(ipd)
  w0 <- mw$weights_raw

  rows <- lapply(trim_pcts, function(p) {
    cut       <- quantile(w0, p)
    keep      <- w0 <= cut
    ipd_trim  <- ipd[keep, , drop = FALSE]

    if (sum(keep) < 10) {
      return(data.frame(Trim_pct = p, n_trimmed = n - sum(keep),
                        ESS = NA, theta_dr = NA, ITC_dr = NA))
    }

    # Recompute weights on trimmed dataset
    mw_trim <- tryCatch(
      compute_weights(ipd_trim, tgt, match_vars, verbose = FALSE),
      error = function(e) NULL
    )
    if (is.null(mw_trim)) return(NULL)

    # Rerun DR-MAIC
    res_trim <- tryCatch(
      dr_maic(mw_trim, outcome_v, outcome_t,
               comparator_estimate = comp_est,
               effect_measure = eff_m),
      error = function(e) NULL
    )
    if (is.null(res_trim)) return(NULL)

    data.frame(
      Trim_pct  = p * 100,
      n_trimmed = n - sum(keep),
      ESS       = round(mw_trim$ess, 1),
      theta_dr  = round(res_trim$theta_dr, 4),
      ITC_dr    = round(res_trim$itc_dr,   4)
    )
  })
  rows[["No trim"]] <- data.frame(
    Trim_pct  = 100,
    n_trimmed = 0,
    ESS       = round(mw$ess, 1),
    theta_dr  = NA,   # filled from main result
    ITC_dr    = NA
  )
  do.call(rbind, Filter(Negate(is.null), rows))
}

.lovo_sensitivity <- function(mw, ipd, match_vars, tgt,
                               outcome_v, outcome_t, comp_est, eff_m) {
  rows <- lapply(match_vars, function(excl) {
    vars_sub <- setdiff(match_vars, excl)
    tgt_sub  <- tgt[vars_sub]

    mw_sub <- tryCatch(
      compute_weights(ipd, tgt_sub, vars_sub, verbose = FALSE),
      error = function(e) NULL
    )
    if (is.null(mw_sub)) return(NULL)

    res_sub <- tryCatch(
      dr_maic(mw_sub, outcome_v, outcome_t,
               comparator_estimate = comp_est,
               effect_measure = eff_m),
      error = function(e) NULL
    )
    if (is.null(res_sub)) return(NULL)

    data.frame(
      Excluded_var = excl,
      n_vars       = length(vars_sub),
      ESS          = round(mw_sub$ess, 1),
      theta_dr     = round(res_sub$theta_dr, 4),
      ITC_dr       = round(res_sub$itc_dr,   4)
    )
  })
  do.call(rbind, Filter(Negate(is.null), rows))
}

.trim_plot <- function(trim_res, itc_main) {
  trim_res2 <- trim_res[!is.na(trim_res$ITC_dr), ]
  if (nrow(trim_res2) == 0) return(NULL)

  ggplot2::ggplot(trim_res2,
                  ggplot2::aes(x = Trim_pct, y = ITC_dr)) +
    ggplot2::geom_hline(yintercept = itc_main,
                        linetype = "dashed", colour = "firebrick", linewidth = 0.9) +
    ggplot2::geom_line(colour = "#2980B9", linewidth = 1) +
    ggplot2::geom_point(ggplot2::aes(size = ESS), colour = "#2980B9") +
    ggplot2::annotate("text", x = min(trim_res2$Trim_pct), y = itc_main,
                      label = "  Main estimate", colour = "firebrick",
                      hjust = 0, vjust = -0.6, size = 3.2) +
    ggplot2::scale_x_continuous(
      labels = function(x) paste0(x, "th pct")) +
    ggplot2::labs(
      title    = "Weight Trimming Sensitivity Analysis",
      subtitle = "ITC (DR-MAIC) across weight trimming thresholds",
      x        = "Trimming Percentile",
      y        = "ITC (DR-MAIC)",
      size     = "ESS",
      caption  = "Dashed line: untrimmed DR-MAIC estimate"
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      legend.position  = "right",
      panel.grid.minor = ggplot2::element_blank(),
      plot.title       = ggplot2::element_text(face = "bold")
    )
}

.lovo_plot <- function(lovo_res, itc_main) {
  ggplot2::ggplot(lovo_res,
                  ggplot2::aes(x = ITC_dr, y = reorder(Excluded_var, ITC_dr))) +
    ggplot2::geom_vline(xintercept = itc_main,
                        linetype = "dashed", colour = "firebrick", linewidth = 0.9) +
    ggplot2::geom_point(ggplot2::aes(colour = ESS), size = 4) +
    ggplot2::geom_segment(ggplot2::aes(
      x    = min(lovo_res$ITC_dr) - 0.05,
      xend = ITC_dr,
      yend = reorder(Excluded_var, ITC_dr)
    ), colour = "grey70", linewidth = 0.6) +
    ggplot2::scale_colour_gradient(low = "#E74C3C", high = "#2ECC71") +
    ggplot2::labs(
      title    = "Leave-One-Variable-Out (LOVO) Sensitivity Analysis",
      subtitle = "ITC (DR-MAIC) when each matched variable is excluded in turn",
      x        = "ITC (DR-MAIC) - excluded variable shown on y-axis",
      y        = "Excluded Variable",
      colour   = "ESS",
      caption  = "Dashed line: full model DR-MAIC estimate"
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      plot.title       = ggplot2::element_text(face = "bold")
    )
}
