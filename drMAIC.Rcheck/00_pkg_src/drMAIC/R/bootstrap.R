#' Bootstrap Confidence Intervals for DR-MAIC
#'
#' Computes non-parametric bootstrap confidence intervals for the DR-MAIC
#' indirect treatment comparison estimate. Three interval types are available:
#' percentile, basic (Hall), and bias-corrected and accelerated (BCa).
#'
#' @details
#' **Bootstrap procedure:**
#' The IPD are resampled with replacement B times. For each bootstrap replicate:
#' 1. MAIC weights are recomputed on the resampled IPD.
#' 2. The DR-MAIC estimator is evaluated.
#' 3. The ITC is computed.
#'
#' Bootstrap resampling captures variance from both the weight estimation and
#' outcome regression steps, providing honest uncertainty quantification for
#' the doubly robust estimator.
#'
#' **Bootstrap CI methods (per Efron and Tibshirani, 1993):**
#' - **Percentile**: uses the 2.5th and 97.5th percentiles of the bootstrap distribution.
#' - **BCa** (Bias-Corrected and Accelerated): adjusts for bias and skewness.
#'   Recommended method per ISPOR guidance.
#' - **Normal**: uses bootstrap standard error with normal quantiles.
#'
#' **NICE guidance alignment:** NICE DSU TSD 18 recommends bootstrap CIs for
#' MAIC to capture parameter uncertainty from the weight estimation step.
#'
#' @param dr_maic_result An object of class `"dr_maic"` from [dr_maic()].
#' @param R Integer; number of bootstrap replicates. Default 1000.
#'   Use R >= 2000 for stable BCa intervals.
#' @param ci_type Character; bootstrap CI type: `"bca"` (default), `"perc"`,
#'   or `"norm"`.
#' @param alpha Numeric; significance level. Default 0.05.
#' @param seed Integer; random seed for reproducibility.
#' @param parallel Logical; use parallel computation if `parallel` package
#'   is available. Default `FALSE`.
#' @param verbose Logical; show progress. Default `TRUE`.
#'
#' @return A list of class `"maic_bootstrap"` containing:
#' \describe{
#'   \item{`ci_maic`}{Bootstrap CI for standard MAIC ITC.}
#'   \item{`ci_stc`}{Bootstrap CI for STC ITC.}
#'   \item{`ci_dr`}{Bootstrap CI for DR-MAIC ITC.}
#'   \item{`se_boot_dr`}{Bootstrap SE for DR-MAIC.}
#'   \item{`boot_distribution`}{Data frame of bootstrap replicate estimates.}
#'   \item{`boot_plot`}{ggplot2 bootstrap distribution plot.}
#'   \item{`ci_type`}{CI type used.}
#'   \item{`R`}{Number of bootstrap replicates.}
#' }
#'
#' @references
#' Efron B, Tibshirani RJ. (1993). *An Introduction to the Bootstrap.*
#' Chapman and Hall/CRC.
#'
#' Phillippo DM, et al. (2016). *NICE DSU TSD 18*.
#'
#' @examples
#' \donttest{
#' data(nsclc_ipd); data(nsclc_agd)
#' w   <- compute_weights(nsclc_ipd,
#'          c(age = nsclc_agd$mean_age, ecog = nsclc_agd$prop_ecog1,
#'            smoker = nsclc_agd$prop_smoker), c("age","ecog","smoker"))
#' res <- dr_maic(w, "response", "binary",
#'                comparator_estimate = nsclc_agd$response_rate,
#'                comparator_se       = nsclc_agd$response_se)
#' boot_res <- bootstrap_ci(res, R = 500, seed = 42)
#' print(boot_res)
#' boot_res$boot_plot
#' }
#'
#' @export
bootstrap_ci <- function(dr_maic_result,
                          R        = 1000L,
                          ci_type  = c("bca", "perc", "norm"),
                          alpha    = 0.05,
                          seed     = NULL,
                          parallel = FALSE,
                          verbose  = TRUE) {

  ci_type <- match.arg(ci_type)

  if (!inherits(dr_maic_result, "dr_maic"))
    stop("`dr_maic_result` must be a `dr_maic` object.")

  if (!is.null(seed)) set.seed(seed)

  mw         <- dr_maic_result$maic_weights
  ipd        <- mw$ipd
  n          <- nrow(ipd)
  match_vars <- mw$match_vars
  tgt        <- mw$target_moments
  outcome_v  <- all.vars(formula(dr_maic_result$outcome_model))[1]
  outcome_t  <- dr_maic_result$outcome_type
  comp_est   <- dr_maic_result$theta_comparator
  eff_m      <- dr_maic_result$effect_measure

  if (verbose)
    cat(sprintf("\n[drMAIC] Running %d bootstrap replicates (%s CIs)...\n",
                R, ci_type))

  ## ---- Bootstrap statistic function (for boot::boot) ----------------------
  boot_stat <- function(data, idx) {
    ipd_b <- data[idx, , drop = FALSE]
    mw_b  <- tryCatch(
      compute_weights(ipd_b, tgt, match_vars, verbose = FALSE),
      error = function(e) return(rep(NA_real_, 3))
    )
    if (is.null(mw_b) || any(is.na(mw_b$weights)))
      return(rep(NA_real_, 3))

    res_b <- tryCatch(
      dr_maic(mw_b, outcome_v, outcome_t,
               comparator_estimate = comp_est,
               effect_measure = eff_m),
      error = function(e) return(rep(NA_real_, 3))
    )
    if (is.null(res_b)) return(rep(NA_real_, 3))

    c(res_b$itc_maic, res_b$itc_stc, res_b$itc_dr)
  }

  ## ---- Run bootstrap -------------------------------------------------------
  boot_obj <- boot::boot(data      = ipd,
                         statistic = boot_stat,
                         R         = R)

  # Remove failed replicates
  valid      <- complete.cases(boot_obj$t)
  n_valid    <- sum(valid)
  n_failed   <- R - n_valid

  if (n_failed > 0 && verbose)
    cat(sprintf("  [WARNING] %d / %d bootstrap replicates failed (discarded).\n",
                n_failed, R))

  if (n_valid < 100)
    stop("Too few valid bootstrap replicates (", n_valid, "). ",
         "Check weight convergence and data quality.")

  ## ---- Extract CIs ---------------------------------------------------------
  .get_ci <- function(index) {
    tryCatch({
      bc <- boot::boot.ci(boot_obj, conf = 1 - alpha,
                          type = switch(ci_type,
                                        bca  = "bca",
                                        perc = "perc",
                                        norm = "norm"),
                          index = index)
      switch(ci_type,
             bca  = bc$bca[4:5],
             perc = bc$percent[4:5],
             norm = bc$normal[2:3])
    }, error = function(e) c(NA_real_, NA_real_))
  }

  ci_maic  <- .get_ci(1)
  ci_stc   <- .get_ci(2)
  ci_dr    <- .get_ci(3)
  se_boot  <- sd(boot_obj$t[valid, 3], na.rm = TRUE)

  ## ---- Bootstrap distribution data frame -----------------------------------
  boot_df <- data.frame(
    itc_maic = boot_obj$t[valid, 1],
    itc_stc  = boot_obj$t[valid, 2],
    itc_dr   = boot_obj$t[valid, 3]
  )

  ## ---- Plot ----------------------------------------------------------------
  boot_plot <- .make_boot_plot(boot_df, dr_maic_result$itc_dr, ci_dr, eff_m, ci_type)

  ## ---- Summary output -------------------------------------------------------
  if (verbose) {
    cat(sprintf("  Completed: %d valid / %d replicates\n", n_valid, R))
    ci_pct <- round(100 * (1 - alpha))
    cat(sprintf("\n  %d%% Bootstrap CIs (%s method):\n", ci_pct, ci_type))
    cat(sprintf("    MAIC ITC: %.4f  [%.4f, %.4f]\n",
                dr_maic_result$itc_maic, ci_maic[1], ci_maic[2]))
    cat(sprintf("    STC  ITC: %.4f  [%.4f, %.4f]\n",
                dr_maic_result$itc_stc,  ci_stc[1],  ci_stc[2]))
    cat(sprintf("    DR   ITC: %.4f  [%.4f, %.4f]  SE=%.4f\n",
                dr_maic_result$itc_dr, ci_dr[1], ci_dr[2], se_boot))
    if (eff_m %in% c("OR","RR","HR")) {
      cat(sprintf("    DR   ITC (exp): %.4f  [%.4f, %.4f]\n",
                  exp(dr_maic_result$itc_dr), exp(ci_dr[1]), exp(ci_dr[2])))
    }
  }

  out <- structure(
    list(
      ci_maic          = ci_maic,
      ci_stc           = ci_stc,
      ci_dr            = ci_dr,
      se_boot_dr       = se_boot,
      boot_distribution = boot_df,
      boot_plot        = boot_plot,
      ci_type          = ci_type,
      R                = R,
      n_valid          = n_valid,
      alpha            = alpha,
      effect_measure   = eff_m
    ),
    class = "maic_bootstrap"
  )
  invisible(out)
}

#' @export
print.maic_bootstrap <- function(x, ...) {
  ci_pct <- round(100 * (1 - x$alpha))
  cat(sprintf("\n=== Bootstrap CIs (%s, %d%%, R=%d) ===\n",
              x$ci_type, ci_pct, x$R))
  em <- x$effect_measure
  cat(sprintf("  MAIC ITC (%s): [%.4f, %.4f]\n", em, x$ci_maic[1], x$ci_maic[2]))
  cat(sprintf("  STC  ITC (%s): [%.4f, %.4f]\n", em, x$ci_stc[1],  x$ci_stc[2]))
  cat(sprintf("  DR   ITC (%s): [%.4f, %.4f]  (SE=%.4f)\n",
              em, x$ci_dr[1], x$ci_dr[2], x$se_boot_dr))
  if (em %in% c("OR","RR","HR")) {
    cat(sprintf("  DR ITC (exp scale): [%.4f, %.4f]\n",
                exp(x$ci_dr[1]), exp(x$ci_dr[2])))
  }
  invisible(x)
}

## ---------------------------------------------------------------------------
## Internal: bootstrap distribution plot
## ---------------------------------------------------------------------------
.make_boot_plot <- function(boot_df, point_est, ci, eff_m, ci_type) {
  ggplot2::ggplot(boot_df, ggplot2::aes(x = itc_dr)) +
    ggplot2::geom_histogram(fill = "#8E44AD", colour = "white",
                            bins = 50, alpha = 0.8) +
    ggplot2::geom_vline(xintercept = point_est,
                        colour = "firebrick", linewidth = 1.2) +
    ggplot2::geom_vline(xintercept = ci,
                        colour = "firebrick", linetype = "dashed", linewidth = 0.8) +
    ggplot2::annotate("text", x = point_est, y = Inf,
                      label = sprintf(" Point est = %.3f", point_est),
                      hjust = 0, vjust = 2, colour = "firebrick", size = 3.2) +
    ggplot2::labs(
      title    = "Bootstrap Distribution: DR-MAIC ITC",
      subtitle = sprintf("R = %d replicates | %s CIs shown as dashed lines",
                         nrow(boot_df), toupper(ci_type)),
      x        = sprintf("ITC (%s) - Bootstrap Distribution", eff_m),
      y        = "Count",
      caption  = "Reference: NICE DSU TSD 18 | Bootstrap CI per Efron & Tibshirani (1993)"
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      plot.title       = ggplot2::element_text(face = "bold")
    )
}
