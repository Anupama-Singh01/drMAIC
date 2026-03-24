#' Covariate Balance Diagnostics for MAIC
#'
#' Produces covariate balance diagnostics following NICE DSU TSD 18 and
#' Cochrane guidance. Includes: standardised mean differences (SMD) before
#' and after weighting, Love plot, weight distribution visualisations,
#' and effective sample size reporting.
#'
#' @details
#' **Standardised Mean Difference (SMD):**
#' \deqn{SMD_j = \frac{\bar{X}_{j,weighted} - \mu_{j,target}}{s_j}}
#' where \eqn{s_j} is the unweighted standard deviation of covariate j in the
#' IPD (per NICE DSU TSD 18 recommendation). |SMD| < 0.1 indicates good balance.
#'
#' **Effective Sample Size (ESS):**
#' \deqn{ESS = \frac{(\sum_i w_i)^2}{\sum_i w_i^2}}
#' ESS should be interpreted relative to the original n. ESS < 30% of n
#' is a warning threshold per NICE guidance.
#'
#' @param maic_weights An object of class `"maic_weights"` from [compute_weights()].
#' @param plot_type Character vector specifying which plots to produce:
#'   `"love"` (Love plot of SMDs), `"weights"` (weight distribution),
#'   `"balance"` (balance table), `"all"` (default — produces all).
#' @param threshold Numeric; SMD threshold line on Love plot. Default 0.1
#'   (standard threshold used by NICE and Austin and Stuart, 2015).
#' @param title_suffix Optional character string appended to plot titles.
#'
#' @return A list of class `"maic_diagnostics"` containing:
#' \describe{
#'   \item{`balance_table`}{Data frame with SMD before/after weighting.}
#'   \item{`ess`}{Effective sample size.}
#'   \item{`ess_pct`}{ESS as % of original n.}
#'   \item{`n_balanced`}{Number of variables with |SMD| < threshold after weighting.}
#'   \item{`love_plot`}{ggplot2 Love plot object.}
#'   \item{`weight_plot`}{ggplot2 weight distribution plot.}
#'   \item{`all_balanced`}{Logical; TRUE if all |SMD| < threshold after weighting.}
#' }
#'
#' @references
#' Austin PC, Stuart EA. (2015). Moving towards best practice when using
#' inverse probability of treatment weighting (IPTW) using the propensity score
#' to estimate causal treatment effects in observational studies.
#' *Statistics in Medicine*, 34(28), 3661-3679.
#'
#' Phillippo DM, Ades AE, Dias S, et al. (2016). *NICE DSU TSD 18*.
#'
#' @examples
#' \donttest{
#' data(nsclc_ipd)
#' data(nsclc_agd)
#'
#' w <- compute_weights(
#'   ipd            = nsclc_ipd,
#'   target_moments = c(age = nsclc_agd$mean_age,
#'                      ecog = nsclc_agd$prop_ecog1,
#'                      smoker = nsclc_agd$prop_smoker),
#'   match_vars     = c("age", "ecog", "smoker")
#' )
#'
#' diag <- maic_diagnostics(w)
#' print(diag)
#' diag$love_plot
#' diag$weight_plot
#'
#' }
#' @export
maic_diagnostics <- function(maic_weights,
                              plot_type    = "all",
                              threshold    = 0.1,
                              title_suffix = NULL) {

  if (!inherits(maic_weights, "maic_weights"))
    stop("`maic_weights` must be a `maic_weights` object.")

  w_raw      <- maic_weights$weights_raw
  w_norm     <- maic_weights$weights
  n          <- maic_weights$n_original
  ess        <- maic_weights$ess
  ess_pct    <- maic_weights$ess_pct
  smd_before <- maic_weights$balance_before
  smd_after  <- maic_weights$balance_after
  match_vars <- maic_weights$match_vars

  ## ---- Balance table -------------------------------------------------------
  bal_df <- data.frame(
    Variable      = match_vars,
    SMD_before    = round(smd_before[match_vars], 4),
    SMD_after     = round(smd_after[match_vars],  4),
    Abs_SMD_before = round(abs(smd_before[match_vars]), 4),
    Abs_SMD_after  = round(abs(smd_after[match_vars]),  4),
    Balanced       = abs(smd_after[match_vars]) < threshold,
    stringsAsFactors = FALSE,
    row.names = NULL
  )

  n_balanced  <- sum(bal_df$Balanced)
  all_balanced <- all(bal_df$Balanced)

  ## ---- Love plot (requires ggplot2) ----------------------------------------
  love_plot <- NULL
  if ("love" %in% plot_type || "all" %in% plot_type) {
    love_plot <- .make_love_plot(bal_df, threshold, title_suffix)
  }

  ## ---- Weight distribution plot --------------------------------------------
  weight_plot <- NULL
  if ("weights" %in% plot_type || "all" %in% plot_type) {
    weight_plot <- .make_weight_plot(w_raw, ess, ess_pct, n, title_suffix)
  }

  ## ---- Console summary -----------------------------------------------------
  cat("\n=== Covariate Balance Diagnostics ===\n")
  cat(sprintf("  n_original     : %d\n", n))
  cat(sprintf("  ESS            : %.1f (%.1f%% of n)\n", ess, ess_pct))
  if (ess_pct < 30)
    cat("  *** WARNING: ESS < 30%. Estimates may be unreliable. ***\n")
  cat(sprintf("  SMD threshold  : %.2f\n", threshold))
  cat(sprintf("  Vars balanced  : %d / %d\n", n_balanced, length(match_vars)))
  if (!all_balanced) {
    unbal <- bal_df$Variable[!bal_df$Balanced]
    cat("  *** IMBALANCED  : ", paste(unbal, collapse = ", "), " ***\n")
  }
  cat("\n  Balance table (|SMD|):\n")
  print(bal_df[, c("Variable", "Abs_SMD_before", "Abs_SMD_after", "Balanced")],
        row.names = FALSE)

  ## ---- Weight statistics ---------------------------------------------------
  cat("\n  Weight statistics:\n")
  cat(sprintf("    Min      : %.4f\n", min(w_raw)))
  cat(sprintf("    Median   : %.4f\n", median(w_raw)))
  cat(sprintf("    Max      : %.4f\n", max(w_raw)))
  cat(sprintf("    CV       : %.2f%%\n", 100 * sd(w_raw) / mean(w_raw)))
  cat(sprintf("    >5x mean : %d patients (%.1f%%)\n",
              sum(w_raw > 5 * mean(w_raw)),
              100 * mean(w_raw > 5 * mean(w_raw))))
  cat("\n")

  out <- structure(
    list(
      balance_table = bal_df,
      ess           = ess,
      ess_pct       = ess_pct,
      n_balanced    = n_balanced,
      all_balanced  = all_balanced,
      love_plot     = love_plot,
      weight_plot   = weight_plot,
      threshold     = threshold
    ),
    class = "maic_diagnostics"
  )
  invisible(out)
}

#' @export
print.maic_diagnostics <- function(x, ...) {
  cat("\n=== MAIC Diagnostics Summary ===\n")
  cat(sprintf("  ESS: %.1f (%.1f%%)\n", x$ess, x$ess_pct))
  cat(sprintf("  Balanced variables: %d (|SMD| < %.2f)\n",
              x$n_balanced, x$threshold))
  if (x$all_balanced)
    cat("  All covariates balanced. [GOOD]\n")
  else
    cat("  WARNING: Some covariates remain imbalanced.\n")
  invisible(x)
}


## ---------------------------------------------------------------------------
## Internal plot helpers
## ---------------------------------------------------------------------------

.make_love_plot <- function(bal_df, threshold, title_suffix) {
  # Reshape to long format
  plot_df <- data.frame(
    Variable = rep(bal_df$Variable, 2),
    Abs_SMD  = c(bal_df$Abs_SMD_before, bal_df$Abs_SMD_after),
    Timing   = rep(c("Before weighting", "After weighting"), each = nrow(bal_df)),
    stringsAsFactors = FALSE
  )
  plot_df$Timing <- factor(plot_df$Timing,
                           levels = c("Before weighting", "After weighting"))

  title <- "Covariate Balance: Love Plot"
  if (!is.null(title_suffix)) title <- paste(title, "-", title_suffix)

  ggplot2::ggplot(plot_df,
                  ggplot2::aes(x = Abs_SMD, y = Variable,
                               colour = Timing, shape = Timing)) +
    ggplot2::geom_vline(xintercept = threshold,
                        linetype = "dashed", colour = "firebrick", linewidth = 0.8) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.4) +
    ggplot2::geom_point(size = 3.5) +
    ggplot2::geom_line(ggplot2::aes(group = Variable), colour = "grey70",
                       linewidth = 0.6) +
    ggplot2::scale_colour_manual(
      values = c("Before weighting" = "#E74C3C", "After weighting" = "#2ECC71")) +
    ggplot2::scale_shape_manual(
      values = c("Before weighting" = 17, "After weighting" = 16)) +
    ggplot2::annotate("text", x = threshold + 0.002, y = 0.5,
                      label = paste("Threshold =", threshold),
                      colour = "firebrick", hjust = 0, size = 3.2, vjust = -0.5) +
    ggplot2::labs(
      title    = title,
      subtitle = "Standardised Mean Difference (|SMD|) before and after MAIC weighting",
      x        = "|Standardised Mean Difference|",
      y        = "Covariate",
      colour   = NULL,
      shape    = NULL,
      caption  = paste("Reference: NICE DSU TSD 18 | Balance threshold: |SMD| <",
                       threshold)
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      legend.position   = "bottom",
      panel.grid.minor  = ggplot2::element_blank(),
      plot.title        = ggplot2::element_text(face = "bold"),
      plot.caption      = ggplot2::element_text(colour = "grey50", size = 9)
    )
}


.make_weight_plot <- function(w_raw, ess, ess_pct, n, title_suffix) {
  wdf   <- data.frame(weight = w_raw)
  title <- "MAIC Weight Distribution"
  if (!is.null(title_suffix)) title <- paste(title, "-", title_suffix)

  ggplot2::ggplot(wdf, ggplot2::aes(x = weight)) +
    ggplot2::geom_histogram(fill = "#3498DB", colour = "white",
                            bins = 40, alpha = 0.85) +
    ggplot2::geom_vline(xintercept = mean(w_raw),
                        linetype = "dashed", colour = "firebrick",
                        linewidth = 0.9) +
    ggplot2::annotate("text",
                      x    = mean(w_raw) * 1.05,
                      y    = Inf,
                      label = sprintf("Mean = %.2f", mean(w_raw)),
                      hjust = 0, vjust = 2,
                      colour = "firebrick", size = 3.5) +
    ggplot2::labs(
      title    = title,
      subtitle = sprintf("n = %d | ESS = %.1f (%.1f%% of n)", n, ess, ess_pct),
      x        = "MAIC Weight",
      y        = "Count",
      caption  = "Wide weight distributions indicate limited population overlap"
    ) +
    ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      plot.title       = ggplot2::element_text(face = "bold"),
      plot.caption     = ggplot2::element_text(colour = "grey50", size = 9)
    )
}
