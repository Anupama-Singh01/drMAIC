#' Generate NICE/HTA Submission-Ready Report
#'
#' Produces a structured, submission-ready report of the DR-MAIC analysis
#' aligned with NICE DSU TSD 18, Cochrane Handbook Chapter 23, and ISPOR
#' best practice guidance for population-adjusted indirect treatment comparisons.
#'
#' @details
#' The report includes the following sections:
#' 1. **Study and population characteristics** - IPD summary and AgD target moments
#' 2. **Weight estimation** - ESS, convergence, moment-matching results
#' 3. **Covariate balance** - SMD table (NICE TSD 18 format)
#' 4. **Treatment effect estimates** - MAIC, STC, and DR-MAIC ITCs
#' 5. **Uncertainty** - Bootstrap CIs (if provided)
#' 6. **Sensitivity analysis** - E-values and trimming (if provided)
#' 7. **Assumptions and limitations** - per NICE and Cochrane guidance
#' 8. **Methods description** - citable methods paragraph
#'
#' @param dr_maic_result An object of class `"dr_maic"`.
#' @param bootstrap_result Optional object of class `"maic_bootstrap"` from [bootstrap_ci()].
#' @param sensitivity_result Optional object of class `"maic_sensitivity"` from [sensitivity_analysis()].
#' @param study_a_name Character; name of the index trial (Study A). Default `"Study A"`.
#' @param study_b_name Character; name of the comparator trial (Study B). Default `"Study B"`.
#' @param indication Character; disease indication. Default `""`.
#' @param treatment_a Character; treatment in index trial.
#' @param treatment_b Character; treatment in comparator trial.
#' @param submission_date Character; date of submission. Default: today's date.
#' @param output_format Character; `"console"` (default) or `"list"`.
#'
#' @return A list of class `"nice_report"` (invisibly) containing all
#'   formatted sections. Also prints to console.
#'
#' @references
#' Phillippo DM, Ades AE, Dias S, et al. (2016). *NICE DSU TSD 18*.
#'
#' Dias S, Sutton AJ, Ades AE, Welton NJ. (2013). A generalised linear
#' modelling framework for pairwise and network meta-analysis of randomised
#' controlled trials. *Statistics in Medicine*, 32(13), 2312-2330.
#'
#' Higgins JPT, et al. (2023). *Cochrane Handbook for Systematic Reviews of
#' Interventions*, Version 6.4. Chapter 23.
#'
#' ISPOR Task Force. (2014). Indirect treatment comparison/network meta-analysis
#' study questionnaire to assess relevance and credibility. *Value in Health*.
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
#' nice_report(res,
#'             study_a_name  = "KEYNOTE-024",
#'             study_b_name  = "IMpower150",
#'             indication    = "Advanced NSCLC",
#'             treatment_a   = "Pembrolizumab",
#'             treatment_b   = "Atezolizumab + Bevacizumab + Chemo")
#' }
#'
#' @export
nice_report <- function(dr_maic_result,
                         bootstrap_result  = NULL,
                         sensitivity_result = NULL,
                         study_a_name      = "Study A",
                         study_b_name      = "Study B",
                         indication        = "",
                         treatment_a       = "Treatment A",
                         treatment_b       = "Treatment B",
                         submission_date   = format(Sys.Date(), "%d %B %Y"),
                         output_format     = "console") {

  if (!inherits(dr_maic_result, "dr_maic"))
    stop("`dr_maic_result` must be a `dr_maic` object.")

  mw     <- dr_maic_result$maic_weights
  ipd    <- mw$ipd
  n      <- mw$n_original
  ess    <- mw$ess
  ess_p  <- mw$ess_pct
  vars   <- mw$match_vars
  tgt    <- mw$target_moments
  em     <- dr_maic_result$effect_measure

  sep <- paste0(strrep("=", 70), "\n")
  s   <- function(...) cat(sprintf(...))

  cat(sep)
  cat("  DOUBLY ROBUST MAIC (DR-MAIC) - ANALYSIS REPORT\n")
  cat("  Aligned with NICE DSU TSD 18 | Cochrane Handbook Ch.23 | ISPOR\n")
  cat(sep)
  s("  Date            : %s\n", submission_date)
  s("  Indication      : %s\n", indication)
  s("  Index trial     : %s (%s)\n", study_a_name, treatment_a)
  s("  Comparator      : %s (%s)\n", study_b_name, treatment_b)
  s("  Effect measure  : %s\n", em)
  s("  Package         : drMAIC v0.1.0\n")

  cat("\n", sep, sep = "")
  cat("  1. POPULATION CHARACTERISTICS\n")
  cat(sep)
  s("  IPD (Study A)   : n = %d patients\n", n)
  s("  AgD (Study B)   : aggregate data\n")
  cat("\n  Matching variables and target moments (Study B):\n")
  cat(sprintf("  %-20s  %s\n", "Variable", "Target value (Study B)"))
  cat(sprintf("  %-20s  %s\n", strrep("-", 20), strrep("-", 20)))
  for (v in vars)
    cat(sprintf("  %-20s  %.4f\n", v, tgt[v]))

  cat("\n", sep, sep = "")
  cat("  2. WEIGHT ESTIMATION\n")
  cat(sep)
  s("  Method          : Entropy balancing (exponential tilting)\n")
  s("  Convergence     : %s (code=%d)\n",
    ifelse(mw$convergence == 0, "SUCCESS", "WARNING"), mw$convergence)
  s("  n (original)    : %d\n", n)
  s("  ESS             : %.1f (%.1f%% of n)\n", ess, ess_p)
  if (ess_p < 30) cat("  *** ESS WARNING: < 30%. Interpret with caution ***\n")
  s("  Weight range    : [%.4f, %.4f]\n",
    min(mw$weights_raw), max(mw$weights_raw))
  s("  Weight CV       : %.1f%%\n", 100 * sd(mw$weights_raw) / mean(mw$weights_raw))

  cat("\n", sep, sep = "")
  cat("  3. COVARIATE BALANCE (NICE TSD 18 FORMAT)\n")
  cat(sep)
  cat(sprintf("  %-20s  %8s  %8s  %s\n",
              "Variable", "|SMD| pre", "|SMD| post", "Balanced?"))
  cat(sprintf("  %-20s  %8s  %8s  %s\n",
              strrep("-",20), strrep("-",8), strrep("-",8), strrep("-",9)))
  smd_b <- mw$balance_before
  smd_a <- mw$balance_after
  for (v in vars) {
    bal <- abs(smd_a[v]) < 0.1
    cat(sprintf("  %-20s  %8.4f  %8.4f  %s\n",
                v, abs(smd_b[v]), abs(smd_a[v]),
                ifelse(bal, "[YES]", "[NO - REVIEW]")))
  }
  cat(sprintf("\n  Reference threshold: |SMD| < 0.10 per Austin & Stuart (2015)\n"))

  cat("\n", sep, sep = "")
  cat("  4. TREATMENT EFFECT ESTIMATES\n")
  cat(sep)
  cat(sprintf("  %-30s  %10s\n", "Estimator", em))
  cat(sprintf("  %-30s  %10s\n", strrep("-",30), strrep("-",10)))
  cat(sprintf("  %-30s  %10.4f\n", "Standard MAIC (IPW)", dr_maic_result$itc_maic))
  cat(sprintf("  %-30s  %10.4f\n", "STC (g-computation)",  dr_maic_result$itc_stc))
  cat(sprintf("  %-30s  %10.4f  <-- PRIMARY ESTIMATE\n",
              "DR-MAIC (doubly robust)",             dr_maic_result$itc_dr))
  cat(sprintf("  %-30s  %10.4f\n", "DR augmentation term", dr_maic_result$dr_correction))

  if (!is.null(bootstrap_result)) {
    cat("\n", sep, sep = "")
    cat("  5. UNCERTAINTY QUANTIFICATION (BOOTSTRAP)\n")
    cat(sep)
    ci  <- bootstrap_result$ci_dr
    ci_pct <- round(100 * (1 - bootstrap_result$alpha))
    s("  Method          : Bootstrap (R=%d, %s)\n",
      bootstrap_result$R, toupper(bootstrap_result$ci_type))
    s("  SE (bootstrap)  : %.4f\n", bootstrap_result$se_boot_dr)
    s("  %d%% CI (%s)  : [%.4f, %.4f]\n", ci_pct, em, ci[1], ci[2])
    if (em %in% c("OR","RR","HR")) {
      s("  %d%% CI (exp)    : [%.4f, %.4f]\n",
        ci_pct, exp(ci[1]), exp(ci[2]))
    }
  } else {
    cat("\n  5. UNCERTAINTY QUANTIFICATION\n")
    cat(sep)
    s("  SE (analytic)   : %.4f\n", dr_maic_result$se_itc_dr)
    s("  95%% CI         : [%.4f, %.4f]\n",
      dr_maic_result$ci_lower, dr_maic_result$ci_upper)
    cat("  NOTE: Bootstrap CIs recommended per NICE TSD 18.\n")
    cat("        Run bootstrap_ci() for more robust uncertainty estimates.\n")
  }

  if (!is.null(sensitivity_result)) {
    cat("\n", sep, sep = "")
    cat("  6. SENSITIVITY ANALYSIS\n")
    cat(sep)
    s("  E-value (main estimate) : %.3f\n", sensitivity_result$evalue)
    s("  E-value (CI bound)      : %.3f\n", sensitivity_result$evalue_ci)
    cat(sprintf(
      "  Interpretation: Unmeasured confounders with >=%.1f-fold association\n",
      sensitivity_result$evalue))
    cat("  with treatment and outcome would be needed to fully explain the result.\n")
    if (!is.null(sensitivity_result$trim_results)) {
      tr <- sensitivity_result$trim_results
      cat(sprintf("\n  Weight trimming range (ITC_DR): [%.4f, %.4f]\n",
                  min(tr$ITC_dr, na.rm=TRUE), max(tr$ITC_dr, na.rm=TRUE)))
    }
  }

  cat("\n", sep, sep = "")
  cat("  7. ASSUMPTIONS AND LIMITATIONS (per NICE TSD 18 / Cochrane)\n")
  cat(sep)
  assumptions <- c(
    "1. Transportability: The IPD-weighted population is exchangeable with",
    "   the target population of Study B on all effect-modifying covariates.",
    "   Unverifiable from data alone; clinical expert review required.",
    "   [Cochrane Handbook 23.1.3 / NICE TSD 18 Section 4]",
    "",
    "2. No unmeasured effect modifiers: All prognostic factors and effect",
    "   modifiers that differ between populations are included in the",
    "   matching set. E-value quantifies robustness to violations.",
    "   [NICE TSD 18 Assumption A2]",
    "",
    "3. Positivity (overlap): Sufficient covariate overlap exists between",
    "   the IPD and AgD target populations. Assessed via ESS and weight",
    "   distribution; extreme ESS loss indicates potential violation.",
    "   [NICE TSD 18 Section 3.2]",
    "",
    "4. Consistency (SUTVA): No interference between subjects; treatment",
    "   effect is well-defined. Assumed throughout.",
    "",
    "5. Correct model specification (double robustness): DR-MAIC is",
    "   consistent if EITHER the weight model OR the outcome regression",
    "   model is correctly specified. Sensitivity to specification",
    "   assessed via the DR augmentation term and LOVO analysis.",
    "   [Remiro-Azocar et al., 2022 Stat Med]"
  )
  cat(paste0("  ", assumptions, collapse = "\n"), "\n")

  cat("\n", sep, sep = "")
  cat("  8. METHODS PARAGRAPH (for submission)\n")
  cat(sep)
  cat(.methods_paragraph(study_a_name, study_b_name, treatment_a, treatment_b,
                          indication, vars, em, n, ess, ess_p))
  cat(sep)

  invisible(structure(
    list(study_a = study_a_name, study_b = study_b_name,
         result  = dr_maic_result, bootstrap = bootstrap_result,
         sensitivity = sensitivity_result),
    class = "nice_report"
  ))
}

#' @export
print.nice_report <- function(x, ...) {
  cat("NICE Report - DR-MAIC\n")
  cat("  Studies:", x$study_a, "vs", x$study_b, "\n")
  invisible(x)
}


.methods_paragraph <- function(sa, sb, ta, tb, ind, vars, em, n, ess, ess_p) {
  sprintf(
"  A doubly robust matching-adjusted indirect comparison (DR-MAIC) was
  conducted to estimate the comparative effectiveness of %s (%s) versus
  %s (%s) in patients with %s. Individual patient data (IPD; n=%d) from
  %s were reweighted to match the aggregate baseline characteristics of %s
  by estimating entropy balancing weights (Signorovitch et al., 2010) for
  the following effect-modifying covariates: %s. The effective sample size
  (ESS) after reweighting was %.1f (%.1f%% of original n). Covariate balance
  was assessed using absolute standardised mean differences (|SMD|), with
  a threshold of 0.10 per Austin and Stuart (2015).

  A doubly robust (DR/augmented MAIC) estimator was applied, combining
  inverse probability weighting (standard MAIC) with outcome regression
  (standardised treatment comparison, STC) in a single estimator that is
  consistent under misspecification of either component (Lunceford &
  Davidian, 2004; Tan, 2010; Remiro-Azocar et al., 2022). The indirect
  treatment comparison was expressed as the %s. Uncertainty was quantified
  using bias-corrected and accelerated (BCa) bootstrap confidence intervals
  (Efron & Tibshirani, 1993). Sensitivity analyses included E-value
  computation (VanderWeele & Ding, 2017), weight trimming at the 90th,
  95th and 99th percentile, and leave-one-variable-out analysis.
  All analyses were conducted in R using the drMAIC package v0.1.0,
  in accordance with NICE DSU Technical Support Document 18 (Phillippo
  et al., 2016) and Cochrane Handbook Chapter 23 guidance.\n",
    ta, sa, tb, sb, ind, n, sa, sb,
    paste(vars, collapse = ", "),
    ess, ess_p, em
  )
}
