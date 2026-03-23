#' Simulated NSCLC Individual Patient Data (Study A)
#'
#' A simulated individual patient dataset (IPD) representing a hypothetical
#' single-arm trial of an immunotherapy agent in advanced non-small cell lung
#' cancer (NSCLC). Created for demonstration of the drMAIC package.
#'
#' @format A data frame with 200 rows and 8 variables:
#' \describe{
#'   \item{patient_id}{Patient identifier.}
#'   \item{age}{Age in years (continuous).}
#'   \item{ecog}{ECOG performance status (binary: 0 = ECOG 0, 1 = ECOG 1/2).}
#'   \item{smoker}{Smoking history (binary: 1 = ever-smoker, 0 = never-smoker).}
#'   \item{pdl1_high}{PD-L1 expression >=50% (binary: 1 = high, 0 = low/negative).}
#'   \item{prior_lines}{Number of prior lines of therapy (0 or 1).}
#'   \item{response}{Objective response (binary: 1 = responder, 0 = non-responder).}
#'   \item{os_time}{Overall survival time in months (censored).}
#'   \item{os_event}{Overall survival event indicator (1 = death, 0 = censored).}
#' }
#'
#' @source Simulated data. Not based on any real trial. For illustration only.
#'
#' @examples
#' data(nsclc_ipd)
#' head(nsclc_ipd)
#' summary(nsclc_ipd)
"nsclc_ipd"

#' Simulated NSCLC Aggregate Data (Study B — Comparator)
#'
#' Simulated aggregate data (AgD) representing published summary statistics
#' from a hypothetical comparator trial in advanced NSCLC.
#'
#' @format A list with the following elements:
#' \describe{
#'   \item{mean_age}{Mean age of trial population.}
#'   \item{prop_ecog1}{Proportion with ECOG 1/2.}
#'   \item{prop_smoker}{Proportion with smoking history.}
#'   \item{prop_pdl1_high}{Proportion with PD-L1 >=50%.}
#'   \item{prop_prior_lines}{Proportion with >= 1 prior line.}
#'   \item{response_rate}{Observed response rate (proportion).}
#'   \item{response_se}{Standard error of response rate.}
#'   \item{n_agd}{Sample size of comparator trial.}
#'   \item{os_median}{Median OS in months.}
#'   \item{os_hr_ref}{Log-HR (vs common reference arm, if available).}
#' }
#'
#' @source Simulated data. Not based on any real trial. For illustration only.
#'
#' @examples
#' data(nsclc_agd)
#' str(nsclc_agd)
"nsclc_agd"
