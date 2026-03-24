## globals.R
## Declares global variables used in ggplot2 aes() calls and data masking
## to suppress R CMD check NOTE: "no visible binding for global variable"
## This is the standard pattern recommended by CRAN and the tidyverse style guide.
## Reference: https://cran.r-project.org/web/packages/dplyr/vignettes/programming.html

utils::globalVariables(c(
  # ---- bootstrap.R: boot_df column names used in aes() ----
  "itc_dr",
  "itc_maic",
  "itc_stc",

  # ---- diagnostics.R: plot_df and wdf column names used in aes() ----
  "Abs_SMD",
  "Variable",
  "Timing",
  "weight",

  # ---- diagnostics.R: balance table columns ----
  "Abs_SMD_before",
  "Abs_SMD_after",
  "SMD_before",
  "SMD_after",
  "Balanced",

  # ---- sensitivity.R: trim_res column names used in aes() ----
  "Trim_pct",
  "ITC_dr",
  "ESS",
  "n_trimmed",

  # ---- sensitivity.R: lovo_res column names used in aes() ----
  "Excluded_var"
))
