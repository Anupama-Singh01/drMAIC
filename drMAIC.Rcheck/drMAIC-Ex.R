pkgname <- "drMAIC"
source(file.path(R.home("share"), "R", "examples-header.R"))
options(warn = 1)
options(pager = "console")
base::assign(".ExTimings", "drMAIC-Ex.timings", pos = 'CheckExEnv')
base::cat("name\tuser\tsystem\telapsed\n", file=base::get(".ExTimings", pos = 'CheckExEnv'))
base::assign(".format_ptime",
function(x) {
  if(!is.na(x[4L])) x[1L] <- x[1L] + x[4L]
  if(!is.na(x[5L])) x[2L] <- x[2L] + x[5L]
  options(OutDec = '.')
  format(x[1L:3L], digits = 7L)
},
pos = 'CheckExEnv')

### * </HEADER>
library('drMAIC')

base::assign(".oldSearch", base::search(), pos = 'CheckExEnv')
base::assign(".old_wd", base::getwd(), pos = 'CheckExEnv')
cleanEx()
nameEx("bootstrap_ci")
### * bootstrap_ci

flush(stderr()); flush(stdout())

base::assign(".ptime", proc.time(), pos = "CheckExEnv")
### Name: bootstrap_ci
### Title: Bootstrap Confidence Intervals for DR-MAIC
### Aliases: bootstrap_ci

### ** Examples

## No test: 
data(nsclc_ipd); data(nsclc_agd)
w   <- compute_weights(nsclc_ipd,
         c(age = nsclc_agd$mean_age, ecog = nsclc_agd$prop_ecog1,
           smoker = nsclc_agd$prop_smoker), c("age","ecog","smoker"))
res <- dr_maic(w, "response", "binary",
               comparator_estimate = nsclc_agd$response_rate,
               comparator_se       = nsclc_agd$response_se)
boot_res <- bootstrap_ci(res, R = 500, seed = 42)
print(boot_res)
boot_res$boot_plot
## End(No test)




base::assign(".dptime", (proc.time() - get(".ptime", pos = "CheckExEnv")), pos = "CheckExEnv")
base::cat("bootstrap_ci", base::get(".format_ptime", pos = 'CheckExEnv')(get(".dptime", pos = "CheckExEnv")), "\n", file=base::get(".ExTimings", pos = 'CheckExEnv'), append=TRUE, sep="\t")
cleanEx()
nameEx("compute_weights")
### * compute_weights

flush(stderr()); flush(stdout())

base::assign(".ptime", proc.time(), pos = "CheckExEnv")
### Name: compute_weights
### Title: Compute MAIC Weights via Entropy Balancing
### Aliases: compute_weights

### ** Examples

## No test: 
# Load example NSCLC dataset
data(nsclc_ipd)
data(nsclc_agd)

# Target moments from AgD comparator trial
target <- c(
  age     = nsclc_agd$mean_age,
  ecog    = nsclc_agd$prop_ecog1,
  smoker  = nsclc_agd$prop_smoker
)

# Compute MAIC weights
w <- compute_weights(
  ipd            = nsclc_ipd,
  target_moments = target,
  match_vars     = c("age", "ecog", "smoker")
)
print(w)
summary(w)
## End(No test)



base::assign(".dptime", (proc.time() - get(".ptime", pos = "CheckExEnv")), pos = "CheckExEnv")
base::cat("compute_weights", base::get(".format_ptime", pos = 'CheckExEnv')(get(".dptime", pos = "CheckExEnv")), "\n", file=base::get(".ExTimings", pos = 'CheckExEnv'), append=TRUE, sep="\t")
cleanEx()
nameEx("dr_maic")
### * dr_maic

flush(stderr()); flush(stdout())

base::assign(".ptime", proc.time(), pos = "CheckExEnv")
### Name: dr_maic
### Title: Doubly Robust MAIC Estimation
### Aliases: dr_maic

### ** Examples

## No test: 
data(nsclc_ipd)
data(nsclc_agd)

# Step 1: Compute weights
w <- compute_weights(
  ipd            = nsclc_ipd,
  target_moments = c(age = nsclc_agd$mean_age,
                     ecog   = nsclc_agd$prop_ecog1,
                     smoker = nsclc_agd$prop_smoker),
  match_vars     = c("age", "ecog", "smoker")
)

# Step 2: DR-MAIC for binary outcome
res <- dr_maic(
  maic_weights         = w,
  outcome_var          = "response",
  outcome_type         = "binary",
  comparator_estimate  = nsclc_agd$response_rate,
  comparator_se        = nsclc_agd$response_se,
  effect_measure       = "OR"
)
print(res)
summary(res)

## End(No test)



base::assign(".dptime", (proc.time() - get(".ptime", pos = "CheckExEnv")), pos = "CheckExEnv")
base::cat("dr_maic", base::get(".format_ptime", pos = 'CheckExEnv')(get(".dptime", pos = "CheckExEnv")), "\n", file=base::get(".ExTimings", pos = 'CheckExEnv'), append=TRUE, sep="\t")
cleanEx()
nameEx("maic_diagnostics")
### * maic_diagnostics

flush(stderr()); flush(stdout())

base::assign(".ptime", proc.time(), pos = "CheckExEnv")
### Name: maic_diagnostics
### Title: Covariate Balance Diagnostics for MAIC
### Aliases: maic_diagnostics

### ** Examples

## No test: 
data(nsclc_ipd)
data(nsclc_agd)

w <- compute_weights(
  ipd            = nsclc_ipd,
  target_moments = c(age = nsclc_agd$mean_age,
                     ecog = nsclc_agd$prop_ecog1,
                     smoker = nsclc_agd$prop_smoker),
  match_vars     = c("age", "ecog", "smoker")
)

diag <- maic_diagnostics(w)
print(diag)
diag$love_plot
diag$weight_plot

## End(No test)



base::assign(".dptime", (proc.time() - get(".ptime", pos = "CheckExEnv")), pos = "CheckExEnv")
base::cat("maic_diagnostics", base::get(".format_ptime", pos = 'CheckExEnv')(get(".dptime", pos = "CheckExEnv")), "\n", file=base::get(".ExTimings", pos = 'CheckExEnv'), append=TRUE, sep="\t")
cleanEx()
nameEx("nice_report")
### * nice_report

flush(stderr()); flush(stdout())

base::assign(".ptime", proc.time(), pos = "CheckExEnv")
### Name: nice_report
### Title: Generate NICE/HTA Submission-Ready Report
### Aliases: nice_report

### ** Examples

## No test: 
data(nsclc_ipd); data(nsclc_agd)
w   <- compute_weights(nsclc_ipd,
         c(age = nsclc_agd$mean_age, ecog = nsclc_agd$prop_ecog1,
           smoker = nsclc_agd$prop_smoker), c("age","ecog","smoker"))
res <- dr_maic(w, "response", "binary",
               comparator_estimate = nsclc_agd$response_rate,
               comparator_se       = nsclc_agd$response_se)
nice_report(res,
            study_a_name  = "KEYNOTE-024",
            study_b_name  = "IMpower150",
            indication    = "Advanced NSCLC",
            treatment_a   = "Pembrolizumab",
            treatment_b   = "Atezolizumab + Bevacizumab + Chemo")
## End(No test)




base::assign(".dptime", (proc.time() - get(".ptime", pos = "CheckExEnv")), pos = "CheckExEnv")
base::cat("nice_report", base::get(".format_ptime", pos = 'CheckExEnv')(get(".dptime", pos = "CheckExEnv")), "\n", file=base::get(".ExTimings", pos = 'CheckExEnv'), append=TRUE, sep="\t")
cleanEx()
nameEx("nsclc_agd")
### * nsclc_agd

flush(stderr()); flush(stdout())

base::assign(".ptime", proc.time(), pos = "CheckExEnv")
### Name: nsclc_agd
### Title: Simulated NSCLC Aggregate Data (Study B — Comparator)
### Aliases: nsclc_agd
### Keywords: datasets

### ** Examples

data(nsclc_agd)
str(nsclc_agd)



base::assign(".dptime", (proc.time() - get(".ptime", pos = "CheckExEnv")), pos = "CheckExEnv")
base::cat("nsclc_agd", base::get(".format_ptime", pos = 'CheckExEnv')(get(".dptime", pos = "CheckExEnv")), "\n", file=base::get(".ExTimings", pos = 'CheckExEnv'), append=TRUE, sep="\t")
cleanEx()
nameEx("nsclc_ipd")
### * nsclc_ipd

flush(stderr()); flush(stdout())

base::assign(".ptime", proc.time(), pos = "CheckExEnv")
### Name: nsclc_ipd
### Title: Simulated NSCLC Individual Patient Data (Study A)
### Aliases: nsclc_ipd
### Keywords: datasets

### ** Examples

data(nsclc_ipd)
head(nsclc_ipd)
summary(nsclc_ipd)



base::assign(".dptime", (proc.time() - get(".ptime", pos = "CheckExEnv")), pos = "CheckExEnv")
base::cat("nsclc_ipd", base::get(".format_ptime", pos = 'CheckExEnv')(get(".dptime", pos = "CheckExEnv")), "\n", file=base::get(".ExTimings", pos = 'CheckExEnv'), append=TRUE, sep="\t")
cleanEx()
nameEx("sensitivity_analysis")
### * sensitivity_analysis

flush(stderr()); flush(stdout())

base::assign(".ptime", proc.time(), pos = "CheckExEnv")
### Name: sensitivity_analysis
### Title: Sensitivity Analysis for DR-MAIC
### Aliases: sensitivity_analysis

### ** Examples

## No test: 
data(nsclc_ipd)
data(nsclc_agd)

w   <- compute_weights(nsclc_ipd,
         c(age = nsclc_agd$mean_age, ecog = nsclc_agd$prop_ecog1,
           smoker = nsclc_agd$prop_smoker),
         c("age","ecog","smoker"))
res <- dr_maic(w, "response", "binary",
               comparator_estimate = nsclc_agd$response_rate,
               comparator_se       = nsclc_agd$response_se)
sa  <- sensitivity_analysis(res)
sa$evalue
sa$trim_plot

## End(No test)



base::assign(".dptime", (proc.time() - get(".ptime", pos = "CheckExEnv")), pos = "CheckExEnv")
base::cat("sensitivity_analysis", base::get(".format_ptime", pos = 'CheckExEnv')(get(".dptime", pos = "CheckExEnv")), "\n", file=base::get(".ExTimings", pos = 'CheckExEnv'), append=TRUE, sep="\t")
### * <FOOTER>
###
cleanEx()
options(digits = 7L)
base::cat("Time elapsed: ", proc.time() - base::get("ptime", pos = 'CheckExEnv'),"\n")
grDevices::dev.off()
###
### Local variables: ***
### mode: outline-minor ***
### outline-regexp: "\\(> \\)?### [*]+" ***
### End: ***
quit('no')
