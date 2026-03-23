## data-raw/generate_data.R
## Script to generate and save the example NSCLC datasets
## Run once: source("data-raw/generate_data.R")

set.seed(2024L)

n <- 200  # IPD sample size

## ---- Simulate IPD (Study A) -----------------------------------------------
# Study A: single-arm trial, slightly younger population, more ECOG 0
nsclc_ipd <- data.frame(
  patient_id  = seq_len(n),
  age         = round(rnorm(n, mean = 62, sd = 9)),
  ecog        = rbinom(n, 1, prob = 0.40),     # 40% ECOG 1/2
  smoker      = rbinom(n, 1, prob = 0.72),     # 72% ever-smokers
  pdl1_high   = rbinom(n, 1, prob = 0.55),     # 55% PDL1 high
  prior_lines = rbinom(n, 1, prob = 0.35)      # 35% had ≥1 prior line
)

# Generate response: logistic model with covariate effects
lp_resp <- -0.5 + 0.45 * nsclc_ipd$pdl1_high -
             0.25 * nsclc_ipd$ecog +
             0.15 * nsclc_ipd$smoker -
             0.02 * (nsclc_ipd$age - 60) -
             0.30 * nsclc_ipd$prior_lines

p_resp   <- 1 / (1 + exp(-lp_resp))
nsclc_ipd$response <- rbinom(n, 1, prob = p_resp)

# Generate OS: Weibull with covariate effects
lp_os  <- 0.20 * nsclc_ipd$ecog - 0.30 * nsclc_ipd$pdl1_high +
           0.01 * (nsclc_ipd$age - 60)  + 0.15 * nsclc_ipd$prior_lines
scale  <- exp(2.5 + lp_os)
os_raw <- rweibull(n, shape = 1.4, scale = scale)
cens   <- runif(n, min = 12, max = 36)

nsclc_ipd$os_time  <- round(pmin(os_raw, cens), 2)
nsclc_ipd$os_event <- as.integer(os_raw <= cens)

cat("Study A (IPD): n =", n, "\n")
cat("  Response rate:", round(mean(nsclc_ipd$response), 3), "\n")
cat("  Median OS    :", round(median(nsclc_ipd$os_time), 1), "months\n")
cat("  Covariate summary:\n")
cat("    Mean age    :", round(mean(nsclc_ipd$age), 1), "\n")
cat("    % ECOG 1/2  :", round(mean(nsclc_ipd$ecog) * 100, 1), "%\n")
cat("    % Smoker    :", round(mean(nsclc_ipd$smoker) * 100, 1), "%\n")
cat("    % PDL1-high :", round(mean(nsclc_ipd$pdl1_high) * 100, 1), "%\n")

## ---- Simulate AgD (Study B) -----------------------------------------------
# Study B has an older, sicker population (more ECOG 1/2, more prior lines)
n_agd <- 185

nsclc_agd <- list(
  mean_age        = 66.8,
  sd_age          = 8.5,
  prop_ecog1      = 0.55,          # more ECOG 1/2 than Study A
  prop_smoker     = 0.80,
  prop_pdl1_high  = 0.48,
  prop_prior_lines = 0.52,
  # Simulated response rate for study B (worse due to population differences)
  response_rate   = 0.34,
  response_se     = sqrt(0.34 * 0.66 / n_agd),
  n_agd           = n_agd,
  os_median       = 14.2,
  os_hr_ref       = NA_real_
)

cat("\nStudy B (AgD): n =", n_agd, "\n")
cat("  Response rate    :", nsclc_agd$response_rate, "\n")
cat("  Mean age         :", nsclc_agd$mean_age, "\n")
cat("  % ECOG 1/2       :", nsclc_agd$prop_ecog1 * 100, "%\n")
cat("  % Smoker         :", nsclc_agd$prop_smoker * 100, "%\n")

## ---- Save to package data/ directory ---------------------------------------
usethis_available <- requireNamespace("usethis", quietly = TRUE)
if (usethis_available) {
  usethis::use_data(nsclc_ipd, nsclc_agd, overwrite = TRUE)
  cat("\nData saved to data/ directory via usethis.\n")
} else {
  # Manual save
  save(nsclc_ipd, file = "../data/nsclc_ipd.rda", compress = "xz")
  save(nsclc_agd, file = "../data/nsclc_agd.rda", compress = "xz")
  cat("\nData saved manually to data/ directory.\n")
}
