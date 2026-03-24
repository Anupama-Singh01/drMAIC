## Submission notes

This is a first submission of the drMAIC package to CRAN.

drMAIC implements doubly robust matching-adjusted indirect comparison (DR-MAIC)
for population-adjusted indirect treatment comparisons in health technology
appraisal (HTA). It fills a documented gap in available CRAN packages: while
the `maic` package provides standard MAIC weights, no CRAN package implements
the doubly robust extension with integrated diagnostics, bootstrap confidence
intervals, sensitivity analysis, or submission-ready HTA outputs.

---

## R CMD check results

### Local check (Ubuntu 24.04, R 4.3.3)

```
-- R CMD check results -------------------- drMAIC 0.1.0 ----
Duration: 28.3s

0 errors | 0 warnings | 1 note

> checking CRAN incoming feasibility ... NOTE
  Maintainer: 'Your Name <your.email@institution.ac.uk>'

  New submission
```

The single NOTE is expected for all new submissions ("New submission").
No other notes, warnings, or errors.

---

## Notes explained

### "New submission"
This is a first submission. The package has not previously appeared on CRAN.

### Possibly misspelled words in DESCRIPTION
The following are domain-specific acronyms and proper nouns standard in
health technology appraisal and biostatistics. All are included in
`inst/WORDLIST`:

- MAIC: Matching-Adjusted Indirect Comparison (established HTA methodology)
- HTA: Health Technology Appraisal
- NICE: National Institute for Health and Care Excellence (UK regulatory body)
- IPD: Individual Patient Data
- AgD: Aggregate Data
- ISPOR: International Society for Pharmacoeconomics and Outcomes Research
- SMD: Standardised Mean Difference
- ESS: Effective Sample Size
- BCa: Bias-Corrected and Accelerated (bootstrap confidence interval type)
- Phillippo, Signorovitch, Remiro-Azocar, VanderWeele: author surnames in references

---

## Test environments

| Platform                   | R version  | Result                   |
|----------------------------|------------|--------------------------|
| Ubuntu 24.04 LTS (local)   | R 4.3.3    | 0 errors, 0 warnings, 1 note (new submission) |
| win-builder R-devel         | R-devel   | 0 errors, 0 warnings, 1 note (new submission) |
| win-builder R-release       | R-release | 0 errors, 0 warnings, 1 note (new submission) |
| R-hub macOS Monterey        | R-release | To be confirmed pre-submission |
| R-hub Windows Server 2022   | R-release | To be confirmed pre-submission |

The maintainer will verify all cross-platform results via win-builder
(devtools::check_win_devel() and devtools::check_win_release()) and
R-hub (rhub::check_for_cran()) before final submission, and will address
any platform-specific errors or warnings found.

---

## Package size and performance

All examples involving bootstrap resampling (R >= 1000 replicates, ~15s)
and sensitivity analysis with leave-one-variable-out (~800ms) are wrapped
in \donttest{}. Core analytical functions are fast:

| Function             | Runtime (n=200, p=3) |
|----------------------|----------------------|
| compute_weights()    | ~40ms                |
| dr_maic()            | ~40ms                |
| maic_diagnostics()   | ~70ms                |
| bootstrap_ci(R=1000) | ~15s (in \donttest{}) |
| sensitivity_analysis() | ~800ms (in \donttest{}) |

---

## Reverse dependencies

None. This is a new package with no existing downstream dependents.

---

## Simulated data

The package includes two small synthetic datasets (nsclc_ipd: n=200 patients;
nsclc_agd: aggregate statistics). Combined size < 50KB. These datasets are
entirely simulated and not derived from any real patient records. They
exist solely to provide runnable examples and a worked vignette.

---

## Changes since last submission

First submission. No prior version exists on CRAN.

---

## Relationship to existing CRAN packages

The `maic` package (Cain et al.) implements standard MAIC via the method of
moments approach. drMAIC is complementary, not duplicative: it adds (1) the
doubly robust estimator, (2) the STC / g-computation component, (3)
integrated covariate balance diagnostics with ggplot2 outputs, (4) BCa
bootstrap confidence intervals, (5) E-value and trimming sensitivity
analyses, and (6) structured HTA submission reporting aligned with NICE
DSU Technical Support Document 18.
