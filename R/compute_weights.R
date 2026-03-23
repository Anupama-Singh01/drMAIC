#' Compute MAIC Weights via Entropy Balancing
#'
#' Estimates matching-adjusted indirect comparison (MAIC) weights by solving
#' the entropy balancing / exponential tilting problem. Weights are chosen so
#' that the weighted moments of the IPD covariates match the aggregate data (AgD)
#' target moments. The method follows the approach described in Signorovitch et al.
#' (2010) and formalised by Phillippo et al. (2016) and NICE DSU TSD 18.
#'
#' @details
#' **Statistical method:**
#' Given individual patient data (IPD) from study A (index trial) with covariates
#' \eqn{X_i, i=1,\ldots,n} and target aggregate statistics \eqn{\bar{X}_{target}}
#' from study B (comparator), MAIC weights are defined by exponential tilting:
#'
#' \deqn{w_i = \exp(X_i^\top \hat{\lambda})}
#'
#' where \eqn{\hat{\lambda}} solves the moment-matching equations:
#' \deqn{\sum_{i=1}^n w_i X_i = n \bar{X}_{target}}
#'
#' Equivalently, \eqn{\hat{\lambda}} minimises the convex objective:
#' \deqn{Q(\lambda) = \sum_{i=1}^n \exp(X_i^\top \lambda) - n \lambda^\top \bar{X}_{target}}
#'
#' Weights are returned in two forms: raw (unnormalized, sum to n_eff) and
#' normalized (sum to 1). The normalized weights are used for estimation.
#'
#' **NICE alignment:** The weight computation follows NICE DSU TSD 18 (Phillippo
#' et al., 2016, 2020) guidance on MAIC for population-adjusted ITC.
#'
#' @param ipd A data frame of individual patient data from the index trial.
#'   Must contain the covariates listed in `match_vars`.
#' @param target_moments A named numeric vector or list of target aggregate
#'   statistics (means, and optionally variances/proportions) from the comparator
#'   study AgD. Names must match column names in `ipd`.
#' @param match_vars Character vector of covariate names to match. If `NULL`,
#'   uses all names in `target_moments`.
#' @param match_var_types Named character vector specifying the type of each
#'   matching variable: `"mean"` (continuous, match on mean),
#'   `"mean_sd"` (continuous, match on mean AND standard deviation via
#'   second moment), or `"proportion"` (binary, match on proportion).
#'   Defaults to `"mean"` for all variables.
#' @param optimizer Optimisation algorithm passed to [stats::optim()].
#'   Default `"BFGS"`. Use `"Nelder-Mead"` if BFGS fails to converge.
#' @param maxit Maximum iterations for optimiser. Default 10000.
#' @param verbose Logical; print convergence information. Default `TRUE`.
#'
#' @return A list of class `"maic_weights"` containing:
#' \describe{
#'   \item{`weights`}{Numeric vector of normalized weights (sum to 1), length n.}
#'   \item{`weights_raw`}{Numeric vector of unnormalized weights.}
#'   \item{`lambda`}{Estimated Lagrange multiplier vector \eqn{\hat{\lambda}}.}
#'   \item{`ess`}{Effective sample size.}
#'   \item{`ess_pct`}{ESS as percentage of original n.}
#'   \item{`n_original`}{Original sample size.}
#'   \item{`convergence`}{Convergence code from [stats::optim()] (0 = success).}
#'   \item{`balance_before`}{SMD before weighting (named vector).}
#'   \item{`balance_after`}{SMD after weighting (named vector).}
#'   \item{`match_vars`}{Character vector of matched variables.}
#'   \item{`target_moments`}{Target moments used for matching.}
#'   \item{`ipd`}{Original IPD data frame (stored for downstream functions).}
#' }
#'
#' @references
#' Signorovitch JE, Wu EQ, Yu AP, et al. (2010). Comparative effectiveness
#' without head-to-head trials: a method for matching-adjusted indirect
#' comparisons applied to psoriasis treatment with adalimumab or etanercept.
#' *PharmacoEconomics*, 28(10), 935-945.
#'
#' Phillippo DM, Ades AE, Dias S, et al. (2016). Methods for population-adjusted
#' indirect comparisons in submissions to NICE. *NICE Decision Support Unit TSD 18*.
#'
#' Phillippo DM, Ades AE, Dias S, et al. (2020). Population adjustment methods
#' for indirect comparisons: A review of national institute for health and care
#' excellence technology appraisals. *International Journal of Technology
#' Assessment in Health Care*, 36(5), 454-461.
#'
#' @examples
#' \donttest{
#' # Load example NSCLC dataset
#' data(nsclc_ipd)
#' data(nsclc_agd)
#'
#' # Target moments from AgD comparator trial
#' target <- c(
#'   age     = nsclc_agd$mean_age,
#'   ecog    = nsclc_agd$prop_ecog1,
#'   smoker  = nsclc_agd$prop_smoker
#' )
#'
#' # Compute MAIC weights
#' w <- compute_weights(
#'   ipd           = nsclc_ipd,
#'   target_moments = target,
#'   match_vars     = c("age", "ecog", "smoker")
#' )
#' print(w)
#' summary(w)
#'
#' }
#' @export
compute_weights <- function(ipd,
                            target_moments,
                            match_vars      = NULL,
                            match_var_types = NULL,
                            optimizer       = "BFGS",
                            maxit           = 10000L,
                            verbose         = TRUE) {

  ## ---- Input validation ----------------------------------------------------
  if (!is.data.frame(ipd))
    stop("`ipd` must be a data frame.")
  if (!is.numeric(target_moments) && !is.list(target_moments))
    stop("`target_moments` must be a named numeric vector or list.")

  if (is.null(match_vars)) {
    # Use mean-type moments (exclude anything labelled _sd or _var)
    all_nm    <- names(target_moments)
    match_vars <- all_nm[!grepl("_sd$|_var$|_2$", all_nm)]
  }

  missing_cols <- setdiff(match_vars, names(ipd))
  if (length(missing_cols) > 0)
    stop("Covariates not found in `ipd`: ",
         paste(missing_cols, collapse = ", "))

  n    <- nrow(ipd)
  X    <- as.matrix(ipd[, match_vars, drop = FALSE])

  ## ---- Centre covariates around target moments -----------------------------
  mu_target <- as.numeric(target_moments[match_vars])
  names(mu_target) <- match_vars

  # Centred design matrix: Z_i = X_i - mu_target
  Z <- sweep(X, 2, mu_target, FUN = "-")

  # Optionally augment with second moments for continuous vars
  if (!is.null(match_var_types)) {
    sd_vars <- names(match_var_types)[match_var_types == "mean_sd"]
    if (length(sd_vars) > 0) {
      sd_targets <- as.numeric(target_moments[paste0(sd_vars, "_sd")])
      for (k in seq_along(sd_vars)) {
        v <- sd_vars[k]
        Z2 <- (ipd[[v]])^2 - (mu_target[v]^2 + sd_targets[k]^2)
        Z  <- cbind(Z, Z2)
        colnames(Z)[ncol(Z)] <- paste0(v, "_2nd")
      }
    }
  }

  ## ---- Entropy balancing objective -----------------------------------------
  # Minimise Q(lambda) = sum(exp(Z %*% lambda)) over lambda
  # Score: dQ/dlambda = Z^T w_raw  (should = 0 at solution)
  obj_fn <- function(lambda) {
    w_raw <- exp(Z %*% lambda)
    list(value = sum(w_raw),
         grad  = as.numeric(t(Z) %*% w_raw))
  }

  obj_only  <- function(lambda) obj_fn(lambda)$value
  grad_only <- function(lambda) obj_fn(lambda)$grad

  lambda_init <- rep(0, ncol(Z))

  opt <- tryCatch(
    optim(par     = lambda_init,
          fn      = obj_only,
          gr      = grad_only,
          method  = optimizer,
          control = list(maxit = maxit, trace = 0)),
    error = function(e) {
      message("BFGS failed, retrying with Nelder-Mead: ", e$message)
      optim(par     = lambda_init,
            fn      = obj_only,
            method  = "Nelder-Mead",
            control = list(maxit = maxit * 2))
    }
  )

  if (opt$convergence != 0 && verbose)
    warning("Optimiser did not converge (code=", opt$convergence,
            "). Increase `maxit` or check covariate overlap.")

  ## ---- Extract weights -----------------------------------------------------
  lambda_hat <- opt$par
  w_raw      <- as.numeric(exp(Z %*% lambda_hat))
  w_norm     <- w_raw / sum(w_raw)   # normalized: sum = 1

  ## ---- Effective sample size -----------------------------------------------
  ess     <- (sum(w_raw))^2 / sum(w_raw^2)
  ess_pct <- 100 * ess / n

  if (verbose) {
    cat("\n[drMAIC] Weight computation complete\n")
    cat(sprintf(
      "  n_original = %d | ESS = %.1f (%.1f%%) | Convergence: %d\n",
      n, ess, ess_pct, opt$convergence
    ))
  }

  ## ---- Balance statistics --------------------------------------------------
  smd_before <- .compute_smd(X, mu_target, rep(1/n, n))
  smd_after  <- .compute_smd(X, mu_target, w_norm)

  ## ---- Return ---------------------------------------------------------------
  out <- structure(
    list(
      weights        = w_norm,
      weights_raw    = w_raw,
      lambda         = lambda_hat,
      ess            = ess,
      ess_pct        = ess_pct,
      n_original     = n,
      convergence    = opt$convergence,
      balance_before = smd_before,
      balance_after  = smd_after,
      match_vars     = match_vars,
      target_moments = mu_target,
      ipd            = ipd
    ),
    class = "maic_weights"
  )

  invisible(out)
}


#' @export
print.maic_weights <- function(x, ...) {
  cat("\n=== MAIC Weights (drMAIC) ===\n")
  cat(sprintf("  Matched variables   : %s\n",
              paste(x$match_vars, collapse = ", ")))
  cat(sprintf("  Original n          : %d\n",  x$n_original))
  cat(sprintf("  Effective sample size (ESS): %.1f (%.1f%%)\n",
              x$ess, x$ess_pct))
  cat(sprintf("  Convergence code    : %d %s\n",
              x$convergence,
              ifelse(x$convergence == 0, "(OK)", "(WARNING: check convergence)")))
  cat("\n  Covariate balance (|SMD|):\n")
  df <- data.frame(
    Variable = names(x$balance_before),
    Before   = round(abs(x$balance_before), 3),
    After    = round(abs(x$balance_after),  3),
    check.names = FALSE
  )
  print(df, row.names = FALSE)
  cat("\n")
  invisible(x)
}

#' @export
summary.maic_weights <- function(object, ...) {
  cat("\n=== MAIC Weight Summary ===\n")
  w <- object$weights_raw
  cat(sprintf("  Min weight    : %.4f\n", min(w)))
  cat(sprintf("  Max weight    : %.4f\n", max(w)))
  cat(sprintf("  Mean weight   : %.4f\n", mean(w)))
  cat(sprintf("  Weight CV     : %.2f%%\n", 100 * sd(w) / mean(w)))
  cat(sprintf("  ESS           : %.1f / %d (%.1f%%)\n",
              object$ess, object$n_original, object$ess_pct))

  if (object$ess_pct < 30)
    cat("  WARNING: ESS < 30% of n. MAIC estimates may be unstable.\n",
        "           Consider reducing match_vars or checking overlap.\n")
  invisible(object)
}


## --------------------------------------------------------------------------
## Internal helper: compute standardised mean difference
## SMD = (weighted_mean_IPD - target_mean) / pooled_SD
## Uses unweighted SD in denominator (as per NICE TSD 18 guidance)
## --------------------------------------------------------------------------
.compute_smd <- function(X, mu_target, w_norm) {
  p       <- ncol(X)
  smd     <- numeric(p)
  names(smd) <- colnames(X)
  for (j in seq_len(p)) {
    x_j      <- X[, j]
    w_mean   <- sum(w_norm * x_j)
    sd_raw   <- sd(x_j)          # unweighted SD per NICE guidance
    smd[j]   <- if (sd_raw > 0) (w_mean - mu_target[j]) / sd_raw else 0
  }
  smd
}
