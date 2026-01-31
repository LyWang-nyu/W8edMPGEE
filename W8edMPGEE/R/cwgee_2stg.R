#' Two-Stage Cluster Weighted GEE
#'
#' Fits a two-stage weighted Generalized Estimating Equation (GEE) to account for
#' informative cluster sizes. This method is particularly useful when the
#' outcome and the number of observations within a cluster are correlated.
#'
#' @param formula A \code{formula} object representing the model to be fitted.
#' @param data A data frame in "long" format containing the variables in the model.
#' @param id A character string naming the column in \code{data} that identifies
#' clusters, or a vector of the same length as the number of rows in \code{data}.
#' @param family A \code{family} object (e.g., \code{poisson()}, \code{gaussian()})
#' describing the error distribution and link function.
#' @param corstr A character string specifying the correlation structure.
#' 	Options include \code{"independence"} (default), \code{"exchangeable"}, or \code{"ar1"}.
#' @param ... Additional arguments passed to \code{\link[geepack]{geeglm}}.
#'
#' @details
#' The estimation process follows two main stages:
#' \enumerate{
#'   \item \strong{Alpha Estimation}: An unweighted GEE is fitted to estimate
#'         the correlation parameter (\eqn{\alpha}).
#'   \item \strong{Weighted Fit}: Inverse cluster-size weights are calculated
#'         using the estimated \eqn{\alpha}. These weights are applied in a
#'         final GEE fit to ensure consistency even when the cluster size is informative.
#' }
#'
#' For non-independence structures, the function uses a "fixed" correlation
#' structure in the second stage, where the correlation matrix is pre-calculated
#' based on the first-stage \eqn{\alpha}.
#'
#' @return An object of class \code{"cwgee_2stg"} containing:
#' \item{fit}{The final \code{geeglm} object.}
#' \item{alpha}{The estimated correlation parameter from Stage 1.}
#' \item{corstr}{The specified correlation structure.}
#' \item{weights}{The vector of weights applied to each observation.}
#' \item{converged}{Logical indicating if both stages converged.}
#' \item{formula}{The formula used for fitting.}
#' \item{family}{The family object used.}
#'
#' @examples
#' \dontrun{
#' library(geepack)
#' # Simulate some data with informative cluster size
#' set.seed(123)
#' n_clusters <- 50
#' clusters <- 1:n_clusters
#' cluster_sizes <- rpois(n_clusters, lambda = 5) + 1
#' id <- rep(clusters, times = cluster_sizes)
#' x <- rnorm(length(id))
#' y <- rpois(length(id), lambda = exp(0.5 + 0.3 * x))
#' data <- data.frame(id = id, x = x, y = y)
#'
#' # Fit the model
#' fit <- cwgee_2stg(y ~ x, data = data, id = "id", family = poisson())
#' summary(fit)
#' }
#'
#' @export
#' @importFrom geepack geeglm geese.control
#' @importFrom stats coef summary.glm as.formula printCoefmat vcov
cwgee_2stg <- function(formula, data, id, family = poisson(link = "log"), corstr = "independence", ...) {
  # 1. Validation & Setup
  # Standardize ID column
  if (is.character(id) && length(id) == 1) {
    if (!(id %in% names(data))) stop(paste("Column", id, "not found in data."))
    cluster_id_vec <- data[[id]]
  } else {
    cluster_id_vec <- id
  }

  # Ensure data is clean
  vars <- all.vars(formula)
  missing_vars <- vars[!(vars %in% names(data))]
  if (length(missing_vars) > 0) {
    stop(paste("Variables not found in data:", paste(missing_vars, collapse = ", ")))
  }

  if (any(is.na(data[, vars]))) {
    stop("Data contains missing values in formula variables.")
  }
  if (length(cluster_id_vec) != nrow(data)) {
    stop("ID vector length does not match data frame rows.")
  }
  if (any(is.na(cluster_id_vec))) {
    stop("Cluster ID vector contains missing values.")
  }

  # Add ID to a local copy of data to ensure geeglm can find it
  internal_data <- data
  internal_data$.ID <- cluster_id_vec

  # 2. Stage 1: Preliminary Fit to estimate Alpha
  fit1 <- tryCatch(
    {
      geepack::geeglm(formula,
        family = family, data = internal_data, id = .ID,
        corstr = corstr, control = geepack::geese.control(maxit = 50), ...
      )
    },
    error = function(e) {
      message("Stage 1 Error: ", conditionMessage(e))
      return(NULL)
    }
  )

  if (is.null(fit1)) {
    warning("Stage 1 fit (Alpha estimation) failed to converge.")
    return(structure(list(converged = FALSE), class = "cwgee_2stg"))
  }

  alpha_est <- 0
  if (corstr != "independence") {
    alpha_est <- fit1$geese$alpha
    if (length(alpha_est) > 1) alpha_est <- alpha_est[1]

    if (is.na(alpha_est) || abs(alpha_est) >= 1) {
      warning(paste("Invalid alpha estimated in Stage 1:", alpha_est))
    }
  }

  # 3. Stage 2 & 3: Weight and Zcor Calculation
  unique_ids <- unique(cluster_id_vec)
  weights_vec <- numeric(nrow(data))
  zcor_vec <- numeric(0)

  n_i_map <- as.list(table(cluster_id_vec))

  for (cid in unique_ids) {
    cid_char <- as.character(cid)
    n_i <- n_i_map[[cid_char]]

    # Calculate Weight
    w_i <- calculate_weights(alpha_est, n_i, corstr)
    weights_vec[cluster_id_vec == cid] <- w_i

    # Generate Zcor
    if (corstr != "independence") {
      z_i <- generate_zcor(alpha_est, n_i, corstr)
      zcor_vec <- c(zcor_vec, z_i)
    }
  }

  # 4. Stage 4: Final Weighted Fit
  # Add weights to internal_data
  internal_data$.weights <- weights_vec

  setTimeLimit(elapsed = 60, transient = TRUE)

  fit_final <- tryCatch({
    if (corstr == "independence") {
      geepack::geeglm(formula,
        family = family, data = internal_data, id = .ID,
        weights = .weights, corstr = "independence",
        control = geepack::geese.control(maxit = 50), ...
      )
    } else {
      geepack::geeglm(formula,
        family = family, data = internal_data, id = .ID,
        weights = .weights, corstr = "fixed", zcor = zcor_vec,
        control = geepack::geese.control(maxit = 50), ...
      )
    }
  }, error = function(e) {
    message("Stage 4 Error: ", conditionMessage(e))
    return(NULL)
  }, finally = {
    setTimeLimit(cpu = Inf, elapsed = Inf, transient = FALSE)
  })

  if (is.null(fit_final)) {
    return(structure(list(converged = FALSE, alpha = alpha_est), class = "cwgee_2stg"))
  }

  # 5. Result Construction
  res <- list(
    fit = fit_final,
    alpha = alpha_est,
    corstr = corstr,
    weights = weights_vec,
    converged = TRUE,
    formula = formula,
    family = family
  )
  class(res) <- "cwgee_2stg"
  return(res)
}

#' @export
print.cwgee_2stg <- function(x, ...) {
  cat("\nTwo-Stage Cluster Weighted GEE (W8edMPGEE)\n")
  cat("Formula: ", paste(deparse(x$formula), collapse = "\n"), "\n")
  if (!x$converged) {
    cat("Model failed to converge.\n")
    return(invisible(x))
  }
  cat("\nCoefficients:\n")
  print(coef(x$fit))
  cat("\n")
  invisible(x)
}

#' @export
summary.cwgee_2stg <- function(object, ...) {
  if (!object$converged) {
    cat("Model failed to converge.\n")
    return(NULL)
  }

  summ <- summary(object$fit)
  coefs <- summ$coefficients

  # Calculate 95% Wald CI
  ci_lower <- coefs[, 1] - 1.96 * coefs[, 2]
  ci_upper <- coefs[, 1] + 1.96 * coefs[, 2]

  # Reorder table for better printing: Est, SE, LCI, UCI, Wald, p
  # coefs has: Estimate, Std.err, Wald, Pr(>|W|)
  res_table <- data.frame(
    Estimate = coefs[, 1],
    Std.err = coefs[, 2],
    Lower_CI = ci_lower,
    Upper_CI = ci_upper,
    Wald = coefs[, 3],
    "Pr(>|W|)" = coefs[, 4],
    check.names = FALSE
  )

  res <- list(
    coefficients = as.matrix(res_table),
    alpha = object$alpha,
    corstr = object$corstr,
    converged = object$converged
  )
  class(res) <- "summary.cwgee_2stg"
  return(res)
}

#' @export
print.summary.cwgee_2stg <- function(x, ...) {
  cat("\nTwo-Stage Cluster Weighted GEE Summary\n")
  cat("Correlation Structure: ", x$corstr, "\n")
  cat("Estimated Alpha (Stage 1): ", x$alpha, "\n\n")

  cat("Coefficients:\n")
  # P-value is in the 6th column
  printCoefmat(x$coefficients, P.values = TRUE, has.Pvalue = TRUE)
  cat("\n")
}

#' @export
coef.summary.cwgee_2stg <- function(object, ...) {
  object$coefficients
}

#' @export
as.matrix.summary.cwgee_2stg <- function(x, ...) {
  x$coefficients
}

#' @export
coef.cwgee_2stg <- function(object, ...) {
  coef(object$fit)
}

#' @export
vcov.cwgee_2stg <- function(object, ...) {
  vcov(object$fit)
}
