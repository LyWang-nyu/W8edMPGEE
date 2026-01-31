#' Calculate Cluster Weights
#'
#' Internal helper to calculate weights based on the correlation matrix.
#'
#' @param alpha Estimated correlation parameter from Stage 1.
#' @param n_i The size of the \eqn{i}-th cluster.
#' @param structure The correlation structure: \code{"ar1"}, \code{"exchangeable"},
#' or \code{"independence"}.
#'
#' @details
#' The weight for cluster \eqn{i} is calculated as \eqn{w_i = 1 / \sum(R_i)},
#' where \eqn{R_i} is the working correlation matrix for cluster \eqn{i}
#' based on the provided \code{alpha} and structure.
#'
#' @return A numeric weight value for the cluster.
#' @keywords internal
calculate_weights <- function(alpha, n_i, structure) {
  if (n_i == 1) {
    R <- matrix(1, 1, 1)
  } else {
    R <- matrix(0, n_i, n_i)
    if (structure == "exchangeable") {
      R[] <- alpha
      diag(R) <- 1
    } else if (structure == "ar1") {
      for (r in 1:n_i) {
        for (c in 1:n_i) {
          R[r, c] <- alpha^abs(r - c)
        }
      }
    } else {
      # Independence
      R <- diag(n_i)
    }
  }

  sum_R <- sum(R)
  weight <- 1 / sum_R
  return(weight)
}

#' Generate Zcor Vector
#'
#' Internal helper to generate the zcor vector for geepack's fixed correlation structure.
#'
#' @param alpha Estimated correlation parameter from Stage 1.
#' @param n_i The size of the i-th cluster.
#' @param structure The correlation structure: \code{"ar1"} or \code{"exchangeable"}.
#'
#' @details
#' This function creates the working correlation matrix and extracts the lower
#' triangle elements in the order expected by the \code{zcor} argument in
#' \code{\link[geepack]{geeglm}}.
#'
#' @return A numeric vector of lower triangle correlation elements.
#' @keywords internal
generate_zcor <- function(alpha, n_i, structure) {
  if (n_i <= 1) {
    return(numeric(0))
  }

  R <- matrix(0, n_i, n_i)
  if (structure == "exchangeable") {
    R[] <- alpha
    diag(R) <- 1
  } else if (structure == "ar1") {
    for (r in 1:n_i) {
      for (c in 1:n_i) {
        R[r, c] <- alpha^abs(r - c)
      }
    }
  } else {
    R <- diag(n_i)
  }

  # Extract lower triangle elements in the order geepack expects
  return(R[lower.tri(R)])
}
