#' Validate key constraints before running simulation
#' @keywords internal

validate_param <- function(param, tol = 1e-8) {

  # (1) Variance identity check: genetic + social + environmental = phenotypic
  lhs <- param$VPo
  rhs <- param$VAo + param$VEsi + param$VEo
  if (abs(lhs - rhs) > tol) {
    stop(sprintf("Variance check failed: VPo=%.6f but VAo+VEsi+VEo=%.6f", lhs, rhs))
  }

  # (2) Positive definite checks for G and E
  if (!is_pos_def(param$G)) stop("G is not positive definite.")
  if (!is_pos_def(param$E)) stop("E is not positive definite.")

  invisible(TRUE)
}

#' @keywords internal
is_pos_def <- function(M, tol = 1e-10) {
  if (!is.matrix(M) || nrow(M) != ncol(M)) return(FALSE)
  if (max(abs(M - t(M))) > 1e-8) return(FALSE)  # symmetry
  ev <- eigen(M, symmetric = TRUE, only.values = TRUE)$values
  all(ev > tol)
}
