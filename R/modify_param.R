#' Modify default parameters details
#' @export
modify_param <- function(param, ...) {

  updates <- list(...)

  for (name in names(updates)) {
    if (!name %in% names(param)) {
      stop(paste("Unknown parameter:", name))
    }
    param[[name]] <- updates[[name]]
  }

  # recompute dependent values
  param$VEsi <- param$VPo * param$pEsi
  param$VEo <- param$VPo - param$VAo - param$VEsi

  param$covAop <- param$rAop * sqrt(param$VAo * param$VAp)
  param$covAor <- param$rAor * sqrt(param$VAo * param$VAr)
  param$covApr <- param$rApr * sqrt(param$VAp * param$VAr)

  param$covEop <- param$rEop * sqrt(param$VEo * param$VEp)
  param$covEor <- param$rEor * sqrt(param$VEo * param$VEr)
  param$covEpr <- param$rEpr * sqrt(param$VEp * param$VEr)

  param$G <- matrix(c(
    param$VAo, param$covAop, param$covAor,
    param$covAop, param$VAp, param$covApr,
    param$covAor, param$covApr, param$VAr
  ), ncol = param$ntrait, byrow = TRUE)

  param$E <- matrix(c(
    param$VEo, param$covEop, param$covEor,
    param$covEop, param$VEp, param$covEpr,
    param$covEor, param$covEpr, param$VEr
  ), ncol = param$ntrait, byrow = TRUE)

  return(param)
}
