#' Default simulation parameters
#' @return A list of default parameters
#' @export

default_param <- function() {

  param <- list()

  param$Ncandidates <- 2000
  param$N <- 200
  param$dams <- 10
  param$sires <- 10
  param$off <- 200

  param$ntrait <- 3   # 1=Observed, 2=Performer, 3=Receiver

  param$VPo <- 3
  param$VAo <- 1
  param$pEsi <- 0.10
  param$VEsi <- param$VPo * param$pEsi
  param$VEo  <- param$VPo - param$VAo - param$VEsi

  param$VAp <- 1
  param$VEp <- 2
  param$VAr <- 1
  param$VEr <- 2

  param$rAop <- 0
  param$rAor <- 0
  param$rApr <- 0

  param$rEop <- 0
  param$rEor <- 0
  param$rEpr <- 0

  # covariances
  param$covAop <- param$rAop * sqrt(param$VAo * param$VAp)
  param$covAor <- param$rAor * sqrt(param$VAo * param$VAr)
  param$covApr <- param$rApr * sqrt(param$VAp * param$VAr)

  param$covEop <- param$rEop * sqrt(param$VEo * param$VEp)
  param$covEor <- param$rEor * sqrt(param$VEo * param$VEr)
  param$covEpr <- param$rEpr * sqrt(param$VEp * param$VEr)

  # matrices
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

  param$beta <- c(-0.5, 0, 0.5)
  param$nGen  <- 11
  param$Rep   <- 50

  param
}
