#' Run base population simulation
#' @export
base_simulation <- function(param) {
  start_time <- Sys.time()
  cat("Start at:", format(start_time,"%Y-%m-%d %H:%M:%S"), "\n")

  REP <- vector("list", param$Rep)
  seeds <- sample(500:5555, param$Rep, replace = TRUE)

  for (r in 1:param$Rep){
    set.seed(seeds[r])
    BPs <- list()
    sSIs <- list()
    CANDs <- list()
    #for (b in seq_along(param$beta)) {
    bp <- generate_base(param = param)
    bp1 <- generate_offspring(basepop=bp, param=param)
    bpsi <- si_base(bp1[[1]], param, beta=0)
    # Random 200 for parents
    bpn <- tidytable::slice_sample(bpsi[[1]], n= param$N, replace=FALSE)
    bpn$Sex <- rep(c(1, 2), each = nrow(bpn)/2)
    bpp <- bp1[[2]][(which(bp1[[2]]$IDU%in%bpn$IDU)),]
    ped <- rbind(bp[[2]],bpp)
    bp <-list(parent=bpn,ped=ped)
    # Saved list for simulate methods
    BPs <- bp
    CANDs <- list(bpsi[[1]],bp1[[2]])
    sSIs  <- bpsi[-1]
    REP[[r]] <- list(bp=BPs,sistat=sSIs,cand=CANDs)
    #}
  }
  finish_time <- Sys.time()
  cat("Finish at:", format(finish_time,"%Y-%m-%d %H:%M:%S"), "\n")
  cat("Processing Time = ", finish_time-start_time, "\n")
  return(REP)
}
