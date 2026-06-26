#' Run one strategy for one REP replicate and one beta value
#' @export

run_one_scenario <- function(REP, param, strategy = NULL, out_dir = "results") {
  validate_param(param)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

  if (is.null(strategy)) {
    strategy <- c('mass','GR10','GR20','GR50','GR100')
  }

	save_file <- file.path(out_dir, "REP.RData")
	save(REP, file = save_file)

  for (st in strategy) {

    if (st == 'mass') {
      start_time <- Sys.time()
      cat("Running MASS\n")
	  start_time <- Sys.time()
	  cat("Start at:", format(start_time,"%Y-%m-%d %H:%M:%S"), "\n")
		OUTmass <- list()
		  for (r in seq_along(REP)){
			Repbeta <- vector("list", length(param$beta))
			for(b in seq_along(param$beta)){
			  beta <- param$beta[b]
			  CAND <- vector("list", length=param$nGen)
			  sSI <- list()
			  PAR <- list()
			  #Base population
			  bp <- REP[[r]]$bp
			  for (i in 1:param$nGen){
				# Generate new generation
				newx <- generate_offspring(basepop=bp, param=param)
				A <- optiSel::makeA(newx[[2]])
				Rij <- summary(A[newx[[1]]$IDU,newx[[1]]$IDU][upper.tri(A[newx[[1]]$IDU,newx[[1]]$IDU],diag=FALSE)])
				# Scaling Factor for beta
				SF= REP[[r]][[2]][[2]]$SF
				# Genera Social Interactions
				grpsi <- si(newx[[1]], param, beta, SF)
				grpsi[[2]]$Rij <- Rij
				CAND[[i]] <- grpsi[[1]]
				sSI[[i]] <- grpsi[[2]]
				# Selection best 10% phen1New
				parents <- tidytable::slice_max(grpsi[[1]], order_by=phen1New, n=param$N)
				male <- sample(parents$IDU, size = nrow(parents)/2)
				parents$Sex <- ifelse(parents$IDU %in% male, 1, 2)
				#Pedigree of selected individuals
				pedgrp <- newx[[2]][newx[[2]]$IDU %in% parents$IDU, ]
				ped <- rbind(bp[[2]], pedgrp)
				bp <- list(parent = parents, ped = ped)
				#bp <- list(parents, ped)
				PAR[[i]] <- bp
			  }
			  Repbeta[[b]] <- list(cand=CAND,si=sSI,parent=PAR)
			}
			OUTmass[[r]] <- Repbeta
		  }
		  print(Sys.time() - start_time)
		  save_file <- file.path(out_dir, paste0(st,".RData"))
		  save(OUTmass, file = save_file)
		}else if(st == 'GR10'){
			start_time <- Sys.time()
			cat("Running GR10\n")
			cat("Start at:", format(start_time,"%Y-%m-%d %H:%M:%S"), "\n")
			OUTgr10 <- vector("list", length(param$Rep))
			  for (r in seq_along(REP)){
				Repbeta <- vector("list", length(param$beta))
				CANDs <- vector("list", length=length(param$beta))
				sSIs <- vector("list", length=length(param$beta))
				PARs <- vector("list", length=length(param$beta))
				for(b in seq_along(param$beta)){
				  beta <- param$beta[b]
				  CAND <-vector("list", length(param$nGen))
				  PAR <-list()
				  GRP <-list()
				  sSI <-list()
				  # Base population
				  bp <- REP[[r]]$bp
					for (i in 1:param$nGen){
					  #Generate new generation
					  newx <- generate_offspring(basepop=bp, param=param)
					  grp <- split(newx[[1]],newx[[1]]$Group)
					  A <- optiSel::makeA(newx[[2]])
					  Rij <- lapply(1:10, function(x) summary(A[grp[[x]]$IDU,grp[[x]]$IDU][upper.tri(A[grp[[x]]$IDU,grp[[x]]$IDU],diag=FALSE)]))
					  SF= REP[[r]]$sistat[[2]]$SF
					  grpsi <- lapply(grp, function(subgroup) si(subgroup, param, beta, SF))
					  #grpsi has two sublist for group, one with data the other statistics on SI
					  saca1 <- lapply(grpsi, function(x) x[[1]])
					  saca2 <- lapply(grpsi, function(x) x[[2]])
					  for (u in 1:length(saca2)){saca2[[u]]$Rij <- Rij[[u]]}
					  CAND[[i]] <- data.frame(do.call(rbind.data.frame,saca1))
					  # Selection of the best group based on Total Phen1New
					  sumgrp <- sapply(saca1, function(subgroup) sum(subgroup$phen1New))
					  GRP[[i]] <- list(sumgrp,saca2)
					  best_group <- saca1[[which.max(sumgrp)]]
					  sSI[[i]] <-   saca2[[which.max(sumgrp)]]
					  #Select parents
					  parents <- best_group
					  male <- sample(parents$IDU, size = nrow(parents)/2)
					  parents$Sex <- ifelse(parents$IDU %in% male, 1, 2)
					  #Pedigree selected
					  pedgrp <- newx[[2]][which(newx[[2]]$IDU%in%parents$IDU),]
					  ped <- rbind(bp[[2]],pedgrp)
					  bp <- list(parent = parents, ped = ped)
					  #bp <- list(parents,ped)
					  PAR[[i]] <- bp
					}
					Repbeta[[b]] <- list(cand=CAND,si=sSI,parent=PAR,groups=GRP)
				}
				OUTgr10[[r]] <- Repbeta
			 }
			print(Sys.time()-start_time)
			save_file <- file.path(out_dir, paste0(st,".RData"))
			save(OUTgr10,file = save_file)
			}else if(st == 'GR20'){
				start_time <- Sys.time()
				cat("Running GR20\n")
				cat("Start at:", format(start_time,"%Y-%m-%d %H:%M:%S"), "\n")
				OUTgr20 <- vector("list", length(param$Rep))

				param$dams <-  5
				param$sires <- 5
				param$off <- 100

				for (r in seq_along(REP)){
				  Repbeta <- vector("list", length(param$beta))
				  for(b in seq_along(param$beta)){
					beta <- param$beta[b]
					CAND <-vector("list", length(param$nGen))
					PAR <-vector("list", length(param$nGen))
					GRP <-vector("list", length(param$nGen))
					sSI <-vector("list", length(param$nGen))
					# Base population
					bp <- REP[[r]]$bp
					for (g in 1:param$nGen){
					  # Generate new generation
					  newx <- generate_offspring(basepop=bp, param=param)
					  grp <- split(newx[[1]], newx[[1]]$Group)
					  A <- optiSel::makeA(newx[[2]])
					  Rij <- lapply(1:length(unique(newx[[1]]$Group)), function(x) summary(A[grp[[x]]$IDU,grp[[x]]$IDU][upper.tri(A[grp[[x]]$IDU,grp[[x]]$IDU],diag=FALSE)]))
					  SF= REP[[r]]$sistat[[2]]$SF
					  grpsi <- lapply(grp, function(subgroup) si(subgroup, param, beta, SF))
					  # grpsi has two sublist for group, one with data the other statistics on SI
					  saca1 <- lapply(grpsi, function(x) x[[1]])
					  saca2 <- lapply(grpsi, function(x) x[[2]])
					  for (u in 1:length(saca2)){saca2[[u]]$Rij <- Rij[[u]]}
					  CAND[[g]] <- data.frame(do.call(rbind.data.frame,saca1))
					  # SELECTION DECISION
					  sumgrp <- sapply(saca1, function(subgroup) sum(subgroup$phen1New))
					  GRP[[g]] <- list(sumgrp,saca2)
					  elegidos <- sumgrp[order(sumgrp, decreasing=TRUE)][1:(0.10*length(sumgrp))]
					  parents <- saca1[which(sumgrp%in%elegidos)]
					  sSI[[g]] <-   saca2[which(sumgrp%in%elegidos)]
					  # Select parents
					  parents <- data.frame(do.call(rbind.data.frame,parents))
					  male <- sample(parents$IDU, size = nrow(parents)/2)
					  parents$Sex <- ifelse(parents$IDU %in% male, 1, 2)
					  # Pedigree selected
					  pedgrp <- newx[[2]][which(newx[[2]]$IDU%in%parents$IDU),]
					  ped <- rbind(bp[[2]],pedgrp)
					  bp <- list(parent = parents, ped = ped)
					  #bp <- list(parents,ped)
					  PAR[[g]] <- bp
					}
					Repbeta[[b]] <- list(cand=CAND,si=sSI,parent=PAR,groups=GRP)
					}
					OUTgr20[[r]] <- Repbeta
				 }
				print(Sys.time()-start_time)
				save_file <- file.path(out_dir, paste0(st,".RData"))
				save(OUTgr20,file = save_file)
				}else if(st == 'GR50'){
					start_time <- Sys.time()
					cat("Running GR50\n")
					cat("Start at:", format(start_time,"%Y-%m-%d %H:%M:%S"), "\n")
					OUTgr50 <- vector("list", length(param$Rep))

					param$dams <-  2
					param$sires <- 2
					param$off <-  40

					for (r in seq_along(REP)){
					  Repbeta <- vector("list", length(param$beta))
					  for(b in seq_along(param$beta)){
						beta <- param$beta[b]
						CAND <-vector("list", length(param$nGen))
						PAR <-vector("list", length(param$nGen))
						GRP <-vector("list", length(param$nGen))
						sSI <-vector("list", length(param$nGen))
						# Base population
						bp <- REP[[r]]$bp
						for (g in 1:param$nGen){
						  # Generate new generation
						  newx <- generate_offspring(basepop=bp, param=param)
						  grp <- split(newx[[1]], newx[[1]]$Group)
						  A <- optiSel::makeA(newx[[2]])
						  Rij <- lapply(1:length(unique(newx[[1]]$Group)), function(x) summary(A[grp[[x]]$IDU,grp[[x]]$IDU][upper.tri(A[grp[[x]]$IDU,grp[[x]]$IDU],diag=FALSE)]))
						  SF= REP[[r]]$sistat[[2]]$SF
						  grpsi <- lapply(grp, function(subgroup) si(subgroup, param, beta, SF))
						  # grpsi has two sublist for group, one with data the other statistics on SI
						  saca1 <- lapply(grpsi, function(x) x[[1]])
						  saca2 <- lapply(grpsi, function(x) x[[2]])
						  for (u in 1:length(saca2)){saca2[[u]]$Rij <- Rij[[u]]}
						  CAND[[g]] <- data.frame(do.call(rbind.data.frame,saca1))
						  # SELECTION DECISION
						  sumgrp <- sapply(saca1, function(subgroup) sum(subgroup$phen1New))
						  GRP[[g]] <- list(sumgrp,saca2)
						  elegidos <- sumgrp[order(sumgrp, decreasing=TRUE)][1:(0.10*length(sumgrp))]
						  parents <- saca1[which(sumgrp%in%elegidos)]
						  sSI[[g]] <-   saca2[which(sumgrp%in%elegidos)]
						  # Select parents
						  parents <- data.frame(do.call(rbind.data.frame,parents))
						  male <- sample(parents$IDU, size = nrow(parents)/2)
						  parents$Sex <- ifelse(parents$IDU %in% male, 1, 2)
						  # Pedigree selected
						  pedgrp <- newx[[2]][which(newx[[2]]$IDU%in%parents$IDU),]
						  ped <- rbind(bp[[2]],pedgrp)
						  bp <- list(parent = parents, ped = ped)
						  #bp <- list(parents,ped)
						  PAR[[g]] <- bp
						}
						Repbeta[[b]] <- list(cand=CAND,si=sSI,parent=PAR,groups=GRP)
					  }
					OUTgr50[[r]] <- Repbeta
					}
					print(Sys.time()-start_time)
					save_file <- file.path(out_dir, paste0(st,".RData"))
					save(OUTgr50,file = save_file)
				}else if(st == 'GR100'){
					start_time <- Sys.time()
					cat("Running GR100\n")
					cat("Start at:", format(start_time,"%Y-%m-%d %H:%M:%S"), "\n")
					OUTgr100 <- vector("list", length(param$Rep))

					param$dams <-  1
					param$sires <- 1
					param$off <-  20

					for (r in seq_along(REP)){
					  Repbeta <- vector("list", length(param$beta))
					  for(b in seq_along(param$beta)){
						beta <- param$beta[b]
						CAND <-vector("list", length(param$nGen))
						PAR <-vector("list", length(param$nGen))
						GRP <-vector("list", length(param$nGen))
						sSI <-vector("list", length(param$nGen))
						# Base population
						bp <- REP[[r]]$bp
						for (g in 1:param$nGen){
						  # Generate new generation
						  newx <- generate_offspring(basepop=bp, param=param)
						  grp <- split(newx[[1]], newx[[1]]$Group)
						  A <- optiSel::makeA(newx[[2]])
						  Rij <- lapply(1:length(unique(newx[[1]]$Group)), function(x) summary(A[grp[[x]]$IDU,grp[[x]]$IDU][upper.tri(A[grp[[x]]$IDU,grp[[x]]$IDU],diag=FALSE)]))
						  SF= REP[[r]]$sistat[[2]]$SF
						  grpsi <- lapply(grp, function(subgroup) si(subgroup, param, beta, SF))
						  # grpsi has two sublist for group, one with data the other statistics on SI
						  saca1 <- lapply(grpsi, function(x) x[[1]])
						  saca2 <- lapply(grpsi, function(x) x[[2]])
						  for (u in 1:length(saca2)){saca2[[u]]$Rij <- Rij[[u]]}
						  CAND[[g]] <- data.frame(do.call(rbind.data.frame,saca1))
						  # SELECTION DECISION
						  sumgrp <- sapply(saca1, function(subgroup) sum(subgroup$phen1New))
						  GRP[[g]] <- list(sumgrp,saca2)
						  elegidos <- sumgrp[order(sumgrp, decreasing=TRUE)][1:(0.10*length(sumgrp))]
						  parents <- saca1[which(sumgrp%in%elegidos)]
						  sSI[[g]] <-   saca2[which(sumgrp%in%elegidos)]
						  # Select parents
						  parents <- data.frame(do.call(rbind.data.frame,parents))
						  male <- sample(parents$IDU, size = nrow(parents)/2)
						  parents$Sex <- ifelse(parents$IDU %in% male, 1, 2)
						  # Pedigree selected
						  pedgrp <- newx[[2]][which(newx[[2]]$IDU%in%parents$IDU),]
						  ped <- rbind(bp[[2]],pedgrp)
						  bp <- list(parent = parents, ped = ped)
						  #bp <- list(parents,ped)
						  PAR[[g]] <- bp
						}
						Repbeta[[b]] <- list(cand=CAND,si=sSI,parent=PAR,groups=GRP)
					  }
					OUTgr100[[r]] <- Repbeta
					}
					print(Sys.time()-start_time)
					save_file <- file.path(out_dir, paste0(st,".RData"))
					save(OUTgr100,file=save_file)
				   }
		}
}
