#' Generate functions
#' @export

# Generate base population
	generate_base <- function(param) {

	  basepop <- data.frame(
		Gen = 0,
		Group = 0,
		IDU = paste0("G0_", formatC(1:param$N, width = 5, flag = "0")),
		Sire = 0,
		Dam = 0,
		Sex = rep(c(1, 2), each = param$N / 2)
	  )

	  basepop <- cbind(basepop, matrix(0, ncol = 13, nrow = param$N))

	  colnames(basepop)[7:19] <- c(
		"Inbr","BV1","BVP","BVR",
		"MS1","MSP","MSR",
		"E1","EP","ER",
		"phen1","phenP","phenR"
	  )

		# Pedigree
	  ped <- basepop[, c("IDU", "Sire", "Dam", "Gen")]
		# Inbreeding
	  inb <- optiSel::pedInbreeding(ped)
	  basepop$Inbr <- inb$Inbr[match(basepop$IDU, inb$Indiv)]
		# Breeding Value - Direct additive genetic effect
	  basepop[,c("BV1","BVP","BVR")] <- MASS::mvrnorm(nrow(basepop),
													 mu = rep(0,param$ntrait),
													 Sigma = param$G)
		# Temporary Environment
	  basepop[,c("E1","EP","ER")] <- MASS::mvrnorm(nrow(basepop),
													 mu = rep(0,param$ntrait),
													 Sigma = param$E)
		# Phenotypes
	  basepop$phen1 <- basepop$BV1 + basepop$E1
	  basepop$phenP <- basepop$BVP + basepop$EP
	  basepop$phenR <- basepop$BVR + basepop$ER

	  bp <- list(parent = basepop, ped = ped)
	}

# Generate offspring
	generate_offspring <- function(basepop, param) {

	  bp <- basepop$parent

	  # Random groups of sires and dams
	  sex1 <- bp[bp$Sex==1,'IDU']
	  sex2 <- bp[bp$Sex==2,'IDU']

	  sires_list <- split(sample(sex1),1:(NROW(sex1)/param$sires))
	  dams_list <- split(sample(sex2),1:(NROW(sex2)/param$dams))

	  # random permutation
	  perm <- sample(seq_along(sires_list))

	  n_full_sib <- param$off/param$dams/param$sires

	  make_offspring <- function(dams, sires, group_id, n_per_cross = n_full_sib) {
		crosses <- expand.grid(Dam = dams, Sire = sires, stringsAsFactors = FALSE)
		offspring <- crosses[rep(1:nrow(crosses), each = n_per_cross), ]
		offspring$offspring_id <- paste0(group_id, "_", formatC(seq(1,nrow(offspring),1), width=5,flag="0"))
		offspring$Group <- group_id
		return(offspring)
	  }

	  offspring <- do.call(rbind,
						   lapply(seq_along(dams_list), function(i) {
							 Dams  <- dams_list[[i]]
							 Sires <- sires_list[[perm[i]]]  # randomly matched group
							 make_offspring(Dams, Sires, group_id = i)
						   }))

	  # New population

	  offspring$Gen <- rep(unique(bp$Gen+1),nrow(offspring))
	  offspring$IDU <- paste0("G",offspring$Gen,"_",offspring$offspring_id)
	  offspring$Sex <- 0

	  offspring <- sqldf::sqldf('select a.*, b.Inbr as sInbr,b.BV1 as sbv1, b.BVP as sbvp,b.BVR as sbvr from offspring a, bp b where a.Sire==b.IDU')
	  offspring <- sqldf::sqldf('select a.*, b.Inbr as dInbr,b.BV1 as dbv1, b.BVP as dbvp,b.BVR as dbvr from offspring a, bp b where a.Dam==b.IDU')

	  # Parent average
	  offspring$PA1 <- 0.5*(offspring$dbv1+offspring$sbv1)
	  offspring$PAP <- 0.5*(offspring$dbvp+offspring$sbvp)
	  offspring$PAR <- 0.5*(offspring$dbvr+offspring$sbvr)
	  # Parent average inbreeding
	  offspring$PAInbr <- 0.5*(offspring$dInbr+offspring$sInbr)

	  # Mendelian Sampling
	  sMN <- function(i) MASS::mvrnorm(n=1, mu = rep(0, ncol(param$G)),
									   Sigma = 0.5*((1-offspring[i,"PAInbr"])*param$G))

	  ms <- matrix(nrow=nrow(offspring),ncol=ncol(param$G))
	  for (i in 1:nrow(offspring)){ms[i,] <-sMN(i) }

	  offspring$MS1 <- ms[,1]
	  offspring$MSP <- ms[,2]
	  offspring$MSR <- ms[,3]

	  # Breeding values
	  offspring$BV1 <- offspring$PA1+offspring$MS1
	  offspring$BVP <- offspring$PAP+offspring$MSP
	  offspring$BVR <- offspring$PAR+offspring$MSR

	  # Temporary Environment
	  offspring[,c("E1","EP","ER")] <- MASS::mvrnorm(n=nrow(offspring),
													 mu=rep(0, ncol(param$E)),
													 Sigma=param$E)
	  # Phenotype
	  offspring$phen1 <- offspring$BV1+offspring$E1
	  offspring$phenP <- offspring$BVP+offspring$EP
	  offspring$phenR <- offspring$BVR+offspring$ER

	  # Inbreeding
	  ped <- basepop$ped
	  pedi <- rbind(ped,offspring[,c("IDU","Sire","Dam", "Gen")])
	  ped1 <- optiSel::prePed(pedi)
	  inb <- optiSel::pedInbreeding(ped1)
	  offspring <- dplyr::left_join(offspring,inb, by=c('IDU'='Indiv'))  # $Inbr[match(inb$Indiv,offspring$IDU)]

	  list(cand=offspring[,c("Gen","Group","IDU","Sire","Dam","Sex","Inbr","BV1","BVP","BVR","MS1",'MSP',"MSR","E1","EP","ER",
						"phen1","phenP","phenR")],ped=pedi)
}

# Generate Social Interactions Base Population
si_base <- function(grp, param, beta) {

  # Probability of social Interactions

  # phen_i - phen_j
	deltap1 <- matrix(grp$phen1,nrow(grp),nrow(grp))-
			   matrix(grp$phen1,nrow(grp),nrow(grp),byrow = TRUE)

  # (Performer_i + Receiver_j) * (phen_i - phen_j)
	New1 <- (matrix(grp$phenP,nrow(grp),nrow(grp))+
			 matrix(grp$phenR,nrow(grp),nrow(grp),byrow = TRUE)) *deltap1

  # (Receiver_i + Performer_j) * (phen_j - phen_i)
	New2 <- (matrix(grp$phenR,nrow(grp),nrow(grp))+
			 matrix(grp$phenP,nrow(grp),nrow(grp),byrow = TRUE)) *t(deltap1)

	Pij1 <- logit(New1)
	Pij2 <- logit(New2)
	PIJNew <- 0.5*Pij1 + 0.5*Pij2

  # Random coordinates for each individual
  grp$coord1 <- runif(nrow(grp))
  grp$coord2 <- runif(nrow(grp))
  grp$coord3 <- runif(nrow(grp))

  # Distance matrix and scaled to the maximum distance
  DIST <- as.matrix(dist(grp[, c('coord1', 'coord2', 'coord3')]))
  DISTs <- DIST / max(DIST)
  # Scaled to same density
  DISTss <- DISTs*(nrow(grp)/param$Ncandidates)

  # Weighted pij by distance
  pijd <- PIJNew*(1-DISTss)
  pijnum <- pijd[upper.tri(pijd, diag=FALSE)]
  pijds <- data.frame(pijd=pijnum)

  # Which interaction actually happens
  pijds$Inter <- ifelse(pijds$pijd==0,0,as.numeric(runif(nrow(pijds)) <= pijds$pijd))

  # Re-make matrix to calculate result of the social interaction
  intres <- matrix(0,nrow(grp),nrow(grp))
  intres[upper.tri(intres, diag=FALSE)] <- pijds$Inter
  intres[lower.tri(intres)] <- t(intres)[lower.tri(intres,diag=FALSE)]

  # Sum of Performer_i + Receiver_j to calculate b_ij
  SumLat <- (matrix(grp$phenP,nrow(grp),nrow(grp))+
			 matrix(grp$phenR,nrow(grp),nrow(grp),byrow=TRUE))

  # Population parameter
  b0 = beta

  # Parameter for specific interaction
  bij <- b0 + SumLat

  # Delta phen1_j - phen1_i z
  IndEff <- bij*t(deltap1) # Individual effect of an interaction
  Interactions <- intres*IndEff
  grp$interSum <- rowSums(Interactions)

  # Correction factor
  SF <- sqrt(param$VEsi)/sd(grp$interSum)

  grp$interSumC <- grp$interSum*SF

  grp$phen1New <- grp$phen1+grp$interSumC

  #  Summary SI information

	# Number of interactions
		s <- as.matrix(summary(rowSums(intres)))
	# bij
		sbij <- as.matrix(summary(bij[upper.tri(bij,diag=FALSE)]))
	# phen1 differences
		sDelta <- as.matrix(summary(t(deltap1)[upper.tri(t(deltap1),diag=FALSE)]))
	# Individual SI
		sSI <- as.matrix(summary(IndEff[upper.tri(IndEff,diag=FALSE)]))
		sRSI <- as.matrix(summary(Interactions[upper.tri(Interactions,diag=FALSE)]))
	# Individuals without SI
		sinInt <- NROW(which(rowSums(intres)==0))

    si_stats <- data.frame(NSI=round(s[,1],4),
						   bij=round(sbij[,1],4),
						   Difp1=round(sDelta[,1],4),
						   SI=round(sSI[,1],4),
						   sinSI=rep(sinInt,6))

	si_param <- data.frame(ParamV=param$VEsi,
						   SdInter=sd(grp$interSum),
						   SF=SF)

  list(grp,si_stats,si_param)
}

# Genera Social Interactions in Offspring
si <- function(grp, param, beta, SF) {

	deltap1 <- matrix(grp$phen1,nrow(grp),nrow(grp))-
			   matrix(grp$phen1,nrow(grp),nrow(grp),byrow = TRUE)

	New1 <- (matrix(grp$phenP,nrow(grp),nrow(grp))+
			 matrix(grp$phenR,nrow(grp),nrow(grp),byrow = TRUE)) *deltap1

	New2 <- (matrix(grp$phenR,nrow(grp),nrow(grp))+
			 matrix(grp$phenP,nrow(grp),nrow(grp),byrow = TRUE)) *t(deltap1)
	Pij1 <- logit(New1)
	Pij2 <- logit(New2)
	PIJNew <- 0.5*Pij1 + 0.5*Pij2

	# Generate random coordinates for each individual
	 grp$coord1 <- runif(nrow(grp))
	 grp$coord2 <- runif(nrow(grp))
	 grp$coord3 <- runif(nrow(grp))

	# Calculate distance matrix and scale it to the maximum distance
	 DIST <- as.matrix(dist(grp[, c('coord1', 'coord2', 'coord3')]))
	 DISTs <- DIST / max(DIST)
	 DISTss <- DISTs*(nrow(grp)/param$Ncandidates)
	#  Weight pij by distance
	 pijd <- PIJNew*(1-DISTss)
	 pijnum <- pijd[upper.tri(pijd, diag=FALSE)]
	 pijds <- data.frame(pijd=pijnum)
	# Define which interactions actually happen
	 pijds$Inter <- ifelse(pijds$pijd==0,0,as.numeric(runif(nrow(pijds)) <= pijds$pijd))
	# Re-make matrix for calculate the effect of the SI
	 intres <- matrix(0,nrow(grp),nrow(grp))
	 intres[upper.tri(intres, diag=FALSE)] <- pijds$Inter
	 intres[lower.tri(intres)] <- t(intres)[lower.tri(intres,diag=FALSE)]
	# Sum of Performer - Receiver to calculate b_ij
	 SumLat <- (matrix(grp$phenP,nrow(grp),nrow(grp))+
				matrix(grp$phenR,nrow(grp),nrow(grp),byrow=TRUE))
	# Population parameter
	  b0 = beta
	# Parameter for specific interaction
	  bij <- b0 + SumLat
	# Delta phen1_j - phen1_i
	  IndEff <- bij*t(deltap1)
	  Interactions <- intres*IndEff
	  grp$interSum <- rowSums(Interactions)
	  grp$interSumC <- grp$interSum*SF
	  grp$phen1New <- grp$phen1+grp$interSumC
	# Correction factor
	  SF_new <- sqrt(param$VEsi)/sd(grp$interSum)
	#  Summary SI information
	  # Summary of number of interactions
	  s <- as.matrix(summary(rowSums(intres)))
	  # Summary of the bij
	  sbij <- as.matrix(summary(bij[upper.tri(bij,diag=FALSE)]))
	  # Summary of phen1 differences
	  sDelta <- as.matrix(summary(t(deltap1)[upper.tri(t(deltap1),diag=FALSE)]))
	  # Summary of individual SI
	  sSI <- as.matrix(summary(IndEff[upper.tri(IndEff,diag=FALSE)]))
	  # Summary of individual SI
	  sRSI <- as.matrix(summary(Interactions[upper.tri(Interactions,diag=FALSE)]))
	  # number of individuals without SI
	  sinInt <- NROW(which(rowSums(intres)==0))

	  si_stats <- data.frame(NSI=round(s[,1],4), bij=round(sbij[,1],4),
							 Difp1=round(sDelta[,1],4),SI=round(sSI[,1],4),
							 sinSI=rep(sinInt,6),SF=SF_new)
	  list(grp,si_stats)
}

# LOGIT function: a function to calculate logit or inverse
logit <- function(x,inv=TRUE){
  if(inv==TRUE){lx <- exp(x)/(1+exp(x))}
  else{lx <- log(x)-log(1-x)}
  return(lx)
}

#' Function to save the modified parameter file
#' @export
save_param <- function(param, file = "parameters_new.rds") {
  saveRDS(param, file)
  cat("Saved in:", normalizePath(file), "\n")
}

#' Function to upload the modified parameter file
#' @export
load_param <- function(file = "parameters_new.rds") {
  readRDS(file)
}
