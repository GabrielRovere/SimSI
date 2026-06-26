#' Collect results
#' @export

collect_results <- function(out_dir, REP, Traits = NULL) {

  if (is.null(Traits)) {
    Traits <- c("Inbr","BV1","BVP","BVR","MS1","MSP","MSR",
                "E1","EP","ER","phen1","phenP","phenR",
                "interSum","interSumC","phen1New")
  }

  # ---- Load all RData files
  files <- list.files(path = out_dir, pattern = "\\.RData$", full.names = TRUE)
  Names <- tools::file_path_sans_ext(basename(files))

  temp <- new.env()

  all_data <- lapply(files, function(file) {
    load(file, envir = temp)
    obj <- get(ls(temp)[1], envir = temp)
    rm(list = ls(temp), envir = temp)
    obj
  })

  names(all_data) <- Names


  # ---- Base population summary
  mB <- list()
  vB <- list()

  REP<-all_data[['REP']]

  for (r in seq_along(REP)) {

    df <- as.data.frame(REP[[r]][[3]][[1]])

    means <- colMeans(df[, Traits, drop = FALSE], na.rm = TRUE)
    vars  <- apply(df[, Traits, drop = FALSE], 2, var, na.rm = TRUE)

    mB[[r]] <- data.frame(
      t(means),
      sphen1 = sum(df$phen1, na.rm = TRUE),
      sphen1New = sum(df$phen1New, na.rm = TRUE),
      Rep = r, Method = "BP", Beta = 2, Gen = 0
    )

    vB[[r]] <- data.frame(
      t(vars),
      Rep = r, Method = "BP", Beta = 2, Gen = 0
    )
  }

  mB <- do.call(rbind, mB)
  vB <- do.call(rbind, vB)

  names(mB)[!(names(mB) %in% c("Rep","Method","Beta","Gen","sphen1","sphen1New"))] <-
    paste0("m", names(mB)[!(names(mB) %in% c("Rep","Method","Beta","Gen","sphen1","sphen1New"))])

  names(vB)[!(names(vB) %in% c("Rep","Method","Beta","Gen"))] <-
    paste0("v", names(vB)[!(names(vB) %in% c("Rep","Method","Beta","Gen"))])

  BPmv <- dplyr::left_join(mB, vB, by = c("Rep","Method","Beta","Gen"))


  # ---- Methods summary
  MET_list <- list()
  idx <- 1

  for (m in seq_along(all_data[names(all_data) != "REP"])) {

    M <- all_data[[m]]

    # Loop through repetitions
    for (r in seq_along(M)) {

      # Base population means for repetition r
      mBP <- BPmv[BPmv$Rep == r,
                  c(paste0("m", Traits), "sphen1", "sphen1New"),
                  drop = FALSE]

      R <- M[[r]]

      # Loop through beta
      for (b in seq_along(R)) {

        B <- R[[b]]

        # Loop through generations
        for (g in seq_along(B[["cand"]])) {

          df <- as.data.frame(B[["cand"]][[g]])

          # Means
          means <- colMeans(df[, Traits, drop = FALSE], na.rm = TRUE)
          names(means) <- paste0("m", names(means))

          sphen1 <- sum(df$phen1, na.rm = TRUE)
          sphen1New <- sum(df$phen1New, na.rm = TRUE)

          means <- c(means, sphen1 = sphen1, sphen1New = sphen1New)

          # Subtract BP means by matching names
          bp_vals <- unlist(mBP[1, names(means), drop = FALSE])
          means <- means - bp_vals

          # Variances
          variance <- apply(df[, Traits, drop = FALSE], 2, var, na.rm = TRUE)
          names(variance) <- paste0("v", names(variance))

          # Final row
          MET_list[[idx]] <- data.frame(
            as.list(c(means, variance)),
            Rep = as.numeric(r),
            Method = as.character(names(all_data)[m]),
            Beta = as.numeric(b),
            Gen = as.numeric(g)
          )

          idx <- idx + 1
        }
      }
    }
  }


  METmv <- data.table::rbindlist(MET_list, fill = TRUE)
  METmv <- as.data.frame(METmv)

  return(list(
    BP = BPmv,
    MET = METmv
  ))
}
