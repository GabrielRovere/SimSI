#' Simulation parameters details
#' @param param List of parameters.
#' @export
show_param <- function(param) {

  desc <- c(
    Ncandidates = "Number of selection candidates",
    N = "Number of selected parents (equal sex proportion)",
    dams = "Number of dams in the factorial",
    sires = "Number of sires in the factorial",
    off = "Offspring per group",

    ntrait = "Number of traits",

    VPo = "Phenotypic variance observed",
    VAo = "Additive (direct) Genetic variance of observed trait",
	pEsi = "Proportion of VPo explained by social interactions",
    VEsi = "Phenotypic variance due to social interactions",
    VEo = "Environmental (direct) variance of the phenotype observed",

    VAp = "Personality Performer genetic variance",
    VEp = "Personality Performer environmental variance",
    VAr = "Personality Receiver genetic variance",
    VEr = "Personality Receiver environmental variance",

    rAop = "Genetic corr: observed-performer",
    rAor = "Genetic corr: observed-receiver",
    rApr = "Genetic corr: performer-receiver",

    rEop = "Env corr: observed-performer",
    rEor = "Env corr: observed-receiver",
    rEpr = "Env corr: performer-receiver",

    beta = "Population mean behavior (COMPETITION, NEUTRAL, COLLABORATIVE)",
    nGen = "Number of generations simulated",
    Rep = "Replicates"
  )

  for (name in names(param)) {
    value <- param[[name]]

    if (is.numeric(value) && length(value) > 1) {
      value <- paste(value, collapse = ", ")
    }

    cat(name, "=", value, "\n")
    if (name %in% names(desc)) {
      cat("->", desc[name], "\n")
    }
    cat("\n")
  }
}
