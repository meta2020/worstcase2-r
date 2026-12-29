## ============================================================================
##
## Full-NMA simulation: 1000 replicates per scenario
##
##   run from the folder nma-simulation/simulations/ after
##   scenarios/set_scenarios.R; one .RData file per scenario in
##   simulation_results/full/K<K>/
##
## ============================================================================

rm(list = ls())
library(foreach)
library(parallel)
library(doSNOW)
library(doRNG)

source("R/wc_nma.R")
source("R/sim_nma_data.R")
source("R/compare_nma.R")
load("simulations/scenarios/set.RData")

re <- 1000 # replicates per scenario
K <- 2000 # Monte Carlo points of the linear program
only <- NULL # e.g. only <- 1:4 to run a subset of the scenarios

grid <- if (is.null(only)) set else set[set$scenario %in% only, ]
folder <- sprintf("simulations/simulation_results/full/K%d/", K)
dir.create(folder, recursive = TRUE, showWarnings = FALSE)

ncores <- detectCores()
cl <- makeCluster(max(1, ncores - 1), "SOCK")
registerDoSNOW(cl)
clusterEvalQ(cl, {
  source("../R/wc_nma.R")
  source("R/sim_nma_data.R")
  source("R/compare_nma.R")
})

t0 <- Sys.time()
set.seed(2026)
for (i in 25:32) {
  sc <- grid[i, ]
  DATA <- foreach(r = seq_len(re), .packages = c("ECOSolveR")) %dorng%
    {
      x <- tryCatch(one_rep(sc, K = K), error = function(e) NULL)
      if (!is.null(x)) {
        x$rep <- r
        x$p_AB <- attr(x, "p_d")[["A:B"]]
        x$p_AC <- attr(x, "p_d")[["A:C"]]
        x$p_BC <- attr(x, "p_d")[["B:C"]]
        x$p_ABC <- attr(x, "p_d")[["A:B:C"]]
      }
      x
    }
  DATA <- do.call(
    rbind,
    lapply(DATA, function(x) {
      if (is.null(x)) {
        return(NULL)
      }
      x[setdiff(
        c(
          "est",
          "se",
          "bias_min",
          "bias_max",
          "adj_L",
          "adj_U",
          "ci_L",
          "ci_U",
          "naive_L",
          "naive_U",
          "status",
          "sec"
        ),
        names(x)
      )] <- NA
      x
    })
  )
  save(DATA, sc, file = sprintf("%sscenario_%02d.RData", folder, sc$scenario))
  cat(sprintf(
    "scenario %2d (%d/%d) done: %.2f h\n",
    sc$scenario,
    i,
    nrow(grid),
    as.numeric(difftime(Sys.time(), t0, units = "hours"))
  ))
}
stopCluster(cl)
