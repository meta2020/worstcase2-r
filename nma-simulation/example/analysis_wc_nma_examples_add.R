# =====================================================================
#
#  Worst-case bounds for publication bias in NMA: the three examples
#  (nma-v2.tex, Section 5 and Supplementary Section S7) -- ALL IN ONE
#
#  Combines analysis_wc_nma_examples.R and analysis_wc_nma_examples_simple.R.
#  Scenarios for the marginal publication probabilities p_d:
#    - common p = 1, 0.9, ..., 0.1 for all designs
#    - one design lowered (p_d = 0.8, 0.6, 0.4, 0.2), the others fixed at 1
#    - known p_d (Examples 2 and 3: proportions of published studies)
#
#    Example 1  full NMA, antiplatelet therapies (A, B, C; 3-arm studies)
#    Example 2  pairwise NMA, Cipriani et al. (A placebo, B paroxetine,
#               C fluoxetine); publication rates known from unpublished trials
#    Example 3  star-shaped NMA, Turner et al.; designs A:G and A:I;
#               publication rates known
#
#  Parts
#    0. settings and helpers
#    1. analyses (worst-case bounds, Copas-Jackson comparison, flows)
#    2. tables  (LaTeX: common p, one design lowered; summaries)
#    3. plots   (bounds against a common p; network plot)
#  Parts 2 and 3 only need part 0 and the objects of part 1, so after one
#  run they can be rerun alone: run part 0, then
#  load(file.path(out_dir, "wcb-examples.RData")).
#
#  Method: Monte Carlo approximation of the bias, reparameterisation
#  r = p_ik / p_i, w = 1 / p_i, constraint (C3#) -> linear program per
#  design (global optimum), see R/wc_nma.R.
#
#  Folder layout (relative to nma-simulation/):
#    example/               raw example data (eg1-antiplatlet.csv,
#                           eg2-cipriani.csv, eg3-turner.csv)
#    R/wc_nma.R             worst-case bound functions
#    R/wc_cjh.R             Copas-Jackson bound for a univariate meta-analysis
#    example/results-all/   output tables, figures and RData (created)
#
#  Run with nma-simulation/ as the working directory, e.g.
#    setwd("C:/Users/zhouy/Documents/001WCB/worstcase2-codes/nma-simulation")
#  Run time: about 10 minutes with K = 2000.
# =====================================================================

rm(list = ls())
suppressPackageStartupMessages({
  library(meta)
  library(netmeta)
  library(ggplot2)
  library(kableExtra)
})

# =====================================================================
# PART 0. Settings and helpers
# =====================================================================

# ---------------------------------------------------------------------
# Settings
# ---------------------------------------------------------------------
out_dir <- "example/results-all"
dir.create(out_dir, showWarnings = FALSE)
data_dir <- "example/"
source("R/wc_nma.R")
source("R/wc_cjh.R")


K <- 2000 # Monte Carlo points (Sobol, symmetrised)
p_common <- seq(1, 0.1, by = -0.1) # common p for all designs
p_single <- seq(0.8, 0.2, by = -0.2) # one design at a time, others = 1
p_report <- 0.6 # common p used for the summary tables
save_plots <- TRUE # FALSE: only show the plots, do not save the .eps files
do_ci <- TRUE # simple CI: bias-adjusted bounds -/+ z * SE (dashed in plots)
seed <- 2026


# helper: run one example and collect the results
run_wc <- function(net, comparisons, labels, scenarios, ...) {
  res <- wc_nma(
    net,
    comparisons = comparisons,
    p = scenarios,
    K = K,
    seed = seed,
    ci = do_ci,
    ...
  )
  res$parameter <- labels[res$comparison]
  res
}

# helper: scenario matrices
common_p <- function(designs, p) {
  m <- matrix(
    rep(p, each = length(designs)),
    ncol = length(designs),
    byrow = TRUE,
    dimnames = list(paste0("p=", p), designs)
  )
  m
}

# helper: theoretical Copas-Jackson (CJ) bound for an NMA of two-arm studies
#   1. each design d: univariate ML meta-analysis of its studies (direct
#      estimate y_d, SE s_d) and CJ bias bound b_d = cjh.pb(., p_d)$bias
#   2. each contrast c: the NMA estimate written as sum_d f_d y_d with
#      f = c' (X' W X)^{-1} X' W, W = diag(1 / s_d^2) (evidence flows)
#   3. bias bound sum_d |f_d| b_d (worst case in every design at once);
#      adjusted range est -/+ bound; CI adjusted range -/+ z SE,
#      SE = sqrt(sum_d f_d^2 s_d^2)
#   For a contrast informed by one design only (star NMA: theta_AG, theta_AI)
#   this is exactly the univariate CJ bound of that design.
#   dat: studlab, treat1, treat2, TE (= mu_treat1 - mu_treat2), seTE
cjh_nma <- function(dat, comparisons, labels, Pm, reference, alpha = 0.05) {
  z <- qnorm(1 - alpha / 2)
  trts <- c(
    reference,
    setdiff(sort(unique(c(dat$treat1, dat$treat2))), reference)
  )
  ev <- function(tr) {
    v <- numeric(length(trts) - 1)
    j <- match(tr, trts)
    if (j > 1) {
      v[j - 1] <- 1
    }
    v
  }
  a <- pmin(dat$treat1, dat$treat2)
  b <- pmax(dat$treat1, dat$treat2)
  dat$design <- paste(a, b, sep = ":")
  dat$y <- ifelse(dat$treat1 == b, dat$TE, -dat$TE) # mu_b - mu_a
  dat$v <- dat$seTE^2
  des <- sort(unique(dat$design))
  # direct (univariate ML) estimates by design
  dir <- t(vapply(
    des,
    function(d) {
      m <- metafor::rma.uni(
        yi = y,
        vi = v,
        data = dat[dat$design == d, ],
        method = "ML"
      )
      c(y = as.numeric(m$b), se = m$se)
    },
    numeric(2)
  ))
  X <- t(vapply(
    des,
    function(d) {
      tt <- strsplit(d, ":")[[1]]
      ev(tt[2]) - ev(tt[1])
    },
    numeric(length(trts) - 1)
  ))
  X <- matrix(X, nrow = length(des))
  W <- diag(1 / dir[, "se"]^2, length(des))
  H <- solve(t(X) %*% W %*% X, t(X) %*% W)
  out <- list()
  for (sc in rownames(Pm)) {
    bd <- vapply(
      des,
      function(d) {
        tryCatch(
          cjh.pb(dat = dat[dat$design == d, c("y", "v")], p = Pm[sc, d])[[
            "bias"
          ]],
          error = function(e) NA_real_
        )
      },
      numeric(1)
    )
    for (cc in comparisons) {
      tt <- strsplit(cc, ":")[[1]]
      f <- drop((ev(tt[1]) - ev(tt[2])) %*% H)
      f[abs(f) < 1e-10] <- 0
      est <- sum(f * dir[, "y"])
      se <- sqrt(sum(f^2 * dir[, "se"]^2))
      bound <- sum(abs(f) * bd)
      out[[length(out) + 1]] <- data.frame(
        comparison = cc,
        parameter = labels[[cc]],
        scenario = sc,
        est = est,
        se = se,
        cj_bound = bound,
        adj_L = est - bound,
        adj_U = est + bound,
        n_ci_L = est - bound - z * se,
        n_ci_U = est + bound + z * se,
        flows = paste(sprintf("%s=%.3f", des, f), collapse = ", ")
      )
    }
  }
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  res
}

# helper: simulation-based vs CJ bounds side by side
compare_cj <- function(res, cj) {
  r <- res[res$scenario %in% cj$scenario, ]
  m <- merge(
    data.frame(
      parameter = r$parameter,
      scenario = r$scenario,
      est = r$est,
      adj_L = r$adj_L,
      adj_U = r$adj_U
    ),
    data.frame(
      parameter = cj$parameter,
      scenario = cj$scenario,
      est_cj = cj$est,
      adj_L_cj = cj$adj_L,
      adj_U_cj = cj$adj_U
    ),
    by = c("parameter", "scenario"),
    sort = FALSE
  )
  m$width <- m$adj_U - m$adj_L
  m$width_cj <- m$adj_U_cj - m$adj_L_cj
  m
}

# =====================================================================
# PART 1. Analyses
# =====================================================================

# =====================================================================
# Example 1: full NMA (antiplatelet therapies)
#   effect = log OR of treat1 vs treat2 as in pairwise(); the paper's
#   theta^AB = TE(A vs B) -> comparison "A:B"
#   within-study correlation rho_w = 0 (Mavridis et al., 2014)
#   design-specific tau by ML
# =====================================================================
data(smokingcessation)

# Transform data from wide arm-based to contrast-based format
#
pw1 <- pairwise(
  list(treat1, treat2, treat3),
  event = list(event1, event2, event3),
  n = list(n1, n2, n3),
  data = smokingcessation,
  sm = "OR"
)

net1 <- netmeta(pw1, reference.group = "A", common = FALSE)
# netgraph(net1)
netgraph(nma1, points = TRUE, cex.points = 3, cex = 1.25)


cmp1 <- c(
  "A:B" = "theta_AB",
  "A:C" = "theta_AC",
  "A:D" = "theta_AD",
  "B:C" = "theta_BC",
  "B:D" = "theta_BD"
)
des1 <- wc_nma_data(net1, rho_w = 0)$designs
sc1 <- rbind(common_p(des1, p_common), wc_p_one_at_a_time(des1, p_single))

res1 <- run_wc(net1, names(cmp1), cmp1, sc1, tau = "design", rho_w = 0)
print(res1)


save(
  res1,
  net1,
  file = file.path(out_dir, "eg-add-wcb.RData")
)
