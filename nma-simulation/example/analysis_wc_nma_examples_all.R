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
#    Example 0  full NMA, smoking cessation (netmeta::smokingcessation;
#               A no contact, B self-help, C individual counselling,
#               D group counselling; 3-arm studies)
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
# Example 0: full NMA (smokingcessation in netmeta)
#   effect = log OR of treat1 vs treat2 as in pairwise(); the paper's
#   theta^AB = TE(A vs B) -> comparison "A:B"
#   within-study correlation rho_w = 0 (Mavridis et al., 2014)
#   design-specific tau by ML
# =====================================================================
data(smokingcessation)

# Transform data from wide arm-based to contrast-based format
#
pw0 <- pairwise(
  list(treat1, treat2, treat3),
  event = list(event1, event2, event3),
  n = list(n1, n2, n3),
  data = smokingcessation,
  sm = "OR"
)

net0 <- netmeta(pw0, reference.group = "A", common = FALSE)


cmp0 <- c(
  "A:B" = "theta_AB",
  "A:C" = "theta_AC",
  "A:D" = "theta_AD",
  "B:C" = "theta_BC",
  "B:D" = "theta_BD",
  "C:D" = "theta_CD"
)
des0 <- wc_nma_data(net0, rho_w = 0)$designs
sc0 <- rbind(common_p(des0, p_common), wc_p_one_at_a_time(des0, p_single))

res0 <- run_wc(net0, names(cmp0), cmp0, sc0, tau = "design", rho_w = 0)
print(res0)
save(res0, file = file.path(out_dir, "eg0-wcb.RData"))


# =====================================================================
# Example 1: full NMA (antiplatelet therapies)
#   effect = log OR of treat1 vs treat2 as in pairwise(); the paper's
#   theta^AB = TE(A vs B) -> comparison "A:B"
#   within-study correlation rho_w = 0 (Mavridis et al., 2014)
#   design-specific tau by ML
# =====================================================================
raw1 <- read.csv(
  file.path(data_dir, "eg1-antiplatlet.csv"),
  fileEncoding = "UTF-8-BOM"
)
pw1 <- pairwise(
  treat = list(t1, t2, t3),
  event = list(r1, r2, r3),
  n = list(n1, n2, n3),
  data = raw1,
  sm = "OR"
)
net1 <- netmeta(pw1, reference.group = "A", common = FALSE)

cmp1 <- c("A:B" = "theta_AB", "A:C" = "theta_AC", "B:C" = "theta_BC")
des1 <- wc_nma_data(net1, rho_w = 0)$designs
sc1 <- rbind(common_p(des1, p_common), wc_p_one_at_a_time(des1, p_single))

res1 <- run_wc(net1, names(cmp1), cmp1, sc1, tau = "design", rho_w = 0)
print(res1)
save(res1, file = file.path(out_dir, "eg1-wcb.RData"))


# =====================================================================
# Example 2: pairwise NMA (Cipriani et al.), published studies only
#   rows are B vs A, C vs A, C vs B: the paper's theta^AB = "B:A",
#   theta^AC = "C:A", theta^BC = theta^AC - theta^AB = "C:B"
#   design-specific tau by ML
# =====================================================================
raw2 <- read.csv(
  file.path(data_dir, "eg2-cipriani.csv"),
  fileEncoding = "UTF-8-BOM"
)
raw2 <- raw2[raw2$z == 1, ]
pw2 <- pairwise(
  treat = list(t1, t2),
  event = list(r1, r2),
  n = list(n1, n2),
  data = raw2,
  studlab = study,
  sm = "OR"
)
net2 <- netmeta(pw2, reference.group = "A", common = FALSE)
# netgraph(net2)

cmp2 <- c("B:A" = "theta_AB", "C:A" = "theta_AC", "C:B" = "theta_BC")
des2 <- wc_nma_data(net2)$designs
# known marginal publication probabilities (published / all, by design)
rate2 <- tapply(
  raw2$rate,
  paste(pmin(raw2$t1, raw2$t2), pmax(raw2$t1, raw2$t2), sep = ":"),
  unique
)
p_known2 <- matrix(rate2[des2], 1, dimnames = list("known", des2))
sc2 <- rbind(
  p_known2,
  common_p(des2, p_common),
  wc_p_one_at_a_time(des2, p_single)
)

res2 <- run_wc(net2, names(cmp2), cmp2, sc2, tau = "design")
print(res2)
save(res2, file = file.path(out_dir, "eg2-wcb.RData"))


# theoretical Copas-Jackson bound (design-wise univariate CJ bounds combined
# through the evidence flows), known p and common p
cj2 <- cjh_nma(
  as.data.frame(pw2)[, c("studlab", "treat1", "treat2", "TE", "seTE")],
  names(cmp2),
  cmp2,
  sc2[grepl("^p=|^known$", rownames(sc2)), , drop = FALSE],
  reference = "A"
)
cmp_cj2 <- compare_cj(res2, cj2)
print(cmp_cj2, digits = 3, row.names = FALSE)
save(cj2, cmp_cj2, file = file.path(out_dir, "eg2-cj.RData"))


# evidence flows and closed-form bounds (Proposition 1 / Corollary 1),
# at the known p
nd2 <- attr(res2, "data")
fit2 <- attr(res2, "fit")
pts1 <- list(`1` = make_points_nma(K, 1, "sobol", seed))
flow2 <- do.call(
  rbind,
  lapply(names(cmp2), function(cc) {
    su <- wc_nma_setup(nd2, fit2, .contrast_matrix(nd2, cc)[1, ], pts1)
    cbind(parameter = cmp2[[cc]], wc_nma_closed(su, p_known2[1, ])$by_design)
  })
)
print(flow2)
save(flow2, file = file.path(out_dir, "eg2-flow-closedform.RData"))

# =====================================================================
# Example 3: star-shaped NMA (Turner et al.), designs A:G and A:I
#   rows are A vs X: the paper's theta^AG = "A:G", theta^AI = "A:I";
#   theta^GI = theta^AI - theta^AG = "G:I"
#   common tau by ML
# =====================================================================
raw3 <- read.csv(
  file.path(data_dir, "eg3-turner.csv"),
  fileEncoding = "UTF-8-BOM"
)
# all published Turner studies (13 treatments): used only for the network plot
net3_all <- netmeta(
  TE,
  seTE,
  treat1,
  treat2,
  studlab,
  data = raw3,
  sm = "OR",
  reference.group = "A",
  common = FALSE
)

raw3 <- raw3[raw3$z == 1 & raw3$treat2 %in% c("G", "I"), ]
net3 <- netmeta(
  TE,
  seTE,
  treat1,
  treat2,
  studlab,
  data = raw3,
  sm = "OR",
  reference.group = "A",
  common = FALSE
)

cmp3 <- c("A:G" = "theta_AG", "A:I" = "theta_AI", "G:I" = "theta_GI")
des3 <- wc_nma_data(net3)$designs
rate3 <- tapply(raw3$rate, paste(raw3$treat1, raw3$treat2, sep = ":"), unique)
p_known3 <- matrix(rate3[des3], 1, dimnames = list("known", des3))
sc3 <- rbind(
  p_known3,
  common_p(des3, p_common),
  wc_p_one_at_a_time(des3, p_single)
)

res3 <- run_wc(net3, names(cmp3), cmp3, sc3, tau = "common")
print(res3)
save(res3, file = file.path(out_dir, "eg3-wcb.RData"))

# theoretical Copas-Jackson bound: theta_AG and theta_AI are informed by one
# design each (univariate CJ bound of A:G and A:I); theta_GI adds the two
cj3 <- cjh_nma(
  raw3[, c("studlab", "treat1", "treat2", "TE", "seTE")],
  names(cmp3),
  cmp3,
  sc3[grepl("^p=|^known$", rownames(sc3)), , drop = FALSE],
  reference = "A"
)
cmp_cj3 <- compare_cj(res3, cj3)
print(cmp_cj3, digits = 3, row.names = FALSE)
save(cj3, cmp_cj3, file = file.path(out_dir, "eg3-cj.RData"))


# NMA estimates without PB: netmeta (common tau, DL) vs ML by design
est_tab <- rbind(
  data.frame(
    example = 0,
    parameter = cmp0,
    comparison = names(cmp0),
    ml_design = res0$est[match(names(cmp0), res0$comparison)]
  ),
  data.frame(
    example = 1,
    parameter = cmp1,
    comparison = names(cmp1),
    ml_design = res1$est[match(names(cmp1), res1$comparison)]
  ),
  data.frame(
    example = 2,
    parameter = cmp2,
    comparison = names(cmp2),
    ml_design = res2$est[match(names(cmp2), res2$comparison)]
  ),
  data.frame(
    example = 3,
    parameter = cmp3,
    comparison = names(cmp3),
    ml_design = res3$est[match(names(cmp3), res3$comparison)]
  )
)
nets <- list(`0` = net0, `1` = net1, `2` = net2, `3` = net3)
est_tab$netmeta_DL <- mapply(
  function(e, cc) {
    tt <- strsplit(cc, ":")[[1]]
    nets[[as.character(e)]]$TE.random[tt[1], tt[2]]
  },
  est_tab$example,
  est_tab$comparison
)
print(est_tab, row.names = FALSE)
save(est_tab, file = file.path(out_dir, "estimates-nopb.RData"))

save(
  res0,
  res1,
  res2,
  res3,
  net0,
  net1,
  net2,
  net3,
  net3_all,
  p_known2,
  p_known3,
  flow2,
  est_tab,
  cj2,
  cj3,
  cmp_cj2,
  cmp_cj3,
  file = file.path(out_dir, "wcb-examples.RData")
)


## summarize the results
# =====================================================================
# PART 2. Tables
# (to rerun alone: run PART 0, then load(file.path(out_dir, "wcb-examples.RData")))
# =====================================================================

load("example/results-all/wcb-examples.RData")
# =====================================================================
# Summary tables for the paper
# =====================================================================
summ <- function(res, sc) {
  r <- res[res$scenario == sc, ]
  data.frame(
    parameter = r$parameter,
    est = r$est,
    bias = sprintf("[%.3f, %.3f]", r$bias_min, r$bias_max),
    adjusted = sprintf("[%.3f, %.3f]", r$adj_L, r$adj_U),
    closed_form = r$cf_bound
  )
}
for (k in 0:3) {
  cat("\nExample", k, ", common p =", p_report, "\n")
  print(summ(get(paste0("res", k)), paste0("p=", p_report)), row.names = FALSE)
}
cat("\nExample 2, known p:", round(p_known2, 3), "\n")
print(summ(res2, "known"), row.names = FALSE)
cat("\nExample 3, known p:", round(p_known3, 3), "\n")
print(summ(res3, "known"), row.names = FALSE)

# =====================================================================
# Tables (LaTeX, kableExtra), one per example, for the common p:
#   worst-case bias bound max|b|, bias-adjusted range (WCB) and simple
#   95% CI (WCB -/+ 1.96 SE) from the linear program; for Examples 2 and 3
#   also the same three quantities from the Copas-Jackson bounds of the
#   designs combined through the evidence flows. Rows are grouped by
#   comparison, with the estimate without PB in the group label.
#   Files: eg1-wcb-table.tex, eg2-wcb-table.tex, eg3-wcb-table.tex
# =====================================================================
tab_wc <- function(
  res,
  cj = NULL,
  caption,
  label,
  file,
  digits = 3,
  p_min_row = FALSE
) {
  f <- function(x) {
    sub("^-(0\\.0+)$", "\\1", sprintf(paste0("%.", digits, "f"), x))
  }
  rng <- function(l, u) paste0("[", f(l), ", ", f(u), "]")
  r <- as.data.frame(unclass(res))
  r <- r[grepl("^p=", r$scenario), ]
  if (!p_min_row) {
    r <- r[r$scenario != "p=1", ]
  } # p = 1: no bias, range = estimate
  tb <- data.frame(
    p = sub("^p=", "", r$scenario),
    maxb = f(pmax(abs(r$bias_min), abs(r$bias_max))),
    wcb = rng(r$adj_L, r$adj_U),
    ci = rng(r$n_ci_L, r$n_ci_U)
  )
  head <- c(" " = 1, "Simulation-based" = 3)
  if (!is.null(cj)) {
    cj <- cj[grepl("^p=", cj$scenario), ]
    m <- match(paste(r$parameter, r$scenario), paste(cj$parameter, cj$scenario))
    tb$cj_maxb <- f(cj$cj_bound[m])
    tb$cj_wcb <- rng(cj$adj_L[m], cj$adj_U[m])
    tb$cj_ci <- rng(cj$n_ci_L[m], cj$n_ci_U[m])
    head <- c(head, "Copas--Jackson" = 3)
  }
  names(tb) <- c(
    "$p$",
    rep(c("$\\max|b|$", "WCB", "95\\% CI"), (ncol(tb) - 1) / 3)
  )
  k <- kbl(
    tb,
    format = "latex",
    booktabs = TRUE,
    align = c("l", rep("c", ncol(tb) - 1)),
    escape = FALSE,
    linesep = "",
    caption = caption,
    label = label,
    row.names = FALSE
  ) |>
    add_header_above(head, escape = FALSE)
  # one block of rows per comparison; estimate (no PB adjustment) in the label
  pars <- unique(r$parameter)
  for (pp in pars) {
    ii <- which(r$parameter == pp)
    lab <- sprintf(
      "$%s$ (estimate %s)",
      sub("^theta_(.*)$", "\\\\theta^{\\1}", pp),
      f(r$est[ii[1]])
    )
    k <- pack_rows(
      k,
      lab,
      min(ii),
      max(ii),
      escape = FALSE,
      latex_gap_space = "0.5em"
    )
  }
  k <- kable_styling(k, latex_options = "hold_position", font_size = 8)
  save_kable(k, file)
  invisible(k)
}

cap_tail <- paste0(
  " $\\max|b|$: worst-case bound of the asymptotic bias (the bounds are",
  " symmetric, $\\min b=-\\max b$); WCB: bias-adjusted range",
  " [estimate $-\\max b$, estimate $-\\min b$]; 95\\% CI: WCB widened by",
  " $\\pm1.96$ SE of the estimate (log odds ratio)."
)
tab_wc(
  res0,
  NULL,
  caption = paste0(
    "Example 0 (full NMA, smoking cessation): worst-case bounds by the marginal",
    " publication probability $p$ common to all designs. Design-specific",
    " $\\tau_d$ by ML, $\\rho_w=0$, $K=",
    K,
    "$.",
    cap_tail
  ),
  label = "eg0-common",
  file = file.path(out_dir, "eg0-wcb-table.tex")
)
tab_wc(
  res1,
  NULL,
  caption = paste0(
    "Example 1 (full NMA): worst-case bounds by the marginal publication",
    " probability $p$ common to all designs. Design-specific $\\tau_d$ by ML,",
    " $\\rho_w=0$, $K=",
    K,
    "$.",
    cap_tail
  ),
  label = "eg1-common",
  file = file.path(out_dir, "eg1-wcb-table.tex")
)
tab_wc(
  res2,
  cj2,
  caption = paste0(
    "Example 2 (pairwise NMA): simulation-based (linear program) and",
    " Copas--Jackson worst-case bounds by the marginal publication probability",
    " $p$ common to all designs; the Copas--Jackson bounds of the designs are",
    " combined through the evidence flows. Design-specific $\\tau_d$ by ML,",
    " $K=",
    K,
    "$.",
    cap_tail
  ),
  label = "eg2-common",
  file = file.path(out_dir, "eg2-wcb-table.tex")
)
tab_wc(
  res3,
  cj3,
  caption = paste0(
    "Example 3 (star-shaped NMA): simulation-based (linear program) and",
    " Copas--Jackson worst-case bounds by the marginal publication probability",
    " $p$ common to all designs. Common $\\tau$ by ML, $K=",
    K,
    "$.",
    cap_tail
  ),
  label = "eg3-common",
  file = file.path(out_dir, "eg3-wcb-table.tex")
)


# helper: LaTeX table (kableExtra) for the scenarios in which the marginal
#   publication probability of one design is lowered and the others are
#   fixed at 1. Rows: p_d of the design lowered (grouped by design);
#   columns: for each comparison, max|b| and the bias-adjusted range (WCB),
#   and with ci = TRUE also the simple 95% CI (WCB -/+ 1.96 SE).
tab_one <- function(res, caption, label, file, digits = 3, ci = FALSE) {
  f <- function(x) {
    sub("^-(0\\.0+)$", "\\1", sprintf(paste0("%.", digits, "f"), x))
  }
  rng <- function(l, u) paste0("[", f(l), ", ", f(u), "]")
  r <- as.data.frame(unclass(res))
  r <- r[!grepl("^p=|^known$", r$scenario), ] # one design at a time only
  scen <- unique(r$scenario)
  pars <- unique(r$parameter)
  des <- sub("=.*$", "", scen)
  tb <- data.frame(
    row = sprintf("$p_{%s}=%s$", gsub(":", "", des), sub("^.*=", "", scen))
  )
  head <- c(" " = 1)
  for (pp in pars) {
    x <- r[r$parameter == pp, ]
    x <- x[match(scen, x$scenario), ]
    tb[[paste0(pp, "_b")]] <- f(pmax(abs(x$bias_min), abs(x$bias_max)))
    tb[[paste0(pp, "_w")]] <- rng(x$adj_L, x$adj_U)
    if (ci) {
      tb[[paste0(pp, "_c")]] <- rng(x$n_ci_L, x$n_ci_U)
    }
    head <- c(
      head,
      setNames(
        if (ci) 3 else 2,
        sprintf(
          "$\\theta^{%s}$ (estimate %s)",
          sub("^theta_", "", pp),
          f(x$est[1])
        )
      )
    )
  }
  sub_head <- if (ci) {
    c("$\\max|b|$", "WCB", "95\\% CI")
  } else {
    c("$\\max|b|$", "WCB")
  }
  names(tb) <- c("", rep(sub_head, length(pars)))
  k <- kbl(
    tb,
    format = "latex",
    booktabs = TRUE,
    align = c("l", rep("c", ncol(tb) - 1)),
    escape = FALSE,
    linesep = ifelse(
      c(des[-1] != des[-length(des)], FALSE),
      "\\addlinespace",
      ""
    ),
    caption = caption,
    label = label,
    row.names = FALSE
  ) |>
    add_header_above(head, escape = FALSE) |>
    kable_styling(latex_options = "hold_position", font_size = 8)
  save_kable(k, file)
  invisible(k)
}


# =====================================================================
# Tables: marginal publication probability of one design lowered
# (p_d = 0.8, 0.6, 0.4, 0.2), the others fixed at 1
# =====================================================================
one_tail <- paste0(
  " $\\max|b|$: worst-case bound of the asymptotic bias ($\\min b=-\\max b$);",
  " WCB: bias-adjusted range [estimate $-\\max b$, estimate $-\\min b$]",
  " (log odds ratio)."
)
tab_one(
  res0,
  caption = paste0(
    "Example 0 (full NMA, smoking cessation): worst-case bounds when the",
    " marginal publication probability of one design is lowered and those of",
    " the other designs are fixed at 1. Design-specific $\\tau_d$ by ML,",
    " $\\rho_w=0$, $K=",
    K,
    "$.",
    one_tail
  ),
  label = "eg0-single",
  file = file.path(out_dir, "eg0-one-table.tex")
)
tab_one(
  res1,
  caption = paste0(
    "Example 1 (full NMA): worst-case bounds when the marginal publication",
    " probability of one design is lowered and those of the other designs are",
    " fixed at 1. Design-specific $\\tau_d$ by ML, $\\rho_w=0$, $K=",
    K,
    "$.",
    one_tail
  ),
  label = "eg1-single",
  file = file.path(out_dir, "eg1-one-table.tex")
)
tab_one(
  res2,
  caption = paste0(
    "Example 2 (pairwise NMA): worst-case bounds when the marginal publication",
    " probability of one design is lowered and those of the other designs are",
    " fixed at 1. Design-specific $\\tau_d$ by ML, $K=",
    K,
    "$.",
    one_tail
  ),
  label = "eg2-single",
  file = file.path(out_dir, "eg2-one-table.tex")
)
tab_one(
  res3,
  caption = paste0(
    "Example 3 (star-shaped NMA): worst-case bounds when the marginal",
    " publication probability of one design is lowered and that of the other",
    " design is fixed at 1. Common $\\tau$ by ML, $K=",
    K,
    "$.",
    one_tail
  ),
  label = "eg3-single",
  file = file.path(out_dir, "eg3-one-table.tex")
)

# =====================================================================
# PART 3. Plots
# (to rerun alone: run PART 0, then load(file.path(out_dir, "wcb-examples.RData")))
# =====================================================================

# helper: figure against a common p (ggplot, one panel per parameter)
#   solid lines + points : bias-adjusted bounds [adj_L, adj_U] (WCB)
#   dashed lines + points: CI [n_ci_L, n_ci_U] (if do_ci)
#   one plot per parameter, titled theta[AB] etc. (plotmath), combined side by
#   side with patchwork; one legend below all plots
#   save = FALSE: only draw the plot on the screen, no file is written
#   cj: output of cjh_nma() (optional): Copas-Jackson bound and CI added in
#       a second colour
plot_wc <- function(res, file = NULL, save = save_plots, cj = NULL) {
  mk <- function(r, method) {
    d <- data.frame(
      method = method,
      parameter = r$parameter,
      p = as.numeric(sub("p=", "", r$scenario)),
      bias_L = r$adj_L,
      bias_U = r$adj_U
    )
    if (do_ci) {
      d$ci_L <- r$n_ci_L
      d$ci_U <- r$n_ci_U
    }
    d
  }
  df <- mk(res, "Simulation-based")
  if (!is.null(cj)) {
    df <- rbind(df, mk(cj[grepl("^p=", cj$scenario), ], "Copas-Jackson"))
  }
  df$method <- factor(
    df$method,
    levels = c("Simulation-based", "Copas-Jackson")
  )
  df$parameter <- factor(
    sub("^theta_(.*)$", "theta[\\1]", df$parameter),
    levels = unique(sub("^theta_(.*)$", "theta[\\1]", res$parameter))
  )
  plot.df <- df |>
    tidyr::pivot_longer(
      -c(method, parameter, p),
      names_to = c("type", "side"),
      names_sep = "_",
      values_to = "value"
    ) |>
    dplyr::mutate(
      type = factor(type, levels = c("bias", "ci"), labels = c("WCB", "95% CI"))
    )
  # one line style per method x type:
  #   simulation-based: WCB solid, CI dashed (black)
  #   Copas-Jackson   : WCB dashed, CI dotted (red)
  line_lv <- c(
    "Simulation-based WCB",
    "Simulation-based 95% CI",
    "Copas-Jackson WCB",
    "Copas-Jackson 95% CI"
  )
  plot.df$line <- factor(paste(plot.df$method, plot.df$type), levels = line_lv)
  line_col <- setNames(c("black", "black", "#e41a1c", "#e41a1c"), line_lv)
  line_lty <- setNames(c("solid", "dashed", "dashed", "dotted"), line_lv)
  line_lwd <- setNames(c(1, 1, 0.7, 0.7), line_lv)
  used <- line_lv[line_lv %in% plot.df$line]
  one <- function(par) {
    ggplot(
      plot.df[plot.df$parameter == par, ],
      aes(
        x = p,
        y = value,
        colour = line,
        linewidth = line,
        linetype = line,
        group = interaction(line, side)
      )
    ) +
      geom_line() +
      # geom_point(size = 1.2) +
      geom_hline(yintercept = 0, colour = "grey50", linewidth = 0.3) +
      scale_x_reverse(breaks = seq(0.1, 1, 0.1)) +
      # same values and breaks in the three scales -> one merged legend
      scale_colour_manual(values = line_col, breaks = used) +
      scale_linetype_manual(values = line_lty, breaks = used) +
      scale_linewidth_manual(values = line_lwd, breaks = used) +
      labs(
        title = parse(text = par)[[1]],
        x = "Marginal selection probability p",
        y = "logOR",
        colour = NULL,
        linewidth = NULL,
        linetype = NULL
      ) +
      theme_bw() +
      theme(
        plot.title = element_text(hjust = 0.5),
        panel.grid.minor = element_blank() # grid lines only at labelled values
      )
  }
  n_par <- nlevels(df$parameter)
  n_col <- min(n_par, 3) # at most 3 plots per row
  n_row <- ceiling(n_par / n_col)
  g <- patchwork::wrap_plots(lapply(levels(df$parameter), one), ncol = n_col) +
    patchwork::plot_layout(guides = "collect") &
    theme(legend.position = "bottom", legend.text = element_text(size = 10))
  if (save && !is.null(file)) {
    ggsave(
      filename = file,
      plot = g,
      device = cairo_ps,
      width = 3.2 * n_col,
      height = 3.4 * n_row + 0.4
    )
  } else {
    print(g)
  }
  invisible(g)
}

# bounds against a common p: Example 1 alone, Examples 2 and 3 with the
# Copas-Jackson bounds
plot_wc(
  res0[grepl("^p=", res0$scenario), ],
  file.path(out_dir, "eg0-wcb.eps")
)
plot_wc(
  res1[grepl("^p=", res1$scenario), ],
  file.path(out_dir, "eg1-wcb.eps")
)
plot_wc(
  res2[grepl("^p=", res2$scenario), ],
  file.path(out_dir, "eg2-wcb.eps"),
  cj = cj2
)
plot_wc(
  res3[grepl("^p=", res3$scenario), ],
  file.path(out_dir, "eg3-wcb.eps"),
  cj = cj3
)

# ========================================================================
# network plot in the style of netplot.eps
#   edges : teal, width ~ number of studies, number of studies on the edge
#   nodes : lavender points, size ~ number of studies including the treatment
#   multi-arm studies: yellow polygon (only drawn if the network has any)
# =========================================================================
plot_net <- function(net, labels, ...) {
  nst <- rowSums(net$A.matrix) # studies per treatment
  # node size: rescale the number of studies to [2.5, 5]
  cexp <- if (diff(range(nst)) > 0) {
    2.5 + 2.5 * (nst - min(nst)) / diff(range(nst))
  } else {
    rep(3, length(nst))
  }
  netgraph(
    net,
    labels = labels[net$trts],
    plastic = FALSE,
    thickness = "number.of.studies",
    lwd = 10,
    lwd.min = 3,
    lwd.max = 12,
    col = "#8DD3C7",
    number.of.studies = TRUE,
    cex.number.of.studies = 1,
    col.number.of.studies = "black",
    bg.number.of.studies = "#8DD3C7",
    points = TRUE,
    col.points = "#BEBADA",
    pch.points = 19,
    cex.points = cexp,
    multiarm = any(net$narms > 2),
    col.multiarm = "#FFFFB3",
    alpha.transparency = 1,
    offset = 0.05,
    scale = 1.25,
    ...
  )
}

lab1 <- c(
  A = "Control\n(A)",
  B = "Aspirin\n(B)",
  C = "Aspirin+\nDipyridamole\n(C)"
)
lab2 <- c(A = "Placebo\n(A)", B = "Paroxetine\n(B)", C = "Fluoxetine\n(C)")
lab3 <- c(
  A = "Placebo\n(A)",
  B = "Bupropion SR\n(B)",
  C = "Citalopram\n(C)",
  D = "Duloxetine\n(D)",
  E = "Escitalopram\n(E)",
  F = "Fluoxetine\n(F)",
  G = "Mirtazapine\n(G)",
  H = "Nefazodone\n(H)",
  I = "Paroxetine\n(I)",
  J = "Paroxetine CR\n(J)",
  K = "Sertraline\n(K)",
  L = "Venlafaxine\n(L)",
  M = "Venlafaxine\nXR (M)"
)

lab0 <- c(
  A = "No contact\n(A)",
  B = "Self-help\n(B)",
  C = "Individual\ncounselling\n(C)",
  D = "Group\ncounselling\n(D)"
)

# all four networks in one figure (2 x 2):
#   A Example 0, B Example 1, C Example 2, D Example 3
draw_netplots <- function() {
  par(mfrow = c(2, 2), mar = c(1.5, 3.5, 2.5, 3.5), xpd = NA)
  plot_net(net0, lab0, cex = 0.9, pos.number.of.studies = 0.3)
  mtext("A", side = 3, line = 0.8, adj = 0, font = 2, cex = 1.3)
  plot_net(net1, lab1, cex = 0.9)
  mtext("B", side = 3, line = 0.8, adj = 0, font = 2, cex = 1.3)
  plot_net(net2, lab2, cex = 0.9)
  mtext("C", side = 3, line = 0.8, adj = 0, font = 2, cex = 1.3)
  plot_net(net3_all, lab3, cex = 0.8)
  mtext("D", side = 3, line = 0.8, adj = 0, font = 2, cex = 1.3)
}

if (save_plots) {
  setEPS()
  postscript(file.path(out_dir, "netplot.eps"), width = 9, height = 9)
  draw_netplots()
  dev.off()
} else {
  draw_netplots()
}
