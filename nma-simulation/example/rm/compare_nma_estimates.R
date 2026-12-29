# =====================================================================
#
#  NMA estimates without publication bias for Examples 1-3:
#  netmeta vs multivariate random-effects meta-analysis
#
#  Methods
#    netmeta_DL/REML/ML   netmeta(): graph-theoretical NMA (Rucker, 2012),
#                         common tau; multi-arm covariance reconstructed
#                         from the pairwise standard errors
#    rma.mv_*             metafor::rma.mv(): contrast-based multivariate
#                         random-effects model, ML,
#                           common tau: random = ~ comp | study, struct "CS",
#                                       rho = 1/2 (between-study Gamma)
#                           design tau: random = ~ design | row, "DIAG"
#                                       (two-arm networks only)
#    wc_nma_*             wc_nma_fit() (R/wc_nma.R): multivariate GLS,
#                         tau by ML, common or by design (model of the draft)
#    draft                estimates reported in the draft, read from
#                         ../../Application/anadata/eg*-par.csv (if found)
#  Multi-arm studies (Example 1): within-study covariance either
#    "recon" = reconstructed from all pairwise SEs (as netmeta), or
#    "rho0"  = within-study correlation 0 (as in the draft).
#
#  Parameters follow the draft:
#    Example 1: theta_AB = TE(A vs B), theta_AC = TE(A vs C), theta_BC = TE(B vs C)
#    Example 2: theta_AB = TE(B vs A), theta_AC = TE(C vs A), theta_BC = TE(C vs B)
#    Example 3: theta_AX = TE(A vs X)
#  where TE(t1 vs t2) = mu_t1 - mu_t2 (netmeta's TE.random[t1, t2]).
#
#  Run with this folder (nma-simulation/example) as the working directory.
# =====================================================================

rm(list = ls())
suppressPackageStartupMessages({
  library(netmeta)
  library(metafor)
})

wc_file  <- "../R/wc_nma.R"
par_dir  <- "../../Application/anadata" # draft estimates (optional)
out_dir  <- "results"
dir.create(out_dir, showWarnings = FALSE)
source(wc_file)

# ---------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------

# parameter "t1:t2" = mu_t1 - mu_t2 from basic parameters d (mu_X - mu_ref)
contrast_est <- function(d, V, trts, pars) {
  dd <- c(0, d)
  names(dd) <- trts
  cvec <- function(p) {
    tt <- strsplit(p, ":", fixed = TRUE)[[1]]
    v <- setNames(numeric(length(trts)), trts)
    v[tt[1]] <- v[tt[1]] + 1
    v[tt[2]] <- v[tt[2]] - 1
    v[-1]
  }
  C <- t(sapply(pars, cvec))
  list(est = drop(C %*% d),
       se = if (is.null(V)) rep(NA, length(pars)) else
         sqrt(diag(C %*% V %*% t(C))))
}

# study-level contrasts (y, V, X) from wc_nma_data(), stacked for rma.mv
stack_contrasts <- function(nd) {
  rows <- list()
  Vs <- list()
  for (st in nd$studies) {
    m <- st$m
    rows[[length(rows) + 1]] <- data.frame(
      study = st$studlab,
      design = st$design,
      comp = paste(st$arms[-1], st$arms[1], sep = ":"),
      yi = st$y,
      t(st$X)
    )
    Vs[[length(Vs) + 1]] <- st$V
  }
  d <- do.call(rbind, rows)
  d$row <- seq_len(nrow(d))
  list(data = d, V = as.matrix(Matrix::bdiag(Vs)),
       xnames = setdiff(names(d), c("study", "design", "comp", "yi", "row")))
}

fit_netmeta <- function(net_in, method.tau, pars) {
  net <- update(net_in, method.tau = method.tau)
  est <- sapply(pars, function(p) {
    tt <- strsplit(p, ":")[[1]]; net$TE.random[tt[1], tt[2]] })
  se <- sapply(pars, function(p) {
    tt <- strsplit(p, ":")[[1]]; net$seTE.random[tt[1], tt[2]] })
  list(est = est, se = se, tau = net$tau)
}

fit_rma <- function(nd, pars, tau = c("common", "design")) {
  tau <- match.arg(tau)
  sc <- stack_contrasts(nd)
  dat <- sc$data
  X <- as.matrix(dat[, sc$xnames, drop = FALSE])
  fit1 <- function(ctrl) {
    if (tau == "common") {
      rma.mv(yi, sc$V, mods = ~ X - 1, random = ~ comp | study,
             struct = "CS", rho = 0.5, data = dat, method = "ML",
             control = ctrl)
    } else {
      rma.mv(yi, sc$V, mods = ~ X - 1, random = ~ design | row,
             struct = "DIAG", data = dat, method = "ML", control = ctrl)
    }
  }
  m <- tryCatch(suppressWarnings(fit1(list())), error = function(e) NULL)
  if (is.null(m)) {
    m <- tryCatch(suppressWarnings(fit1(list(optimizer = "optim",
                                             optmethod = "BFGS"))),
                  error = function(e) NULL)
  }
  if (is.null(m)) {
    return(list(est = setNames(rep(NA, length(pars)), pars),
                se = setNames(rep(NA, length(pars)), pars), tau = NA))
  }
  d <- drop(coef(m))
  ce <- contrast_est(d, vcov(m), nd$trts, pars)
  list(est = ce$est, se = ce$se,
       tau = if (tau == "common") sqrt(m$tau2) else
         setNames(sqrt(m$tau2), m$g.levels.f[[1]]))
}

fit_wc <- function(nd, pars, tau) {
  f <- wc_nma_fit(nd, tau)
  ce <- contrast_est(f$theta, f$vcov, nd$trts, pars)
  list(est = ce$est, se = ce$se, tau = f$tau)
}

# draft estimates: rows = (design-specific tau, common tau) for Examples 1-2
read_draft <- function(file, pars, map) {
  if (!file.exists(file)) return(NULL)
  p <- read.csv(file)
  lapply(seq_len(nrow(p)), function(r) {
    th <- unlist(p[r, grep("^theta", names(p))])
    est <- sapply(pars, function(pp) eval(parse(text = map[[pp]]),
                                          as.list(th)))
    list(est = est, se = setNames(rep(NA, length(pars)), pars),
         tau = unlist(p[r, grep("^tau", names(p))]))
  })
}

fmt_tau <- function(t) {
  t <- t[is.finite(t)]
  if (!length(t)) return("NA")
  u <- unique(round(t, 4))
  if (length(u) == 1) sprintf("%.4f", u) else
    paste(sprintf("%.3f", t), collapse = ", ")
}

report <- function(fits, pars, label, checks) {
  # every fit returns the parameters in the order of `pars`
  est <- sapply(fits, function(f) unname(f$est)[seq_along(pars)])
  se <- sapply(fits, function(f) unname(f$se)[seq_along(pars)])
  rownames(est) <- rownames(se) <- names(pars)
  tau <- sapply(fits, function(f) fmt_tau(f$tau))
  cat("\n=============================================================\n")
  cat(label, "\n")
  cat("=============================================================\n")
  cat("\ntau (by design when several values):\n")
  print(data.frame(tau = tau), right = FALSE)
  cat("\nEstimates:\n"); print(round(t(est), 4))
  cat("\nStandard errors:\n"); print(round(t(se), 4))
  chk <- sapply(checks, function(pr) {
    if (!all(pr %in% colnames(est))) return(NA)
    max(abs(est[, pr[1]] - est[, pr[2]]))
  })
  names(chk) <- sapply(checks, paste, collapse = " vs ")
  cat("\nMax abs difference in estimates (methods fitting the same model):\n")
  print(signif(chk, 3))
  data.frame(
    example = label,
    parameter = rep(names(pars), ncol(est)),
    comparison = rep(unname(pars), ncol(est)),
    method = rep(colnames(est), each = length(pars)),
    tau = rep(tau, each = length(pars)),
    estimate = as.vector(est),
    se = as.vector(se)
  )
}

# =====================================================================
# Example 1: full NMA (antiplatelet), 3-arm studies
# =====================================================================
raw1 <- read.csv("eg1-antiplatlet.csv", fileEncoding = "UTF-8-BOM")
pw1 <- pairwise(treat = list(t1, t2, t3), event = list(r1, r2, r3),
                n = list(n1, n2, n3), data = raw1, sm = "OR")
net1 <- netmeta(pw1, reference.group = "A", common = FALSE)
pars1 <- c(theta_AB = "A:B", theta_AC = "A:C", theta_BC = "B:C")
nd1_recon <- wc_nma_data(net1)             # covariance as netmeta
nd1_rho0 <- wc_nma_data(net1, rho_w = 0)   # as in the draft

fits1 <- list(
  netmeta_DL              = fit_netmeta(net1, "DL", pars1),
  netmeta_REML            = fit_netmeta(net1, "REML", pars1),
  netmeta_ML              = fit_netmeta(net1, "ML", pars1),
  rma.mv_common_recon     = fit_rma(nd1_recon, pars1, "common"),
  wc_nma_common_recon     = fit_wc(nd1_recon, pars1, "common"),
  wc_nma_design_recon     = fit_wc(nd1_recon, pars1, "design"),
  rma.mv_common_rho0      = fit_rma(nd1_rho0, pars1, "common"),
  wc_nma_common_rho0      = fit_wc(nd1_rho0, pars1, "common"),
  wc_nma_design_rho0      = fit_wc(nd1_rho0, pars1, "design")
)
# draft: theta_AB, theta_AC as defined above; theta_BC = theta_AC - theta_AB
dr1 <- read_draft(file.path(par_dir, "eg1-par.csv"), pars1,
                  list(`A:B` = "theta_AB", `A:C` = "theta_AC",
                       `B:C` = "theta_AC - theta_AB"))
if (!is.null(dr1)) {
  fits1$draft_design_rho0 <- dr1[[1]]
  fits1$draft_common_rho0 <- dr1[[2]]
}
tab1 <- report(fits1, pars1, "Example 1 (full NMA, 31 studies, 6 three-arm)",
  list(c("netmeta_ML", "rma.mv_common_recon"),
       c("netmeta_ML", "wc_nma_common_recon"),
       c("rma.mv_common_rho0", "wc_nma_common_rho0"),
       c("wc_nma_common_rho0", "draft_common_rho0"),
       c("wc_nma_design_rho0", "draft_design_rho0")))

# =====================================================================
# Example 2: pairwise NMA (Cipriani et al.), published studies
# =====================================================================
raw2 <- read.csv("eg2-cipriani.csv", fileEncoding = "UTF-8-BOM")
raw2 <- raw2[raw2$z == 1, ]
pw2 <- pairwise(treat = list(t1, t2), event = list(r1, r2),
                n = list(n1, n2), data = raw2, studlab = study, sm = "OR")
net2 <- netmeta(pw2, reference.group = "A", common = FALSE)
pars2 <- c(theta_AB = "B:A", theta_AC = "C:A", theta_BC = "C:B")
nd2 <- wc_nma_data(net2)

fits2 <- list(
  netmeta_DL    = fit_netmeta(net2, "DL", pars2),
  netmeta_REML  = fit_netmeta(net2, "REML", pars2),
  netmeta_ML    = fit_netmeta(net2, "ML", pars2),
  rma.mv_common = fit_rma(nd2, pars2, "common"),
  wc_nma_common = fit_wc(nd2, pars2, "common"),
  rma.mv_design = fit_rma(nd2, pars2, "design"),
  wc_nma_design = fit_wc(nd2, pars2, "design")
)
dr2 <- read_draft(file.path(par_dir, "eg2-par.csv"), pars2,
                  list(`B:A` = "theta_AB", `C:A` = "theta_AC",
                       `C:B` = "theta_AC - theta_AB"))
if (!is.null(dr2)) {
  fits2$draft_design <- dr2[[1]]
  fits2$draft_common <- dr2[[2]]
}
tab2 <- report(fits2, pars2, "Example 2 (pairwise NMA, 68 studies)",
  list(c("netmeta_ML", "rma.mv_common"),
       c("rma.mv_common", "wc_nma_common"),
       c("wc_nma_common", "draft_common"),
       c("rma.mv_design", "wc_nma_design"),
       c("wc_nma_design", "draft_design")))

# =====================================================================
# Example 3: star-shaped NMA (Turner et al.), designs A:G and A:I
# (as in the draft; set all_designs = TRUE for the full star network)
# =====================================================================
all_designs <- FALSE
raw3 <- read.csv("eg3-turner.csv", fileEncoding = "UTF-8-BOM")
raw3 <- raw3[raw3$z == 1, ]
if (!all_designs) raw3 <- raw3[raw3$treat2 %in% c("G", "I"), ]
net3 <- netmeta(TE, seTE, treat1, treat2, studlab, data = raw3, sm = "OR",
                reference.group = "A", common = FALSE)
trt3 <- setdiff(net3$trts, "A")
pars3 <- setNames(paste0("A:", trt3), paste0("theta_A", trt3))
nd3 <- wc_nma_data(net3)

fits3 <- list(
  netmeta_DL    = fit_netmeta(net3, "DL", pars3),
  netmeta_REML  = fit_netmeta(net3, "REML", pars3),
  netmeta_ML    = fit_netmeta(net3, "ML", pars3),
  rma.mv_common = fit_rma(nd3, pars3, "common"),
  wc_nma_common = fit_wc(nd3, pars3, "common"),
  rma.mv_design = fit_rma(nd3, pars3, "design"),
  wc_nma_design = fit_wc(nd3, pars3, "design")
)
dr3 <- read_draft(file.path(par_dir, "eg3-par.csv"), pars3,
                  setNames(as.list(names(pars3)), pars3))
if (!is.null(dr3)) fits3$draft_common <- dr3[[1]]
tab3 <- report(fits3, pars3,
  sprintf("Example 3 (star-shaped NMA, %d studies)", nrow(raw3)),
  list(c("netmeta_ML", "rma.mv_common"),
       c("rma.mv_common", "wc_nma_common"),
       c("wc_nma_common", "draft_common"),
       c("rma.mv_design", "wc_nma_design")))

# =====================================================================
# Save
# =====================================================================
out <- rbind(tab1, tab2, tab3)
write.csv(out, file.path(out_dir, "compare-estimates-nopb.csv"),
          row.names = FALSE)
cat("\nSaved:", file.path(out_dir, "compare-estimates-nopb.csv"), "\n")
