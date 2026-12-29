# =====================================================================
#
#  Example 3 (Turner et al., star-shaped NMA of antidepressants):
#  NMA estimates without publication bias from
#
#    (1) netmeta()              graph-theoretical NMA (Rucker, 2012),
#                               common tau by DL / REML / ML
#    (2) metafor::rma.mv()      contrast-based multivariate random-effects
#                               meta-analysis, ML; common tau and
#                               design-specific tau_d
#    (3) wc_nma_fit()           multivariate GLS with tau by ML
#                               (R/wc_nma.R; the model of the draft)
#    (4) nma.star.nopb()        function used for the draft
#                               (../../Application/nma.mle.nopb.R), if found
#
#  for (a) the full star network of published studies (12 drugs vs placebo)
#  and (b) the two designs used in the draft, A:G and A:I.
#
#  Effects follow the data: TE is the log OR of treat1 (A, placebo) vs
#  treat2, so theta_AX = TE(A vs X) = netmeta's TE.random["A", "X"].
#  All studies are two-arm, so the multivariate model has one contrast per
#  study and the methods differ only through the estimate of tau.
#
#  Run with this folder (nma-simulation/example) as the working directory.
# =====================================================================

rm(list = ls())
suppressPackageStartupMessages({
  library(netmeta)
  library(metafor)
})

wc_file <- "R/wc_nma.R"
old_file <- "example/Application/nma.mle.nopb.R" # optional
out_dir <- "results"
# dir.create(out_dir, showWarnings = FALSE)
source(wc_file)

raw <- read.csv("example/eg3-turner.csv", fileEncoding = "UTF-8-BOM")
pub <- raw[raw$z == 1, ] # published studies only

# ---------------------------------------------------------------------
# rma.mv: contrast-based model
#   TE_i = x_i' d + u_i + e_i,  d_X = mu_X - mu_A  (basic parameters),
#   x_i = e(treat1) - e(treat2),  e_i ~ N(0, seTE_i^2),
#   u_i ~ N(0, tau^2)  (common)  or  N(0, tau_d^2)  (by design)
# With two-arm studies only, the u_i are independent.
# ---------------------------------------------------------------------
fit_rma <- function(
  dat,
  ref = "A",
  tau = c("common", "design"),
  method = "ML"
) {
  tau <- match.arg(tau)
  trts <- c(ref, setdiff(sort(unique(c(dat$treat1, dat$treat2))), ref))
  X <- sapply(trts[-1], function(t) (dat$treat1 == t) - (dat$treat2 == t))
  X <- matrix(X, nrow(dat), dimnames = list(NULL, trts[-1]))
  dat$des <- paste(dat$treat1, dat$treat2, sep = ":")
  dat$id <- seq_len(nrow(dat))
  dat$X <- X
  fit1 <- function(ctrl) {
    if (tau == "common") {
      rma.mv(
        TE,
        seTE^2,
        mods = ~ X - 1,
        random = ~ 1 | id,
        data = dat,
        method = method,
        control = ctrl
      )
    } else {
      # one tau_d per design; a design with a single study has tau_d
      # fixed at 0 by rma.mv (not identifiable)
      rma.mv(
        TE,
        seTE^2,
        mods = ~ X - 1,
        random = ~ des | id,
        struct = "DIAG",
        data = dat,
        method = method,
        control = ctrl
      )
    }
  }
  m <- tryCatch(fit1(list()), error = function(e) NULL)
  if (is.null(m)) {
    # second try with another optimizer
    m <- tryCatch(
      fit1(list(optimizer = "optim", optmethod = "BFGS")),
      error = function(e) NULL
    )
  }
  if (is.null(m)) {
    warning("rma.mv (tau = '", tau, "') did not converge")
    nm <- paste0("theta_A", trts[-1])
    return(list(
      theta = setNames(rep(NA, length(nm)), nm),
      se = setNames(rep(NA, length(nm)), nm),
      tau = setNames(NA, "all"),
      loglik = NA
    ))
  }
  d <- drop(coef(m))
  names(d) <- sub("^X", "", names(d))
  se <- sqrt(diag(vcov(m)))
  taus <- if (tau == "common") {
    setNames(
      rep(sqrt(m$sigma2), length(unique(dat$des))),
      sort(unique(dat$des))
    )
  } else {
    setNames(sqrt(m$tau2), m$g.levels.f[[1]])
  }
  # theta_AX = mu_A - mu_X = -d_X
  list(
    theta = setNames(-d, paste0("theta_A", names(d))),
    se = setNames(se, paste0("theta_A", names(d))),
    tau = taus,
    loglik = as.numeric(logLik(m))
  )
}

# netmeta: theta_AX = TE.random["A", X]
fit_netmeta <- function(dat, method.tau) {
  net <- netmeta(
    TE,
    seTE,
    treat1,
    treat2,
    studlab,
    data = dat,
    sm = "OR",
    reference.group = "A",
    common = FALSE,
    method.tau = method.tau
  )
  trts <- setdiff(net$trts, "A")
  list(
    theta = setNames(net$TE.random["A", trts], paste0("theta_A", trts)),
    se = setNames(net$seTE.random["A", trts], paste0("theta_A", trts)),
    tau = net$tau,
    net = net
  )
}

# wc_nma_fit: multivariate GLS, tau by ML
fit_wc <- function(dat, tau) {
  nd <- wc_nma_data(dat[, c("studlab", "treat1", "treat2", "TE", "seTE")], "A")
  f <- wc_nma_fit(nd, tau)
  list(
    theta = setNames(-f$theta, paste0("theta_A", names(f$theta))),
    se = setNames(sqrt(diag(f$vcov)), paste0("theta_A", names(f$theta))),
    tau = f$tau,
    loglik = f$loglik
  )
}

# nma.star.nopb (draft): design coded 1, 2, ... in the order of the data
fit_old <- function(dat) {
  if (!file.exists(old_file)) {
    return(NULL)
  }
  env <- new.env()
  sys.source(old_file, envir = env)
  trts <- sort(unique(dat$treat2))
  d <- dat
  d$design <- match(d$treat2, trts)
  o <- env$nma.star.nopb(data = d, common.tau = TRUE)
  n <- length(trts)
  list(
    theta = setNames(o$par[1:n], paste0("theta_A", trts)),
    se = setNames(rep(NA, n), paste0("theta_A", trts)),
    tau = o$par[n + 1]
  )
}

compare <- function(dat, label) {
  fits <- list(
    netmeta_DL = fit_netmeta(dat, "DL"),
    netmeta_REML = fit_netmeta(dat, "REML"),
    netmeta_ML = fit_netmeta(dat, "ML"),
    rma.mv_ML_common = fit_rma(dat, tau = "common"),
    rma.mv_ML_design = fit_rma(dat, tau = "design"),
    wc_nma_ML_common = fit_wc(dat, "common"),
    wc_nma_ML_design = fit_wc(dat, "design")
  )
  old <- fit_old(dat)
  if (!is.null(old)) {
    fits$nma.star.nopb_ML <- old
  }
  pars <- names(fits$netmeta_DL$theta)
  est <- sapply(fits, function(f) f$theta[pars])
  se <- sapply(fits, function(f) f$se[pars])
  rownames(est) <- rownames(se) <- pars
  tau <- sapply(fits, function(f) {
    t <- unique(round(f$tau, 6))
    if (length(t) == 1) {
      sprintf("%.4f", t)
    } else {
      sprintf("%.3f-%.3f (by design)", min(t), max(t))
    }
  })
  cat("\n==================================================\n")
  cat(label, ":", nrow(dat), "studies,", length(pars), "comparisons with A\n")
  cat("==================================================\n")
  cat("\ntau:\n")
  print(tau, quote = FALSE)
  cat("\nEstimates theta_AX = log OR (A vs X):\n")
  print(round(est, 4))
  cat("\nStandard errors:\n")
  print(round(se, 4))
  # agreement of methods that fit the same model
  chk <- c(
    `netmeta_ML vs rma.mv_ML_common` = max(abs(
      est[, "netmeta_ML"] - est[, "rma.mv_ML_common"]
    )),
    `rma.mv_ML_common vs wc_nma_ML_common` = max(abs(
      est[, "rma.mv_ML_common"] - est[, "wc_nma_ML_common"]
    )),
    `rma.mv_ML_design vs wc_nma_ML_design` = max(abs(
      est[, "rma.mv_ML_design"] - est[, "wc_nma_ML_design"]
    ))
  )
  if (!is.null(old)) {
    chk["wc_nma_ML_common vs nma.star.nopb_ML"] <-
      max(abs(est[, "wc_nma_ML_common"] - est[, "nma.star.nopb_ML"]))
  }
  cat("\nMax abs difference in estimates:\n")
  print(signif(chk, 3))
  long <- data.frame(
    data = label,
    parameter = rep(pars, ncol(est)),
    method = rep(colnames(est), each = length(pars)),
    estimate = as.vector(est),
    se = as.vector(se),
    tau = rep(tau, each = length(pars))
  )
  # per-design tau from the design-specific fits
  tau_d <- data.frame(
    data = label,
    design = names(fits$wc_nma_ML_design$tau),
    n = as.vector(table(paste(dat$treat1, dat$treat2, sep = ":"))[
      names(fits$wc_nma_ML_design$tau)
    ]),
    wc_nma = fits$wc_nma_ML_design$tau,
    rma.mv = fits$rma.mv_ML_design$tau[names(fits$wc_nma_ML_design$tau)]
  )
  list(est = est, se = se, tau = tau, long = long, tau_d = tau_d, check = chk)
}

# (a) full star network of published studies
res_all <- compare(pub, "Example 3, all designs")
# (b) designs used in the draft
res_gi <- compare(pub[pub$treat2 %in% c("G", "I"), ], "Example 3, A:G and A:I")

cat("\nDesign-specific tau (ML):\n")
print(rbind(res_all$tau_d, res_gi$tau_d), row.names = FALSE, digits = 4)

write.csv(
  rbind(res_all$long, res_gi$long),
  file.path(out_dir, "eg3-compare-estimates.csv"),
  row.names = FALSE
)
write.csv(
  rbind(res_all$tau_d, res_gi$tau_d),
  file.path(out_dir, "eg3-compare-tau-by-design.csv"),
  row.names = FALSE
)
