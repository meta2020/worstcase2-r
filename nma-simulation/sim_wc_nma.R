# =====================================================================
#
#  Simulation study: worst-case bounds (WCB) for publication bias in NMA
#  (draft: nma-v2.tex, Section 4)
#
#  Three treatments A, B, C. One population of studies is generated in the
#  designs {A,B}, {A,C}, {B,C} and {A,B,C}; each study is published or not
#  under one of three selection processes; the published studies are then
#  analysed as
#      full NMA     : designs A:B, A:C, B:C, A:B:C
#      pairwise NMA : designs A:B, A:C, B:C        (three-arm studies dropped)
#      star NMA     : designs A:B, A:C             (B:C and A:B:C dropped)
#  so that the three networks share the same population in each replicate.
#
#  Selection processes (design by design, calibrated to p_d = p_target):
#    heckman : Z = g0 + g1 / sbar + delta,  corr(delta, ebar) = rho, ebar =
#              standardised sum of the standardised within-study errors
#              (published if Z > 0; satisfies Assumption 1)
#    ttype   : Z = b0 + b1 * t + xi,         t = (1' y) / sqrt(1' V 1)
#              (may violate Assumption 1)
#    hedges  : P(published) = 0.9 / 0.7 / 0.4 for one-sided P-value of t
#              < 0.025 / in [0.025, 0.05) / >= 0.05 (not calibrated)
#  where, for a study with contrasts y (vs the design baseline) and
#  within-study covariance V, sbar = sqrt(tr(V) / m) and eps = within-study
#  errors standardised by their SDs.
#
#  For each replicate and network: MLE of theta from the published studies
#  and from the population, WCB under (C3#) with p_d = proportion published
#  in design d, and the closed-form bound (Proposition 1),
#  for theta^AB = mu_B - mu_A, theta^AC = mu_C - mu_A, theta^BC = mu_C - mu_B.
#
#  Usage (from the nma-simulation folder):
#      Rscript sim_wc_nma.R            # full study
#      Rscript sim_wc_nma.R quick      # small check: 2 scenarios, 4 replicates
#  Run time per replicate at K = 2000 (one core, all three networks):
#      small population   ~4 s
#      moderate population ~17 s
#  i.e. about 120 core-hours for the 40 scenarios x 1000 replicates.
#  Scenarios can be run separately: set `only` below.
#  Results go to results-sim/: one .rds per scenario (replicate level) and
#  sim_summary.csv (performance measures).
#
#  Requires: Matrix, ECOSolveR, qrng (as R/wc_nma.R); parallel (base R).
# =====================================================================

args <- commandArgs(trailingOnly = TRUE)
QUICK <- "quick" %in% args

# folder of this script (works with Rscript and with source())
.this_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) {
    return(dirname(normalizePath(f)))
  }
  if (!is.null(sys.frames()[[1]]$ofile)) {
    return(dirname(sys.frames()[[1]]$ofile))
  }
  getwd()
}
SIM_DIR <- .this_dir()
WC_FILE <- file.path(SIM_DIR, "R", "wc_nma.R")
OUT_DIR <- file.path(SIM_DIR, if (QUICK) "results-sim-quick" else "results-sim")
source(WC_FILE)

TRTS <- c("A", "B", "C")
DESIGNS <- c("A:B", "A:C", "B:C", "A:B:C")
NETWORKS <- list(
  full = c("A:B", "A:C", "B:C", "A:B:C"),
  pairwise = c("A:B", "A:C", "B:C"),
  star = c("A:B", "A:C")
)


# contrasts on the basic parameters (mu_BA = mu_B - mu_A, mu_CA = mu_C - mu_A)
CONTRASTS <- rbind("B:A" = c(1, 0), "C:A" = c(0, 1), "C:B" = c(-1, 1))
LABELS <- c("B:A" = "AB", "C:A" = "AC", "C:B" = "BC")

# =====================================================================
# 1. Settings
# =====================================================================

settings <- list(
  R = 1000, # replicates per scenario
  K = 2000, # Sobol points
  p_target = 0.6, # marginal publication probability per design
  s_med = 0.4, # median of the arm-level SD factor
  s_sd = 0.5, # SD of log(arm-level SD factor)
  rho = 0.8, # Heckman: corr(delta, eps)
  tau_method = "design",
  n_pilot = 2e5, # studies per design for the calibration
  cores = max(1, parallel::detectCores() - 1),
  seed = 2026
)

sizes <- list(
  small = c("A:B" = 10, "A:C" = 10, "B:C" = 5, "A:B:C" = 5),
  moderate = c("A:B" = 30, "A:C" = 30, "B:C" = 15, "A:B:C" = 15)
)
effects <- list(E1 = c(AB = 0.4, AC = 0.6), E2 = c(AB = 0, AC = 0))

# core factorial: selection x strength x effect x size x tau
sel_levels <- rbind(
  data.frame(selection = "heckman", strength = 0.3),
  data.frame(selection = "ttype", strength = c(0.5, 3)),
  data.frame(selection = "hedges", strength = NA)
)
grid <- merge(
  sel_levels,
  expand.grid(
    effect = names(effects),
    size = names(sizes),
    tau = c(0.2, 0.5),
    pb_in = "all",
    stringsAsFactors = FALSE
  )
)
# extra: selection in design A:C only (other designs fully published)
grid <- rbind(
  grid,
  data.frame(
    selection = "heckman",
    strength = 0.3,
    expand.grid(
      effect = "E1",
      size = names(sizes),
      tau = c(0.2, 0.5),
      pb_in = "A:C",
      stringsAsFactors = FALSE
    )
  )
)
grid <- grid[
  order(
    grid$pb_in != "all",
    grid$selection,
    grid$strength,
    grid$effect,
    grid$size,
    grid$tau
  ),
]
grid$scenario <- seq_len(nrow(grid))
rownames(grid) <- NULL

only <- NULL # e.g. only <- 1:10 to run a subset
if (!is.null(only)) {
  grid <- grid[grid$scenario %in% only, ]
}

if (QUICK) {
  settings$R <- 4
  settings$K <- 500
  settings$n_pilot <- 2e4
  settings$cores <- 1
  grid <- grid[
    grid$selection %in%
      c("heckman", "hedges") &
      grid$effect == "E1" &
      grid$size == "small" &
      grid$tau == 0.5 &
      grid$pb_in == "all",
  ]
}

# =====================================================================
# 2. Data generation
# =====================================================================

.Gam <- function(m) (diag(m) + matrix(1, m, m)) / 2

#' Generate n studies of one design: contrasts vs the design baseline,
#' within-study covariance from arm-level variances, standardised
#' within-study errors (for the Heckman-type process).
#'   v_t = (s_t^2) / 2,  s_t ~ LN(log s_med, s_sd^2)  for each arm t,
#'   V = diag(v_others) + v_base 11',  y = X' theta + u + e,
#'   u ~ N(0, tau^2 Gamma),  e ~ N(0, V)
gen_design <- function(n, design, theta, tau, st) {
  arms <- strsplit(design, ":", fixed = TRUE)[[1]]
  m <- length(arms) - 1
  mu <- c(A = 0, B = theta[["AB"]], C = theta[["AC"]])
  mean_y <- mu[arms[-1]] - mu[arms[1]]
  out <- vector("list", n)
  for (i in seq_len(n)) {
    v <- (stats::rlnorm(m + 1, log(st$s_med), st$s_sd))^2 / 2
    V <- diag(v[-1], m) + v[1]
    u <- drop(t(chol(tau^2 * .Gam(m) + 1e-12 * diag(m))) %*% rnorm(m))
    Lv <- t(chol(V))
    e0 <- rnorm(m)
    e <- drop(Lv %*% e0)
    out[[i]] <- list(
      design = design,
      arms = arms,
      m = m,
      y = drop(mean_y + u + e),
      V = V,
      eps = e / sqrt(diag(V)) # standardised within-study errors
    )
  }
  out
}

#' Selection-process covariates of a study
.sbar <- function(st) sqrt(sum(diag(st$V)) / st$m)
.tstat <- function(st) sum(st$y) / sqrt(sum(st$V))

#' Publication indicator. par: list(selection, strength, intercept, rho)
publish <- function(studies, par) {
  vapply(
    studies,
    function(st) {
      if (par$selection == "heckman") {
        # delta = rho * ebar + sqrt(1 - rho^2) * eta, ebar = standardised sum of
        # the standardised within-study errors (= eps for a two-arm study)
        R <- cov2cor(st$V)
        ebar <- sum(st$eps) / sqrt(sum(R))
        delta <- par$rho * ebar + sqrt(1 - par$rho^2) * rnorm(1)
        (par$intercept + par$strength / .sbar(st) + delta) > 0
      } else if (par$selection == "ttype") {
        (par$intercept + par$strength * .tstat(st) + rnorm(1)) > 0
      } else if (par$selection == "hedges") {
        pv <- stats::pnorm(-.tstat(st)) # one-sided
        w <- if (pv < 0.025) {
          0.9
        } else if (pv < 0.05) {
          0.7
        } else {
          0.4
        }
        stats::runif(1) < w
      } else if (par$selection == "none") {
        TRUE
      } else {
        stop("unknown selection process")
      }
    },
    logical(1)
  )
}

#' Intercept giving P(published) = p_target in one design, from a pilot
#' population (the probability is integrated analytically over delta / xi)
calibrate <- function(design, sc, st) {
  if (sc$selection == "hedges") {
    return(NA_real_)
  }
  set.seed(st$seed + 7)
  pil <- gen_design(st$n_pilot, design, effects[[sc$effect]], sc$tau, st)
  x <- if (sc$selection == "heckman") {
    sc$strength / vapply(pil, .sbar, 0)
  } else {
    sc$strength * vapply(pil, .tstat, 0)
  }
  f <- function(a) mean(stats::pnorm(a + x)) - st$p_target
  stats::uniroot(f, c(-50, 50), tol = 1e-8)$root
}

# =====================================================================
# 3. Analysis of one network
# =====================================================================

#' Studies -> data frame for wc_nma_data (all pairwise comparisons, so that
#' the within-study covariance of three-arm studies is reconstructed exactly)
to_pairwise <- function(studies) {
  rows <- list()
  for (i in seq_along(studies)) {
    st <- studies[[i]]
    a <- st$arms
    # contrasts vs baseline
    for (j in seq_len(st$m)) {
      rows[[length(rows) + 1]] <- data.frame(
        studlab = paste0("s", i),
        treat1 = a[j + 1],
        treat2 = a[1],
        TE = st$y[j],
        seTE = sqrt(st$V[j, j])
      )
    }
    if (st$m == 2) {
      rows[[length(rows) + 1]] <- data.frame(
        studlab = paste0("s", i),
        treat1 = a[3],
        treat2 = a[2],
        TE = st$y[2] - st$y[1],
        seTE = sqrt(st$V[1, 1] + st$V[2, 2] - 2 * st$V[1, 2])
      )
    }
  }
  do.call(rbind, rows)
}

.connected <- function(designs_present) {
  # A:B and A:C (or A:B:C) connect all three treatments; B:C needs A:B or A:C
  edges <- unique(unlist(lapply(strsplit(designs_present, ":"), function(a) {
    apply(utils::combn(a, 2), 2, paste, collapse = "")
  })))
  hasAB <- "AB" %in% edges
  hasAC <- "AC" %in% edges
  hasBC <- "BC" %in% edges
  (hasAB + hasAC + hasBC) >= 2
}

#' Analyse one network: returns one row per contrast
analyse_network <- function(pub, pop, p_d, theta, pts, st, network) {
  truth <- c(theta[["AB"]], theta[["AC"]], theta[["AC"]] - theta[["AB"]])
  na_rows <- data.frame(
    network = network,
    contrast = LABELS,
    truth = truth,
    valid = FALSE
  )
  dpub <- unique(vapply(pub, `[[`, "", "design"))
  if (!.connected(dpub)) {
    return(na_rows)
  }
  res <- tryCatch(
    {
      nd <- wc_nma_data(to_pairwise(pub), reference.group = "A")
      fit <- wc_nma_fit(nd, tau = st$tau_method)
      ndp <- wc_nma_data(to_pairwise(pop), reference.group = "A")
      fitp <- wc_nma_fit(ndp, tau = st$tau_method)
      pv <- p_d[nd$designs]
      out <- list()
      for (cc in rownames(CONTRASTS)) {
        cvec <- CONTRASTS[cc, ]
        su <- wc_nma_setup(nd, fit, cvec, pts)
        bb <- wc_nma_bias(su, pv, separate = TRUE, constraint = "A3#")
        cf <- wc_nma_closed(su, pv)
        se <- sqrt(drop(t(cvec) %*% fit$vcov %*% cvec))
        row <- data.frame(
          network = network,
          contrast = LABELS[[cc]],
          truth = truth[LABELS[[cc]] == LABELS],
          valid = TRUE,
          est = su$est,
          se = se,
          est_pop = sum(cvec * fitp$theta),
          bias_min = bb$umin,
          bias_max = bb$umax,
          cf_bound = cf$bound,
          cf_sharp = cf$sharp,
          lp_status = all(bb$status == 0)
        )
        out[[cc]] <- row
      }
      do.call(rbind, out)
    },
    error = function(e) {
      na_rows$error <- conditionMessage(e)
      na_rows
    }
  )
  res
}

# =====================================================================
# 4. One replicate
# =====================================================================

one_rep <- function(r, sc, intercepts, pts, st) {
  set.seed(st$seed + 1e5 * sc$scenario + r)
  theta <- effects[[sc$effect]]
  S_d <- sizes[[sc$size]]
  pop <- pub <- list()
  for (d in DESIGNS) {
    stud <- gen_design(S_d[[d]], d, theta, sc$tau, st)
    sel_d <- if (sc$pb_in == "all" || sc$pb_in == d) sc$selection else "none"
    z <- publish(
      stud,
      list(
        selection = sel_d,
        strength = sc$strength,
        intercept = intercepts[[d]],
        rho = st$rho
      )
    )
    pop <- c(pop, stud)
    pub <- c(pub, stud[z])
  }
  dz <- vapply(pub, `[[`, "", "design")
  n_pub <- table(factor(dz, levels = DESIGNS))
  p_d <- setNames(as.numeric(n_pub) / S_d[DESIGNS], DESIGNS)
  out <- list()
  for (nw in names(NETWORKS)) {
    keep <- NETWORKS[[nw]]
    a <- analyse_network(
      pub[dz %in% keep],
      pop[vapply(pop, `[[`, "", "design") %in% keep],
      p_d,
      theta,
      pts,
      st,
      nw
    )
    a$rep <- r
    a$p_real <- sum(n_pub[keep]) / sum(S_d[keep])
    out[[nw]] <- a
  }
  res <- do.call(
    rbind,
    lapply(out, function(x) {
      x[setdiff(Reduce(union, lapply(out, names)), names(x))] <- NA
      x
    })
  )
  attr(res, "p_d") <- p_d
  res
}

# =====================================================================
# 5. Performance measures
# =====================================================================

summarise_scenario <- function(rr, sc) {
  rr <- rr[rr$valid %in% TRUE, ]
  if (!nrow(rr)) {
    return(NULL)
  }
  rr$adj_L <- rr$est - rr$bias_max
  rr$adj_U <- rr$est - rr$bias_min
  z <- stats::qnorm(0.975)
  agg <- split(rr, list(rr$network, rr$contrast), drop = TRUE)
  out <- lapply(agg, function(x) {
    cp <- function(L, U) mean(L <= x$truth & x$truth <= U)
    d <- data.frame(
      network = x$network[1],
      contrast = x$contrast[1],
      truth = x$truth[1],
      n_valid = nrow(x),
      PB = mean(x$est - x$truth), # publication bias of MLE
      bias_pop = mean(x$est_pop - x$truth), # population MLE (no PB)
      sd_est = stats::sd(x$est),
      CP_naive = cp(x$est - z * x$se, x$est + z * x$se),
      WCB_width = mean(x$adj_U - x$adj_L),
      WCB_CP = cp(x$adj_L, x$adj_U),
      # does the WCB contain the realised bias est - theta (finite sample)?
      WCB_covers_bias = mean(
        x$bias_min <= x$est - x$truth &
          x$est - x$truth <= x$bias_max
      ),
      CF_width = mean(2 * x$cf_bound),
      LP_vs_CF = mean((x$bias_max - x$bias_min) / 2 - x$cf_bound),
      p_real = mean(x$p_real)
    )
    d$MCSE_CP <- sqrt(0.95 * 0.05 / nrow(x))
    d
  })
  cbind(
    sc[
      rep(1, length(out)),
      c("scenario", "selection", "strength", "effect", "size", "tau", "pb_in")
    ],
    do.call(rbind, out),
    row.names = NULL
  )
}

# =====================================================================
# 6. Run
# =====================================================================

run_simulation <- function(grid, st) {
  dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
  pts <- list(
    "1" = make_points_nma(st$K, 1, "sobol", 2000),
    "2" = make_points_nma(st$K, 2, "sobol", 2000)
  )
  cl <- NULL
  if (st$cores > 1) {
    cl <- parallel::makeCluster(st$cores)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterExport(cl, c("WC_FILE"), envir = globalenv())
    parallel::clusterEvalQ(cl, source(WC_FILE))
    parallel::clusterExport(
      cl,
      c(
        "DESIGNS",
        "NETWORKS",
        "CONTRASTS",
        "LABELS",
        "effects",
        "sizes",
        ".Gam",
        "gen_design",
        ".sbar",
        ".tstat",
        "publish",
        "to_pairwise",
        ".connected",
        "analyse_network",
        "one_rep"
      ),
      envir = globalenv()
    )
  }
  summ <- list()
  for (k in seq_len(nrow(grid))) {
    sc <- grid[k, ]
    t0 <- Sys.time()
    intercepts <- setNames(
      vapply(DESIGNS, calibrate, 0, sc = sc, st = st),
      DESIGNS
    )
    reps <- if (is.null(cl)) {
      lapply(
        seq_len(st$R),
        one_rep,
        sc = sc,
        intercepts = intercepts,
        pts = pts,
        st = st
      )
    } else {
      parallel::parLapplyLB(
        cl,
        seq_len(st$R),
        one_rep,
        sc = sc,
        intercepts = intercepts,
        pts = pts,
        st = st
      )
    }
    p_d <- do.call(rbind, lapply(reps, attr, "p_d"))
    rr <- do.call(rbind, reps)
    saveRDS(
      list(
        scenario = sc,
        settings = st,
        intercepts = intercepts,
        p_d = p_d,
        reps = rr
      ),
      file.path(OUT_DIR, sprintf("scenario_%02d.rds", sc$scenario))
    )
    s <- summarise_scenario(rr, sc)
    if (!is.null(s)) {
      s$p_AB <- mean(p_d[, "A:B"])
      s$p_AC <- mean(p_d[, "A:C"])
      s$p_BC <- mean(p_d[, "B:C"])
      s$p_ABC <- mean(p_d[, "A:B:C"])
    }
    summ[[k]] <- s
    utils::write.csv(
      do.call(rbind, summ),
      file.path(OUT_DIR, "sim_summary.csv"),
      row.names = FALSE
    )
    cat(sprintf(
      "scenario %2d/%d (%s, %s, %s, %s, tau=%.1f, PB in %s): %.1f min\n",
      k,
      nrow(grid),
      sc$selection,
      format(sc$strength),
      sc$effect,
      sc$size,
      sc$tau,
      sc$pb_in,
      as.numeric(difftime(Sys.time(), t0, units = "mins"))
    ))
  }
  do.call(rbind, summ)
}

utils::write.csv(
  grid,
  file.path(
    {
      dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
      OUT_DIR
    },
    "scenarios.csv"
  ),
  row.names = FALSE
)
summary_all <- run_simulation(grid, settings)
print(
  summary_all[, c(
    "scenario",
    "selection",
    "network",
    "contrast",
    "PB",
    "WCB_width",
    "WCB_CP",
    "CP_naive",
    "p_real"
  )],
  digits = 3
)
