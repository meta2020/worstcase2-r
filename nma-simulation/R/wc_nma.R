# =====================================================================
#
#  Worst-case bounds (WCB) for publication bias in network meta-analysis
#  (draft: nma-v2.tex, Sections 2-3)
#
#  General network: P treatments; designs d = 1, ..., D with any number of
#  arms. Study i of design d reports the m_d = #T_d - 1 contrasts against the
#  baseline treatment of the design,
#      y_di ~ N_{m_d}(X_d' theta, Sigma_di),  Sigma_di = V_di + tau_d^2 Gamma_{m_d},
#  Gamma_m = (I_m + 1 1') / 2, theta = basic parameters (vs the reference).
#
#  Bias of a contrast c'theta (eq. (10) of the draft):
#      c'b = sum_d q_d h_d' A_d,   h_d = X_d' M c,  M = Wbar^{-1}.
#  Monte Carlo + reparameterisation r_ik = p_ik / p_i, w_i = 1 / p_i:
#      bias bound  = LP   (separates into one LP per design)
#      worst-case CI limits = SOCP (as in R/wc-gen.R; wc_nma_ci(), not used
#      by wc_nma(), which reports the simple CI: bias-adjusted range +/- z SE)
#  Monotonicity (Assumption 1): within design d, p_i is non-increasing in
#      g_d(Sigma_di) = sum_j omega_j (Sigma_di)_jj   (equal weights by default)
#  Constraint on the marginal selection probability p_d of each design:
#      "A3#": n_d^{-1} sum_{i in G_d} 1/p_i = 1/p_d  (default; imposed as <=,
#             same optimum) -> linear in w: LP / SOCP, global optimum
#      "A3" : n_d^{-1} sum_{i in G_d} p_i  >= p_d    (Zhou et al., 2024)
#             -> not convex in w: convex-concave procedure (CCP), local optimum
#
#  netmeta interface: wc_nma() accepts
#    - a netmeta object (netmeta::netmeta()),
#    - a pairwise object (meta::pairwise()), or
#    - a data frame with columns studlab, treat1, treat2, TE, seTE
#  Effects follow the netmeta convention: TE is the effect of treat1 vs treat2,
#  and comparison "B:A" is mu_B - mu_A, which is netmeta's TE.random["B", "A"].
#  Multi-arm studies must supply all pairwise comparisons (as netmeta requires);
#  the within-study covariance of the contrasts is reconstructed from them.
#
#  Requires: Matrix, ECOSolveR; qrng for points = "sobol"; netmeta optional.
# =====================================================================

# ---------------------------------------------------------------------
# 1. Data: from netmeta / pairwise / data frame to study-level contrasts
# ---------------------------------------------------------------------

.Gamma <- function(m) {
  G <- matrix(0.5, m, m)
  diag(G) <- 1
  G
}

#' Study-level contrast data of a network
#'   x               : netmeta object, pairwise object, or data frame with
#'                     studlab, treat1, treat2, TE, seTE
#'   reference.group : reference treatment (default: that of the netmeta object,
#'                     otherwise the first treatment in alphabetical order)
#'   rho_w           : within-study correlation of the contrasts of multi-arm
#'                     studies. NULL (default) reconstructs the covariance from
#'                     all pairwise comparisons, as netmeta does; a number
#'                     (e.g. 0, as in Mavridis et al., 2014) fixes the
#'                     correlation, and then only the comparisons with the
#'                     baseline arm are needed
#' Returns a list with the treatments (reference first), the designs and, for
#' each study, y (contrasts vs the design baseline), V (within-study
#' covariance), X ((P-1) x m design matrix) and the design label.
wc_nma_data <- function(x, reference.group = NULL, rho_w = NULL) {
  if (inherits(x, "netmeta")) {
    dat <- data.frame(
      studlab = as.character(x$studlab),
      treat1 = as.character(x$treat1),
      treat2 = as.character(x$treat2),
      TE = x$TE,
      seTE = x$seTE,
      stringsAsFactors = FALSE
    )
    if (
      is.null(reference.group) &&
        !is.null(x$reference.group) &&
        nzchar(x$reference.group)
    ) {
      reference.group <- x$reference.group
    }
  } else {
    need <- c("studlab", "treat1", "treat2", "TE", "seTE")
    if (!all(need %in% names(x))) {
      stop(
        "x must be a netmeta object or have columns ",
        paste(need, collapse = ", ")
      )
    }
    dat <- data.frame(
      studlab = as.character(x$studlab),
      treat1 = as.character(x$treat1),
      treat2 = as.character(x$treat2),
      TE = x$TE,
      seTE = x$seTE,
      stringsAsFactors = FALSE
    )
  }
  dat <- dat[is.finite(dat$TE) & is.finite(dat$seTE), , drop = FALSE]
  trts <- sort(unique(c(dat$treat1, dat$treat2)))
  if (is.null(reference.group)) {
    reference.group <- trts[1]
  }
  if (!reference.group %in% trts) {
    stop("reference.group '", reference.group, "' is not in the network")
  }
  trts <- c(reference.group, setdiff(trts, reference.group))
  P <- length(trts)
  ev <- function(t) {
    v <- numeric(P - 1)
    j <- match(t, trts)
    if (j > 1) {
      v[j - 1] <- 1
    }
    v
  }
  studies <- unique(dat$studlab)
  out <- vector("list", length(studies))
  for (s in seq_along(studies)) {
    ds <- dat[dat$studlab == studies[s], , drop = FALSE]
    arms <- unique(c(ds$treat1, ds$treat2))
    arms <- arms[order(match(arms, trts))]
    base <- arms[1]
    oth <- arms[-1]
    m <- length(oth)
    # TE(a vs b) = mu_a - mu_b and its variance
    get <- function(a, b) {
      k <- which(ds$treat1 == a & ds$treat2 == b)
      if (length(k)) {
        return(c(ds$TE[k[1]], ds$seTE[k[1]]^2))
      }
      k <- which(ds$treat1 == b & ds$treat2 == a)
      if (length(k)) {
        return(c(-ds$TE[k[1]], ds$seTE[k[1]]^2))
      }
      c(NA, NA)
    }
    yv <- t(vapply(oth, function(j) get(j, base), numeric(2)))
    if (anyNA(yv)) {
      stop("study '", studies[s], "': comparison with the baseline arm missing")
    }
    V <- diag(yv[, 2], m)
    if (m > 1 && !is.null(rho_w)) {
      V <- rho_w * sqrt(outer(yv[, 2], yv[, 2]))
      diag(V) <- yv[, 2]
    } else if (m > 1) {
      # Cov(y_j, y_k) = var of the baseline arm = (v_0j + v_0k - v_jk) / 2
      for (j in 1:(m - 1)) {
        for (k in (j + 1):m) {
          vjk <- get(oth[j], oth[k])[2]
          if (is.na(vjk)) {
            stop(
              "multi-arm study '",
              studies[s],
              "' must supply all ",
              "pairwise comparisons (",
              oth[j],
              " vs ",
              oth[k],
              " missing)"
            )
          }
          V[j, k] <- V[k, j] <- (yv[j, 2] + yv[k, 2] - vjk) / 2
        }
      }
      if (min(eigen(V, symmetric = TRUE, only.values = TRUE)$values) <= 0) {
        stop(
          "multi-arm study '",
          studies[s],
          "': inconsistent standard ",
          "errors (within-study covariance not positive definite)"
        )
      }
    }
    X <- matrix(
      vapply(oth, function(j) ev(j) - ev(base), numeric(P - 1)),
      P - 1,
      m
    )
    out[[s]] <- list(
      studlab = studies[s],
      arms = arms,
      design = paste(arms, collapse = ":"),
      m = m,
      y = yv[, 1],
      V = V,
      X = X
    )
  }
  designs <- unique(vapply(out, `[[`, "", "design"))
  n_arms <- vapply(strsplit(designs, ":", fixed = TRUE), length, 1L)
  designs <- designs[order(n_arms, designs)] # two-arm designs first
  list(
    studies = out,
    trts = trts,
    reference.group = reference.group,
    P = P,
    designs = designs,
    design = vapply(out, `[[`, "", "design"),
    n = length(out),
    n_d = table(factor(vapply(out, `[[`, "", "design"), levels = designs))
  )
}

# ---------------------------------------------------------------------
# 2. Random-effects NMA: GLS for theta, ML for tau (common or by design)
# ---------------------------------------------------------------------

.Sigma_nma <- function(nd, tau_d) {
  lapply(nd$studies, function(st) {
    st$V + tau_d[[st$design]]^2 * .Gamma(st$m)
  })
}

.gls_nma <- function(nd, Sig) {
  P1 <- nd$P - 1
  W <- matrix(0, P1, P1)
  Wy <- numeric(P1)
  nll <- 0
  Si <- lapply(Sig, solve)
  for (i in seq_len(nd$n)) {
    st <- nd$studies[[i]]
    W <- W + st$X %*% Si[[i]] %*% t(st$X)
    Wy <- Wy + drop(st$X %*% Si[[i]] %*% st$y)
  }
  if (rcond(W) < 1e-12) {
    stop("the network is not connected")
  }
  theta <- drop(solve(W, Wy))
  for (i in seq_len(nd$n)) {
    st <- nd$studies[[i]]
    r <- st$y - drop(crossprod(st$X, theta))
    nll <- nll +
      0.5 *
        (as.numeric(determinant(Sig[[i]])$modulus) +
          drop(t(r) %*% Si[[i]] %*% r))
  }
  list(theta = theta, W = W, nll = nll, Sinv = Si)
}

#' Fit the random-effects NMA with theta by GLS given tau
#'   tau = "netmeta": common tau of the netmeta object x (reproduces
#'                    netmeta's random-effects estimates)
#'         "design" : design-specific tau_d by ML (as in the draft)
#'         "common" : common tau by ML
#'         numeric  : fixed tau; length 1 (common) or named by design
#'                    (0 gives the common-effect model)
wc_nma_fit <- function(nd, tau = "design", x = NULL, tau_max = NULL) {
  D <- length(nd$designs)
  if (is.numeric(tau)) {
    tau_d <- if (length(tau) == 1) {
      setNames(rep(tau, D), nd$designs)
    } else {
      if (is.null(names(tau)) || !all(nd$designs %in% names(tau))) {
        stop(
          "a numeric tau of length > 1 must be named by design: ",
          paste(nd$designs, collapse = ", ")
        )
      }
      tau[nd$designs]
    }
    method <- "fixed"
  } else if (tau == "netmeta") {
    if (!inherits(x, "netmeta")) {
      stop("tau = 'netmeta' needs a netmeta object")
    }
    tau_d <- setNames(rep(x$tau, D), nd$designs)
    method <- paste0("netmeta (", x$method.tau, ")")
  } else {
    ys <- unlist(lapply(nd$studies, `[[`, "y"))
    if (is.null(tau_max)) {
      tau_max <- 5 * stats::sd(ys) + 1
    }
    f <- function(tv) {
      td <- if (tau == "common") {
        setNames(rep(tv, D), nd$designs)
      } else {
        setNames(tv, nd$designs)
      }
      .gls_nma(nd, .Sigma_nma(nd, td))$nll
    }
    if (tau == "common") {
      o <- stats::optimize(f, c(0, tau_max))
      tau_d <- setNames(rep(o$minimum, D), nd$designs)
    } else if (tau == "design") {
      o <- stats::optim(
        rep(0.1, D),
        f,
        method = "L-BFGS-B",
        lower = 0,
        upper = tau_max
      )
      tau_d <- setNames(o$par, nd$designs)
    } else {
      stop("tau must be 'netmeta', 'design', 'common' or numeric")
    }
    method <- paste0("ML (", tau, ")")
  }
  Sig <- .Sigma_nma(nd, tau_d)
  g <- .gls_nma(nd, Sig)
  names(g$theta) <- nd$trts[-1]
  list(
    theta = g$theta, # mu_j - mu_ref, j = 2, ..., P
    tau = tau_d,
    tau_method = method,
    Sigma = Sig,
    Sinv = g$Sinv,
    W = g$W, # sum_i X_i Sigma_i^{-1} X_i'
    vcov = solve(g$W),
    loglik = -g$nll
  )
}

# ---------------------------------------------------------------------
# 3. Point sets: sum w z = 0 and sum w z z' = I exactly, one per dimension m
# ---------------------------------------------------------------------

make_points_nma <- function(K, m, type = c("sobol", "iid"), seed = 2000) {
  type <- match.arg(type)
  stopifnot(K %% 2 == 0)
  if (type == "sobol") {
    if (!requireNamespace("qrng", quietly = TRUE)) {
      stop("package 'qrng' is needed for points = 'sobol'")
    }
    U <- qrng::sobol(K / 2, d = m, randomize = "digital.shift", seed = seed)
    Z <- matrix(qnorm(U), K / 2, m)
  } else {
    set.seed(seed)
    Z <- matrix(rnorm(K / 2 * m), K / 2, m)
  }
  Z <- rbind(Z, -Z) # symmetrise -> mean exactly 0
  S <- crossprod(Z) / K
  e <- eigen(S, symmetric = TRUE)
  Z <- Z %*% (e$vectors %*% diag(1 / sqrt(e$values), m) %*% t(e$vectors))
  list(Z = Z, omega = rep(1 / K, K), type = type)
}

.msqrt_inv <- function(S) {
  e <- eigen(S, symmetric = TRUE)
  e$vectors %*% diag(1 / sqrt(e$values), nrow(S)) %*% t(e$vectors)
}

# ---------------------------------------------------------------------
# 4. Problem set-up for one contrast c (on the basic-parameter scale)
# ---------------------------------------------------------------------

#' cvec   : contrast vector of length P - 1 (basic parameters vs the reference)
#' pts    : named list of point sets, one per dimension m ("1", "2", ...)
#' weights: function(m) giving the weights omega_j of g_d (default equal)
#' Rows are sorted by design, then by g_d(Sigma_di) (ascending, so that w is
#' non-decreasing within each design).
wc_nma_setup <- function(nd, fit, cvec, pts, weights = NULL) {
  N <- nd$n
  a <- drop(solve(fit$W / N, cvec)) # M c,  M = Wbar^{-1}
  if (is.null(weights)) {
    weights <- function(m) rep(1, m)
  }
  grp <- match(nd$design, nd$designs)
  K <- nrow(pts[[1]]$Z)
  Dm <- matrix(0, N, K)
  g <- kappa <- numeric(N)
  hX <- vector("list", N)
  for (i in seq_len(N)) {
    st <- nd$studies[[i]]
    S <- fit$Sigma[[i]]
    hx <- drop(crossprod(st$X, a)) # X_i' M c
    h <- drop(.msqrt_inv(S) %*% hx) # Sigma_i^{-1/2} X_i' M c
    Dm[i, ] <- drop(pts[[as.character(st$m)]]$Z %*% h) # d_ik = h_i' z_k
    g[i] <- sum(weights(st$m) * diag(S))
    kappa[i] <- sqrt(sum(h^2))
    hX[[i]] <- hx
  }
  ord <- order(grp, g)
  list(
    D = Dm[ord, , drop = FALSE],
    omega = pts[[1]]$omega,
    N = N,
    K = K,
    idx = g[ord],
    group = grp[ord],
    G = length(nd$designs),
    designs = nd$designs,
    n_d = as.vector(nd$n_d),
    ord = ord,
    kappa = kappa[ord],
    hX = hX[ord],
    est = sum(cvec * fit$theta),
    cvec = cvec,
    c0 = 0
  )
}

# ---------------------------------------------------------------------
# 5. One conic solve with design-specific constraints
#   objective: sgn_u * ubar + coef_s * s   (minimised),  ubar = c' b_MC
#   variance = "conditional":   s^2 + (1/N) sum_i u_i^2            <= vbar
#   variance = "unconditional": s^2 + sum_g (n_g/N) ubar_g^2       <= vbar
#                               (stratified by design; = R/wc-gen.R if G = 1)
#   constraint on w, for each design g:  sum_{i in g} a4_i w_i <= h4_g
#     (A3#): a4_i = 1/n_g,              h4_g = 1/p_g
#     (A3) linearised at w^(t): a4_i = 1/(n_g w_t,i^2),
#                               h4_g = mean_g(2/w_t) - p_g
# ---------------------------------------------------------------------

.wc_conic_nma <- function(
  su,
  sgn_u,
  coef_s,
  a4,
  h4,
  with_cone = TRUE,
  variance = c("conditional", "unconditional"),
  tol = 1e-7,
  maxit = 500L,
  monotone = TRUE
) {
  variance <- match.arg(variance)
  N <- su$N
  K <- su$K
  om <- su$omega
  D <- su$D
  grp <- su$group
  gl <- sort(unique(grp))
  c0 <- if (is.null(su$c0)) 0 else su$c0
  nr <- N * K
  ir <- function(i) (i - 1) * K + seq_len(K)
  iw <- nr + seq_len(N)
  is <- nr + N + 1
  nx <- nr + N + 1

  rows <- list()
  cols <- list()
  vals <- list()
  h <- c()
  nrow_l <- 0
  add <- function(r, c, v) {
    rows[[length(rows) + 1]] <<- r
    cols[[length(cols) + 1]] <<- c
    vals[[length(vals) + 1]] <<- v
  }
  # (1) -r <= 0
  add(seq_len(nr), seq_len(nr), rep(-1, nr))
  h <- c(h, rep(0, nr))
  nrow_l <- nr
  # (2) r_ik - w_i <= 0
  rr <- nrow_l + seq_len(nr)
  add(rr, seq_len(nr), rep(1, nr))
  add(rr, rep(iw, each = K), rep(-1, nr))
  h <- c(h, rep(0, nr))
  nrow_l <- nrow_l + nr
  # (3) -w_i <= -1
  add(nrow_l + seq_len(N), iw, rep(-1, N))
  h <- c(h, rep(-1, N))
  nrow_l <- nrow_l + N
  # (4) one constraint per design: sum_{i in g} a4_i w_i <= h4_g
  for (j in seq_along(gl)) {
    ii <- which(grp == gl[j])
    add(rep(nrow_l + 1, length(ii)), iw[ii], a4[ii])
    h <- c(h, h4[j])
    nrow_l <- nrow_l + 1
  }
  # (5) monotone chain within each design: w_i <= w_{i+1}; ties -> equality
  if (monotone && N > 1) {
    for (i in seq_len(N - 1)) {
      if (grp[i] != grp[i + 1]) {
        next
      }
      add(rep(nrow_l + 1, 2), iw[c(i, i + 1)], c(1, -1))
      h <- c(h, 0)
      nrow_l <- nrow_l + 1
      if (isTRUE(all.equal(su$idx[i], su$idx[i + 1], tolerance = 1e-12))) {
        add(rep(nrow_l + 1, 2), iw[c(i, i + 1)], c(-1, 1))
        h <- c(h, 0)
        nrow_l <- nrow_l + 1
      }
    }
  }
  # (6) -s <= 0
  add(nrow_l + 1, is, -1)
  h <- c(h, 0)
  nrow_l <- nrow_l + 1
  l_dim <- nrow_l

  # ---- second-order cone:
  #   ||(2s, 2 u-terms, vbar + c0 - 1)|| <= vbar + c0 + 1
  q_dim <- NULL
  vgrad_c <- unlist(lapply(seq_len(N), ir))
  if (with_cone) {
    vgrad_v <- as.vector(om * t(D^2)) / N # i-major: d_ik^2 * omega / N
    base <- nrow_l
    add(rep(base + 1, nr), vgrad_c, -vgrad_v)
    h <- c(h, 1 + c0)
    add(base + 2, is, -2)
    h <- c(h, 0)
    if (variance == "conditional") {
      for (i in seq_len(N)) {
        add(rep(base + 2 + i, K), ir(i), -(2 / sqrt(N)) * om * D[i, ])
      }
      h <- c(h, rep(0, N))
      last <- base + 3 + N
      q_dim <- N + 3
    } else {
      # 2 sqrt(n_g / N) ubar_g,  ubar_g = (1/n_g) sum_{i in g} u_i
      for (j in seq_along(gl)) {
        ii <- which(grp == gl[j])
        ng <- length(ii)
        cc <- unlist(lapply(ii, ir))
        vv <- as.vector(om * t(D[ii, , drop = FALSE])) / ng
        add(rep(base + 2 + j, length(cc)), cc, -2 * sqrt(ng / N) * vv)
      }
      h <- c(h, rep(0, length(gl)))
      last <- base + 3 + length(gl)
      q_dim <- length(gl) + 3
    }
    add(rep(last, nr), vgrad_c, -vgrad_v)
    h <- c(h, -1 + c0)
  }
  G <- Matrix::sparseMatrix(
    i = unlist(rows),
    j = unlist(cols),
    x = unlist(vals),
    dims = c(length(h), nx)
  )
  # ---- equalities: sum_k omega_k r_ik = 1
  A <- Matrix::sparseMatrix(
    i = rep(seq_len(N), each = K),
    j = seq_len(nr),
    x = rep(om, N),
    dims = c(N, nx)
  )
  b <- rep(1, N)
  cobj <- numeric(nx)
  cobj[seq_len(nr)] <- sgn_u * as.vector(om * t(D)) / N
  cobj[is] <- coef_s
  dims <- list(
    l = l_dim,
    q = if (is.null(q_dim)) NULL else as.integer(q_dim),
    e = 0L
  )
  sol <- ECOSolveR::ECOS_csolve(
    c = cobj,
    G = G,
    h = h,
    dims = dims,
    A = A,
    b = b,
    control = ECOSolveR::ecos.control(
      maxit = maxit,
      feastol = tol,
      abstol = tol,
      reltol = tol,
      verbose = 0L
    )
  )
  x <- sol$x
  R <- matrix(x[seq_len(nr)], N, K, byrow = TRUE)
  u <- drop((R * D) %*% om)
  v <- drop((R * D^2) %*% om)
  ubar_g <- tapply(u, grp, mean)
  s_true <- if (variance == "conditional") {
    sqrt(max(mean(v - u^2), 0) + c0)
  } else {
    ng <- tapply(u, grp, length)
    sqrt(max(mean(v) - sum(ng / N * ubar_g^2), 0) + c0)
  }
  ubar <- mean(u)
  list(
    status = sol$retcodes[["exitFlag"]],
    infostring = sol$infostring,
    obj = sgn_u * ubar + coef_s * s_true,
    ubar = ubar,
    contrib = setNames(as.vector(tapply(u, grp, sum)) / N, su$designs[gl]),
    s = s_true,
    w = x[iw],
    R = R,
    iter = sol$retcodes[["iter"]]
  )
}

# ---------------------------------------------------------------------
# 6. Solve under (A3#) or (A3); p: one value per design (or recycled)
# ---------------------------------------------------------------------

.p_by_group <- function(su, p) {
  gl <- sort(unique(su$group))
  dn <- su$designs[gl]
  if (!is.null(names(p))) {
    if (!all(dn %in% names(p))) {
      stop("p must be named by design: ", paste(dn, collapse = ", "))
    }
    return(as.numeric(p[dn]))
  }
  if (length(p) == 1) {
    return(rep(p, length(gl)))
  }
  if (length(p) == su$G) {
    return(as.numeric(p[gl]))
  }
  stop("p must have length 1, one value per design, or be named by design")
}

#' Subproblem for the designs in `keep` (used for the design-by-design LP)
.su_subset <- function(su, keep) {
  ii <- which(su$group %in% keep)
  out <- su
  out$D <- su$D[ii, , drop = FALSE]
  out$N <- length(ii)
  out$idx <- su$idx[ii]
  out$group <- su$group[ii]
  out$kappa <- su$kappa[ii]
  out$hX <- su$hX[ii]
  out$ord <- su$ord[ii]
  out
}

wc_solve_nma <- function(
  su,
  p,
  sgn_u,
  coef_s,
  with_cone = TRUE,
  variance = c("conditional", "unconditional"),
  tol = 1e-7,
  maxit = 500L,
  monotone = TRUE,
  constraint = c("A3#", "A3"),
  ccp_maxit = 50L,
  ccp_tol = 1e-7,
  ccp_starts = c("A3#", "flat", "spike"),
  spike_m = NULL
) {
  variance <- match.arg(variance)
  constraint <- match.arg(constraint)
  N <- su$N
  grp <- su$group
  gl <- sort(unique(grp))
  pg <- .p_by_group(su, p)
  ng <- as.vector(table(factor(grp, levels = gl)))
  ng_row <- ng[match(grp, gl)]
  p_row <- pg[match(grp, gl)]
  solve1 <- function(a4, h4) {
    .wc_conic_nma(
      su,
      sgn_u,
      coef_s,
      a4 = a4,
      h4 = h4,
      with_cone = with_cone,
      variance = variance,
      tol = tol,
      maxit = maxit,
      monotone = monotone
    )
  }
  finish <- function(sol, iter = 0L, start = NA_character_) {
    sol$constraint <- constraint
    sol$mean_p <- tapply(1 / sol$w, grp, mean)
    sol$mean_w <- tapply(sol$w, grp, mean)
    sol$ccp_iter <- iter
    sol$ccp_start <- start
    sol
  }
  # ---- (A3#): one convex solve
  sol0 <- solve1(1 / ng_row, 1 / pg)
  if (constraint == "A3#") {
    return(finish(sol0))
  }
  # ---- (A3): convex-concave procedure, design by design linearisation
  ccp <- function(wt, start_sol, start_name) {
    best <- start_sol
    it <- 0L
    for (it in seq_len(ccp_maxit)) {
      wt <- pmax(wt, 1)
      a4 <- 1 / (ng_row * wt^2)
      h4 <- as.vector(tapply(2 / wt, grp, mean)) - pg
      sol <- solve1(a4, h4)
      if (sol$status < 0 || any(!is.finite(sol$w))) {
        break
      }
      improve <- if (is.null(best)) Inf else best$obj - sol$obj
      if (is.null(best) || sol$obj <= best$obj + 1e-10) {
        best <- sol
      }
      if (improve < ccp_tol) {
        break
      }
      wt <- sol$w
    }
    if (is.null(best)) {
      return(NULL)
    }
    finish(best, it, start_name)
  }
  ccp_starts <- match.arg(ccp_starts, several.ok = TRUE)
  res <- list(ccp(sol0$w, sol0, "A3#"))
  if ("flat" %in% ccp_starts) {
    res[[length(res) + 1]] <- ccp(1 / p_row, NULL, "flat")
  }
  if ("spike" %in% ccp_starts && any(pg < 1)) {
    # in every design: the m least precise studies get w = K (p_i = 1/K),
    # the others a common w chosen so that mean(1/w) = p_d
    W <- su$K
    ms <- if (is.null(spike_m)) {
      unique(pmax(1, c(1, 2, ceiling(N / 10), ceiling(N / 4))))
    } else {
      spike_m
    }
    for (m in ms) {
      w0 <- 1 / p_row
      ok <- FALSE
      for (j in seq_along(gl)) {
        ii <- which(grp == gl[j])
        mj <- min(m, ng[j] - 1)
        if (mj < 1 || pg[j] >= 1) {
          next
        }
        den <- ng[j] * pg[j] - mj / W
        if (den <= 0) {
          next
        }
        q <- (ng[j] - mj) / den
        if (q < 1 || q > W) {
          next
        }
        w0[ii] <- c(rep(q, ng[j] - mj), rep(W, mj))
        ok <- TRUE
      }
      if (ok) res[[length(res) + 1]] <- ccp(w0, NULL, paste0("spike", m))
    }
  }
  res <- Filter(Negate(is.null), res)
  res[[which.min(vapply(res, function(s) s$obj, numeric(1)))]]
}

# ---------------------------------------------------------------------
# 7. Worst-case quantities for one setting of p
# ---------------------------------------------------------------------

#' Bias bounds: min / max of c'b_MC.
#'   separate = TRUE solves one LP per design and adds the optima, which is
#'   exact because the LP separates across designs (Section 3.3 of the draft);
#'   the design-specific contributions are returned as contrib_min / contrib_max.
wc_nma_bias <- function(su, p, separate = TRUE, ...) {
  if (!separate) {
    lo <- wc_solve_nma(su, p, +1, 0, with_cone = FALSE, ...)
    hi <- wc_solve_nma(su, p, -1, 0, with_cone = FALSE, ...)
    return(list(
      umin = lo$ubar,
      umax = hi$ubar,
      contrib_min = lo$contrib,
      contrib_max = hi$contrib,
      status = c(lo$status, hi$status)
    ))
  }
  gl <- sort(unique(su$group))
  pg <- .p_by_group(su, p)
  cmin <- cmax <- setNames(numeric(length(gl)), su$designs[gl])
  st <- integer(0)
  for (j in seq_along(gl)) {
    sj <- .su_subset(su, gl[j])
    fac <- sj$N / su$N
    lo <- wc_solve_nma(sj, pg[j], +1, 0, with_cone = FALSE, ...)
    hi <- wc_solve_nma(sj, pg[j], -1, 0, with_cone = FALSE, ...)
    cmin[j] <- fac * lo$ubar
    cmax[j] <- fac * hi$ubar
    st <- c(st, lo$status, hi$status)
  }
  list(
    umin = sum(cmin),
    umax = sum(cmax),
    contrib_min = cmin,
    contrib_max = cmax,
    status = st
  )
}

#' Worst-case CI limits (SOCP under (A3#)):
#'   L = min(-ubar - kappa s), U = max(-ubar + kappa s), kappa = z / sqrt(N)
wc_nma_ci <- function(
  su,
  p,
  z = qnorm(0.975),
  sides = c("lower", "upper"),
  ...
) {
  kappa <- z / sqrt(su$N)
  lo <- hi <- NULL
  if ("lower" %in% sides) {
    lo <- wc_solve_nma(su, p, -1, -kappa, ...)
  }
  if ("upper" %in% sides) {
    hi <- wc_solve_nma(su, p, +1, -kappa, ...)
  }
  list(
    L = if (is.null(lo)) -Inf else -lo$ubar - kappa * lo$s,
    U = if (is.null(hi)) Inf else -hi$ubar + kappa * hi$s,
    status = c(
      if (is.null(lo)) NA else lo$status,
      if (is.null(hi)) NA else hi$status
    )
  )
}

#' Worst-case P-value for H0: c'theta = gamma0 (two-sided) or one-sided.
#' min |T| <= t  <=>  gamma0 lies in the CI built with z = t (bisection on t).
#' One-sided P-values >= 0.5 are reported as 0.5.
wc_nma_pvalue <- function(
  su,
  p,
  gamma0 = 0,
  alternative = c("two.sided", "greater", "less"),
  tmax = 20,
  tol = 1e-4,
  ...
) {
  alternative <- match.arg(alternative)
  a <- su$est - gamma0
  kap <- function(t) t / sqrt(su$N)
  side <- if (alternative == "two.sided") {
    if (a >= 0) "lower" else "upper"
  } else if (alternative == "greater") {
    "lower"
  } else {
    "upper"
  }
  inside <- function(t) {
    if (side == "lower") {
      lo <- wc_solve_nma(su, p, -1, -kap(t), ...)
      a + (-lo$ubar - kap(t) * lo$s) <= 0
    } else {
      hi <- wc_solve_nma(su, p, +1, -kap(t), ...)
      a + (-hi$ubar + kap(t) * hi$s) >= 0
    }
  }
  pfun <- if (alternative == "two.sided") {
    function(t) 2 * pnorm(-t)
  } else {
    function(t) pnorm(-t)
  }
  if (inside(0)) {
    return(list(Tmin = 0, P = if (alternative == "two.sided") 1 else 0.5))
  }
  lo <- 0
  hi <- tmax
  if (!inside(hi)) {
    return(list(Tmin = hi, P = pfun(hi)))
  }
  while (hi - lo > tol) {
    mid <- (lo + hi) / 2
    if (inside(mid)) hi <- mid else lo <- mid
  }
  list(Tmin = hi, P = pfun(hi))
}

#' Closed-form bound (Proposition 1 of the draft):
#'   |c'b| <= sum_d lambda(p_d) (1/n) sum_{i in G_d} kappa_i,
#'   kappa_i = || Sigma_i^{-1/2} X_i' M c ||.
#' Sharp for two-arm designs (then kappa_i = |h_d| / sigma_i); for multi-arm
#' designs it holds under the contrast-specific assumption of Section 3.5 and
#' is an approximation under Assumption 1.
#' Also returns, for two-arm designs, h_d and the evidence flow f_d = w_d h_d.
wc_nma_closed <- function(su, p) {
  lam <- function(p) dnorm(qnorm(p)) / p
  gl <- sort(unique(su$group))
  pg <- .p_by_group(su, p)
  out <- lapply(seq_along(gl), function(j) {
    ii <- which(su$group == gl[j])
    two_arm <- all(vapply(su$hX[ii], length, 1L) == 1L)
    hd <- if (two_arm) su$hX[[ii[1]]] else NA
    wd <- if (two_arm) sum((su$kappa[ii] / abs(hd))^2) / su$N else NA
    data.frame(
      design = su$designs[gl[j]],
      n_d = length(ii),
      p_d = pg[j],
      two_arm = two_arm,
      h_d = hd,
      flow = if (two_arm) wd * hd else NA,
      bound = lam(pg[j]) * sum(su$kappa[ii]) / su$N
    )
  })
  tab <- do.call(rbind, out)
  list(bound = sum(tab$bound), by_design = tab, sharp = all(tab$two_arm))
}

# ---------------------------------------------------------------------
# 8. Driver
# ---------------------------------------------------------------------

#' p scenarios that lower the publication probability of one design at a time
#'   designs: design labels (e.g. wc_nma_data(x)$designs);
#'   grid   : values of p for the design varied, the others fixed at `others`
wc_p_one_at_a_time <- function(
  designs,
  grid = seq(1, 0.2, by = -0.2),
  others = 1
) {
  rows <- list()
  for (d in designs) {
    for (g in grid) {
      p <- setNames(rep(others, length(designs)), designs)
      p[d] <- g
      rows[[length(rows) + 1]] <- p
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- paste0(rep(designs, each = length(grid)), "=", grid)
  out
}

.contrast_matrix <- function(nd, comparisons) {
  trts <- nd$trts
  P <- nd$P
  ev <- function(t) {
    v <- numeric(P - 1)
    j <- match(t, trts)
    if (is.na(j)) {
      stop("unknown treatment '", t, "'")
    }
    if (j > 1) {
      v[j - 1] <- 1
    }
    v
  }
  if (is.null(comparisons)) {
    # every pair, each written as "later:earlier" in the treatment order
    pr <- utils::combn(trts, 2)
    comparisons <- paste(pr[2, ], pr[1, ], sep = ":")
  }
  if (is.matrix(comparisons) && is.numeric(comparisons)) {
    if (ncol(comparisons) != P - 1) {
      stop("numeric contrasts need P - 1 = ", P - 1, " columns")
    }
    if (is.null(rownames(comparisons))) {
      rownames(comparisons) <- paste0("contrast", seq_len(nrow(comparisons)))
    }
    return(comparisons)
  }
  if (is.data.frame(comparisons) || is.matrix(comparisons)) {
    comparisons <- paste(comparisons[, 1], comparisons[, 2], sep = ":")
  }
  C <- t(vapply(
    comparisons,
    function(cmp) {
      tt <- strsplit(cmp, ":", fixed = TRUE)[[1]]
      if (length(tt) != 2) {
        stop("comparison '", cmp, "' must be 'treat1:treat2'")
      }
      ev(tt[1]) - ev(tt[2]) # effect of treat1 vs treat2 = mu_treat1 - mu_treat2
    },
    numeric(P - 1)
  ))
  rownames(C) <- comparisons
  C
}

#' Worst-case bounds for publication bias in NMA
#'
#' x            : netmeta object, pairwise object or data frame
#'                (studlab, treat1, treat2, TE, seTE)
#' comparisons  : "treat1:treat2" labels (effect of treat1 vs treat2, the
#'                netmeta convention), a two-column data frame of treatments,
#'                or a numeric matrix of contrasts (P - 1 columns);
#'                NULL = all pairs
#' p            : numeric vector -> common p for all designs, one scenario
#'                per value; or a matrix with one column per design (named by
#'                design label, e.g. "A:B") and one scenario per row, e.g.
#'                from wc_p_one_at_a_time()
#' rho_w        : within-study correlation of multi-arm contrasts (NULL =
#'                reconstructed from the pairwise comparisons; see wc_nma_data)
#' tau          : "netmeta" (default for a netmeta object; reproduces netmeta's
#'                random-effects estimates), "design" (ML by design, as in the
#'                draft), "common" (ML), or numeric
#' weights      : function(m) giving the weights of g_d for designs with m
#'                contrasts (default equal weights)
#' ci           : also compute the simple CI [adj_L - z se, adj_U + z se]
#'                (z = z_{alpha/2}, or z_alpha for a one-sided alternative)
#' pvalue       : also compute the worst-case P-value (SOCP)
#' separate     : bias LP solved design by design (exact; faster)
#' closed_form  : also report the closed-form bound of Proposition 1
#' ...          : further arguments to wc_solve_nma() (variance, tol, ccp_*)
#'
#' Output (one row per comparison and scenario), on the effect scale:
#'   est              : c'theta_hat (netmeta's TE.random[treat1, treat2] when
#'                      tau = "netmeta")
#'   bias_min/max     : worst-case bounds of the asymptotic bias c'b
#'   adj_L, adj_U     : bias-adjusted range [est - bias_max, est - bias_min]
#'   cf_bound         : closed-form bound of |c'b| (Proposition 1)
#'   se               : SE of est from the fitted model (no PB adjustment)
#'   n_ci_L, n_ci_U   : simple naive CI, adj_L - z se and adj_U + z se (if ci = TRUE)
#'   Tmin, P          : worst-case test statistic and P-value (if pvalue = TRUE)
#'   status.min/.max  : ECOS exit flag of the LP for bias_min / bias_max
#'                      (0 = optimal; otherwise the first nonzero flag over
#'                      the designs)
#'   sec              : computing time of the row in seconds (bounds, closed
#'                      form, CI, P-value; plus its share of the set-up of the
#'                      comparison)
#' attr(, "contrib"): design-specific contributions to bias_min / bias_max
#' attr(, "time_sec"): total computing time of wc_nma() in seconds
wc_nma <- function(
  x,
  comparisons = NULL,
  p = seq(1, 0.1, by = -0.1),
  reference.group = NULL,
  rho_w = NULL,
  tau = NULL,
  K = 2000,
  points = "sobol",
  seed = 2026,
  weights = NULL,
  constraint = c("A3#", "A3"),
  separate = TRUE,
  closed_form = TRUE,
  ci = FALSE,
  pvalue = FALSE,
  alpha = 0.05,
  alternative = c("two.sided", "greater", "less"),
  gamma0 = 0,
  variance = "conditional",
  verbose = FALSE,
  ...
) {
  t_start <- Sys.time()
  constraint <- match.arg(constraint)
  alternative <- match.arg(alternative)
  if (is.null(tau)) {
    tau <- if (inherits(x, "netmeta")) "netmeta" else "design"
  }
  nd <- wc_nma_data(x, reference.group, rho_w)
  fit <- wc_nma_fit(nd, tau, x = x)
  Cm <- .contrast_matrix(nd, comparisons)
  ms <- sort(unique(vapply(nd$studies, `[[`, 1L, "m")))
  pts <- setNames(
    lapply(ms, function(m) make_points_nma(K, m, points, seed)),
    as.character(ms)
  )
  # scenarios
  if (is.null(dim(p))) {
    Pm <- matrix(
      rep(p, each = length(nd$designs)),
      ncol = length(nd$designs),
      byrow = TRUE,
      dimnames = list(paste0("p=", p), nd$designs)
    )
  } else {
    Pm <- as.matrix(p)
    if (is.null(colnames(Pm)) || !all(nd$designs %in% colnames(Pm))) {
      stop(
        "p must have one column per design: ",
        paste(nd$designs, collapse = ", ")
      )
    }
    Pm <- Pm[, nd$designs, drop = FALSE]
    if (is.null(rownames(Pm))) {
      rownames(Pm) <- paste0("scenario", seq_len(nrow(Pm)))
    }
  }
  z <- if (alternative == "two.sided") {
    qnorm(1 - alpha / 2)
  } else {
    qnorm(1 - alpha)
  }
  sides <- switch(
    alternative,
    two.sided = c("lower", "upper"),
    greater = "lower",
    less = "upper"
  )
  out <- list()
  contrib <- list()
  for (cc in seq_len(nrow(Cm))) {
    t_su <- Sys.time()
    su <- wc_nma_setup(nd, fit, Cm[cc, ], pts, weights)
    sec_su <- as.numeric(difftime(Sys.time(), t_su, units = "secs")) / nrow(Pm)
    for (sc in seq_len(nrow(Pm))) {
      t0 <- Sys.time()
      pv_d <- setNames(Pm[sc, ], nd$designs)
      bb <- wc_nma_bias(
        su,
        pv_d,
        separate = separate,
        variance = variance,
        constraint = constraint,
        ...
      )
      row <- data.frame(
        comparison = rownames(Cm)[cc],
        scenario = rownames(Pm)[sc],
        constraint = constraint,
        tau = fit$tau_method,
        K = K,
        est = su$est,
        se = sqrt(drop(t(Cm[cc, ]) %*% fit$vcov %*% Cm[cc, ])),
        bias_min = bb$umin,
        bias_max = bb$umax,
        adj_L = su$est - bb$umax,
        adj_U = su$est - bb$umin,
        stringsAsFactors = FALSE
      )
      if (closed_form) {
        cf <- wc_nma_closed(su, pv_d)
        row$cf_bound <- cf$bound
        row$cf_sharp <- cf$sharp
      }
      if (ci) {
        # simple CI: bias-adjusted range widened by z * SE of the original
        # estimate (no selection-based variance; wc_nma_ci() is not used)
        row$n_ci_L <- if ("lower" %in% sides) row$adj_L - z * row$se else -Inf
        row$n_ci_U <- if ("upper" %in% sides) row$adj_U + z * row$se else Inf
      }
      if (pvalue) {
        pvl <- wc_nma_pvalue(
          su,
          pv_d,
          gamma0,
          alternative,
          variance = variance,
          constraint = constraint,
          ...
        )
        row$Tmin <- pvl$Tmin
        row$P <- pvl$P
      }
      st_lo <- bb$status[c(TRUE, FALSE)] # LPs for bias_min
      st_hi <- bb$status[c(FALSE, TRUE)] # LPs for bias_max
      row$status.min <- if (all(st_lo == 0)) 0L else st_lo[st_lo != 0][1]
      row$status.max <- if (all(st_hi == 0)) 0L else st_hi[st_hi != 0][1]
      row$sec <- sec_su +
        as.numeric(difftime(Sys.time(), t0, units = "secs"))
      if (verbose) {
        cat(sprintf(
          "%s %s  bias [%.4f, %.4f]  adj [%.4f, %.4f]  %.1fs\n",
          row$comparison,
          row$scenario,
          row$bias_min,
          row$bias_max,
          row$adj_L,
          row$adj_U,
          row$sec
        ))
      }
      out[[length(out) + 1]] <- row
      contrib[[length(contrib) + 1]] <- data.frame(
        comparison = rownames(Cm)[cc],
        scenario = rownames(Pm)[sc],
        design = names(bb$contrib_min),
        contrib_min = as.numeric(bb$contrib_min),
        contrib_max = as.numeric(bb$contrib_max)
      )
    }
  }
  res <- do.call(rbind, out)
  rownames(res) <- NULL
  attr(res, "fit") <- fit
  attr(res, "data") <- nd
  attr(res, "p") <- Pm
  attr(res, "contrib") <- do.call(rbind, contrib)
  attr(res, "time_sec") <- as.numeric(difftime(
    Sys.time(),
    t_start,
    units = "secs"
  ))
  class(res) <- c("wc_nma", class(res))
  res
}

print.wc_nma <- function(x, digits = 3, ...) {
  fit <- attr(x, "fit")
  nd <- attr(x, "data")
  cat("Worst-case bounds for publication bias in NMA\n")
  cat(sprintf(
    "  %d studies, %d treatments (reference: %s), %d designs\n",
    nd$n,
    nd$P,
    nd$reference.group,
    length(nd$designs)
  ))
  cat("  heterogeneity:", fit$tau_method, "\n")
  cat(
    "  tau by design:",
    paste(sprintf("%s=%.3f", names(fit$tau), fit$tau), collapse = ", "),
    "\n"
  )
  if (!is.null(attr(x, "time_sec"))) {
    cat(sprintf("  total time: %.2f s\n", attr(x, "time_sec")))
  }
  cat("\n")
  y <- as.data.frame(unclass(x))
  keep <- intersect(
    c(
      "comparison",
      "scenario",
      "est",
      "bias_min",
      "bias_max",
      "adj_L",
      "adj_U",
      "cf_bound",
      "n_ci_L",
      "n_ci_U",
      "P",
      "status.min",
      "status.max",
      "sec"
    ),
    names(y)
  )
  num <- vapply(y[keep], is.numeric, TRUE)
  y[keep][num] <- lapply(y[keep][num], round, digits)
  print(y[keep], row.names = FALSE)
  invisible(x)
}
