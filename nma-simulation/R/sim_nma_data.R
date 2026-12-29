## ============================================================================
##
## Data generation and selection for the full-NMA simulation
##   treatments A, B, C; designs  A:B, A:C, B:C (two-arm) and A:B:C (three-arm)
##   y = contrasts against the design baseline (first arm), e.g. A:B:C gives
##   (mu_B - mu_A, mu_C - mu_A); theta = (theta_AB, theta_AC) = (mu_B - mu_A,
##   mu_C - mu_A)
##
## ============================================================================

DESIGNS <- c("A:B", "A:C", "B:C", "A:B:C")

#' Generate n population studies of one design (vectorised)
#'   arm-level variances v_t = s_t^2 / 2, s_t ~ LN(log s_med, s_sd^2)
#'   V = diag(v_others) + v_base 11'   (within-study covariance of contrasts)
#'   u ~ N(0, tau^2 Gamma), Gamma = (I + 11') / 2   (consistency model)
#'   y = mean + u + e,  e ~ N(0, V)
#'   eps = e / sqrt(diag(V))   (standardised within-study errors)
gen_design <- function(n, design, theta, tau, s_med = 0.4, s_sd = 0.5) {
  arms <- strsplit(design, ":", fixed = TRUE)[[1]]
  m <- length(arms) - 1
  mu <- c(A = 0, B = theta[["AB"]], C = theta[["AC"]])
  mean_y <- unname(mu[arms[-1]] - mu[arms[1]])
  v <- matrix(stats::rlnorm(n * (m + 1), log(s_med), s_sd)^2 / 2, n, m + 1)
  if (m == 1) {
    V11 <- v[, 1] + v[, 2]
    u1 <- tau * stats::rnorm(n)
    e1 <- sqrt(V11) * stats::rnorm(n)
    return(data.frame(
      design = design, m = 1L,
      y1 = mean_y[1] + u1 + e1, y2 = NA_real_,
      V11 = V11, V22 = NA_real_, V12 = NA_real_,
      eps1 = e1 / sqrt(V11), eps2 = NA_real_
    ))
  }
  V11 <- v[, 1] + v[, 2]
  V22 <- v[, 1] + v[, 3]
  V12 <- v[, 1]
  z1 <- stats::rnorm(n)
  z2 <- stats::rnorm(n)
  u1 <- tau * z1
  u2 <- tau * (0.5 * z1 + sqrt(0.75) * z2)
  w1 <- stats::rnorm(n)
  w2 <- stats::rnorm(n)
  e1 <- sqrt(V11) * w1
  e2 <- V12 / sqrt(V11) * w1 + sqrt(V22 - V12^2 / V11) * w2
  data.frame(
    design = design, m = 2L,
    y1 = mean_y[1] + u1 + e1, y2 = mean_y[2] + u2 + e2,
    V11 = V11, V22 = V22, V12 = V12,
    eps1 = e1 / sqrt(V11), eps2 = e2 / sqrt(V22)
  )
}

#' Covariates of the selection processes
#'   sbar = sqrt(tr(V) / m)      (precision; Heckman type)
#'   t    = 1'y / sqrt(1'V1)     (t-statistic of the summed contrasts)
#'   ebar = standardised sum of the standardised within-study errors
sel_covariates <- function(d) {
  two <- d$m == 1L
  trV <- ifelse(two, d$V11, d$V11 + d$V22)
  sbar <- sqrt(trV / d$m)
  s1y <- ifelse(two, d$y1, d$y1 + d$y2)
  s1V1 <- ifelse(two, d$V11, d$V11 + d$V22 + 2 * d$V12)
  t <- s1y / sqrt(s1V1)
  r12 <- d$V12 / sqrt(d$V11 * d$V22)
  ebar <- ifelse(two, d$eps1, (d$eps1 + d$eps2) / sqrt(2 + 2 * r12))
  data.frame(sbar = sbar, t = t, ebar = ebar, s1V1 = s1V1)
}

#' Publication indicator
#'   heckman: Z = g0 + g1 / sbar + rho * ebar + sqrt(1 - rho^2) * eta
#'            -> P(published | Sigma) = Phi(g0 + g1 / sbar), decreasing in
#'               the within-study variances: Assumption 1 holds
#'   ttype  : Z = b0 + b1 * t + xi
#'            -> P(published | Sigma) is not monotone in general (it can
#'               increase with the variance): Assumption 1 is violated
#'   none   : all studies published
publish <- function(d, sc, intercept) {
  cv <- sel_covariates(d)
  n <- nrow(d)
  z <- switch(sc$selection,
    heckman = intercept + sc$g1 / cv$sbar + sc$rho * cv$ebar +
      sqrt(1 - sc$rho^2) * stats::rnorm(n),
    ttype = intercept + sc$b1 * cv$t + stats::rnorm(n),
    none = rep(1, n)
  )
  z > 0
}

#' P(published | Sigma) for each study (integrated over y), used for the
#' calibration of the intercept and to show (non-)monotonicity
p_sigma <- function(d, sc, intercept, theta, tau) {
  cv <- sel_covariates(d)
  if (sc$selection == "heckman") {
    return(stats::pnorm(intercept + sc$g1 / cv$sbar))
  }
  # t ~ N(mu_t, r), r = 1'Sigma1 / 1'V1, Sigma = V + tau^2 Gamma
  mu <- c(A = 0, B = theta[["AB"]], C = theta[["AC"]])
  arms <- strsplit(d$design[1], ":", fixed = TRUE)[[1]]
  mean_sum <- sum(mu[arms[-1]] - mu[arms[1]])
  one_G_one <- ifelse(d$m == 1L, 1, 3) # 1'Gamma1
  mu_t <- mean_sum / sqrt(cv$s1V1)
  r <- (cv$s1V1 + tau^2 * one_G_one) / cv$s1V1
  stats::pnorm((intercept + sc$b1 * mu_t) / sqrt(1 + sc$b1^2 * r))
}

#' Intercept giving P(published) = p_target in one design (pilot population)
calibrate <- function(design, sc, theta, tau, p_target = 0.6, n_pilot = 2e5) {
  d <- gen_design(n_pilot, design, theta, tau)
  f <- function(a) mean(p_sigma(d, sc, a, theta, tau)) - p_target
  stats::uniroot(f, c(-30, 30), tol = 1e-8)$root
}

#' True asymptotic bias b* = plim(theta_hat) - theta of the GLS estimator with
#' the true tau, from a very large published sample (n_big studies per design)
true_bias <- function(sc, theta, tau, intercepts, n_big = 2e5) {
  XtWX <- matrix(0, 2, 2)
  XtWy <- c(0, 0)
  X <- list("A:B" = rbind(c(1, 0)), "A:C" = rbind(c(0, 1)),
            "B:C" = rbind(c(-1, 1)), "A:B:C" = diag(2))
  for (dd in DESIGNS) {
    d <- gen_design(n_big, dd, theta, tau)
    if (!(sc$pb_in == "all" || sc$pb_in == dd)) {
      keep <- rep(TRUE, nrow(d))
    } else {
      keep <- publish(d, sc, intercepts[[dd]])
    }
    d <- d[keep, ]
    if (d$m[1] == 1L) {
      w <- 1 / (d$V11 + tau^2)
      Xd <- X[[dd]]
      XtWX <- XtWX + sum(w) * crossprod(Xd)
      XtWy <- XtWy + sum(w * d$y1) * c(Xd)
    } else {
      S11 <- d$V11 + tau^2
      S22 <- d$V22 + tau^2
      S12 <- d$V12 + tau^2 / 2
      det <- S11 * S22 - S12^2
      W11 <- S22 / det
      W22 <- S11 / det
      W12 <- -S12 / det
      XtWX <- XtWX + matrix(c(sum(W11), sum(W12), sum(W12), sum(W22)), 2)
      XtWy <- XtWy + c(sum(W11 * d$y1 + W12 * d$y2), sum(W12 * d$y1 + W22 * d$y2))
    }
  }
  th <- solve(XtWX, XtWy)
  b <- th - c(theta[["AB"]], theta[["AC"]])
  c(AB = b[1], AC = b[2], BC = b[2] - b[1])
}

#' Studies -> data frame for wc_nma (all pairwise comparisons of each study, so
#' that the within-study covariance of three-arm studies is reconstructed);
#' TE = mu_treat1 - mu_treat2
to_pairwise <- function(d) {
  d$studlab <- paste0("s", seq_len(nrow(d)))
  arms <- strsplit(d$design, ":", fixed = TRUE)
  t1 <- vapply(arms, `[`, "", 1)
  t2 <- vapply(arms, `[`, "", 2)
  out <- data.frame(studlab = d$studlab, treat1 = t2, treat2 = t1,
                    TE = d$y1, seTE = sqrt(d$V11))
  three <- d$m == 2L
  if (any(three)) {
    t3 <- vapply(arms[three], `[`, "", 3)
    dt <- d[three, ]
    out <- rbind(
      out,
      data.frame(studlab = dt$studlab, treat1 = t3, treat2 = t1[three],
                 TE = dt$y2, seTE = sqrt(dt$V22)),
      data.frame(studlab = dt$studlab, treat1 = t3, treat2 = t2[three],
                 TE = dt$y2 - dt$y1,
                 seTE = sqrt(dt$V11 + dt$V22 - 2 * dt$V12))
    )
  }
  out[order(out$studlab), ]
}
