## ============================================================================
##
## One replicate of the full-NMA simulation: generate the population of
## studies, select the published ones, and compute the worst-case bounds
## (R/wc_nma.R) with the estimated and with the true heterogeneity
##
## ============================================================================

COMPARISONS <- c("B:A" = "AB", "C:A" = "AC", "C:B" = "BC") # mu_treat1 - mu_treat2

one_rep <- function(sc, K = 2000, alpha = 0.05) {
  theta <- c(AB = sc$theta_AB, AC = sc$theta_AC)
  truth <- c(AB = sc$theta_AB, AC = sc$theta_AC, BC = sc$theta_AC - sc$theta_AB)
  S_d <- setNames(rep(sc$S_d, 4), DESIGNS)
  pop <- pub <- list()
  for (dd in DESIGNS) {
    d <- gen_design(S_d[[dd]], dd, theta, sc$tau)
    sel <- if (sc$pb_in == "all" || sc$pb_in == dd) {
      publish(d, sc, sc[[paste0("int_", gsub(":", "", dd))]])
    } else {
      rep(TRUE, nrow(d))
    }
    pub[[dd]] <- d[sel, ]
  }
  n_pub <- vapply(pub, nrow, 1L)
  p_d <- n_pub / S_d
  pubd <- do.call(rbind, pub)
  base <- data.frame(
    contrast = unname(COMPARISONS),
    truth = unname(truth[COMPARISONS]),
    n_pub = sum(n_pub),
    p_real = sum(n_pub) / sum(S_d)
  )
  # every design needs >= 2 published studies to fit design-level terms
  if (any(n_pub < 2)) {
    res <- cbind(base, tau_used = NA, valid = FALSE)
    attr(res, "p_d") <- p_d
    return(res)
  }
  dat <- to_pairwise(pubd)
  Pm <- matrix(p_d, 1, dimnames = list("obs", names(p_d)))
  out <- list()
  for (tm in c("estimated", "true")) {
    r <- tryCatch(
      wc_nma(
        dat,
        comparisons = names(COMPARISONS),
        p = Pm,
        reference.group = "A",
        tau = if (tm == "true") sc$tau else "common",
        K = K,
        seed = NULL,
        constraint = "A3#",
        closed_form = FALSE,
        ci = TRUE,
        alpha = alpha
      ),
      error = function(e) NULL
    )
    if (is.null(r)) {
      out[[tm]] <- cbind(base, tau_used = tm, valid = FALSE)
      next
    }
    r <- as.data.frame(unclass(r))
    z <- stats::qnorm(1 - alpha / 2)
    out[[tm]] <- cbind(
      base,
      tau_used = tm,
      valid = TRUE,
      est = r$est,
      se = r$se,
      bias_min = r$bias_min,
      bias_max = r$bias_max,
      adj_L = r$adj_L, ## WCB
      adj_U = r$adj_U,
      ci_L = r$n_ci_L, ## naive CI
      ci_U = r$n_ci_U,
      naive_L = r$est - z * r$se, ## CI without adjusting for PB
      naive_U = r$est + z * r$se,
      status = (r$status.min == 0) & (r$status.max == 0),
      sec = r$sec
    )
  }
  res <- do.call(
    rbind,
    lapply(out, function(x) {
      x[setdiff(Reduce(union, lapply(out, names)), names(x))] <- NA
      x
    })
  )
  rownames(res) <- NULL
  attr(res, "p_d") <- p_d
  res
}
