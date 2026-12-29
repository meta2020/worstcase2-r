## ============================================================================
##
## Full-NMA simulation: scenarios, calibration of the selection processes,
## and true asymptotic bias
##
##   run from the folder nma-simulation/ (as run_sim_full.R, sum_simulation.R)
##   output: simulations/scenarios/set.RData (data frame `set`, one row per
##             scenario; set$scenario = 1-32 names the files scenario_XX.RData)
##           simulations/scenarios/sce_heckman.tex, sce_ttype.tex (LaTeX
##             tables of the scenarios, one per selection process, numbered
##             1-16 as in tab_full_*.tex)
##
## ============================================================================

rm(list = ls())
source("R/sim_nma_data.R")
library(kableExtra)

p_target <- 0.6 # marginal publication probability, common to all designs
n_pilot <- 2e5 # pilot studies per design for the calibration
n_big <- 2e5 # studies per design for the true asymptotic bias

## ---------------------------------------------------------------------------
## 1. scenarios
##   selection   : heckman (Assumption 1 holds), rho = corr(selection, outcome)
##                 ttype   (Assumption 1 violated), b1 = weight of the t-statistic
##   effects     : E1 (theta_AB, theta_AC) = (0.4, 0.6); E0 = (0, 0)
##   S_d         : population studies per design (all four designs)
##   tau         : between-study SD, common to the designs
## ---------------------------------------------------------------------------
sel <- rbind(
  data.frame(selection = "heckman", strength = "weak", g1 = 0.3, rho = 0.4, b1 = NA),
  data.frame(selection = "heckman", strength = "strong", g1 = 0.3, rho = 0.8, b1 = NA),
  data.frame(selection = "ttype", strength = "weak", g1 = NA, rho = NA, b1 = 0.5),
  data.frame(selection = "ttype", strength = "strong", g1 = NA, rho = NA, b1 = 3)
)
eff <- data.frame(effect = c("E1", "E0"), theta_AB = c(0.4, 0), theta_AC = c(0.6, 0))
set <- merge(merge(sel, eff), expand.grid(S_d = c(10, 25), tau = c(0.2, 0.5)))
set$pb_in <- "all"
set <- set[order(set$selection, set$strength != "weak", set$effect != "E1",
                 set$S_d, set$tau), ]
set$scenario <- seq_len(nrow(set))
rownames(set) <- NULL

## ---------------------------------------------------------------------------
## 2. calibration (intercepts giving P(published) = 0.6 in every design),
##    monotonicity of P(published | Sigma), and true asymptotic bias
## ---------------------------------------------------------------------------
set[, c(paste0("int_", gsub(":", "", DESIGNS)), "cor_min", "cor_max",
        "b_AB", "b_AC", "b_BC")] <- NA_real_
set.seed(2026)
for (k in seq_len(nrow(set))) {
  sc <- set[k, ]
  theta <- c(AB = sc$theta_AB, AC = sc$theta_AC)
  cors <- c()
  for (dd in DESIGNS) {
    a <- calibrate(dd, sc, theta, sc$tau, p_target, n_pilot)
    set[k, paste0("int_", gsub(":", "", dd))] <- a
    # Spearman correlation between P(published | Sigma) and tr(V):
    # negative = decreasing in the variances (Assumption 1 holds)
    d <- gen_design(2e4, dd, theta, sc$tau)
    trV <- ifelse(d$m == 1L, d$V11, d$V11 + d$V22)
    cors[dd] <- stats::cor(p_sigma(d, sc, a, theta, sc$tau), trV, method = "spearman")
  }
  set$cor_min[k] <- min(cors)
  set$cor_max[k] <- max(cors)
  ints <- setNames(as.list(unlist(set[k, paste0("int_", gsub(":", "", DESIGNS))])), DESIGNS)
  b <- true_bias(sc, theta, sc$tau, ints, n_big)
  set$b_AB[k] <- b[["AB"]]
  set$b_AC[k] <- b[["AC"]]
  set$b_BC[k] <- b[["BC"]]
  cat(sprintf("scenario %2d done\n", k))
}
save(set, file = "simulations/scenarios/set.RData")

## ---------------------------------------------------------------------------
## 3. LaTeX tables of the scenarios, one per selection process
##    same numbers and order as the result tables of sum_simulation.R: sorted
##    by S_d, then by scenario, and numbered 1-16. set$scenario is not changed.
##    To update only these tables, run library(kableExtra) and this section.
## ---------------------------------------------------------------------------
load("simulations/scenarios/set.RData")
for (sp in c("heckman", "ttype")) {
  s <- set[set$selection == sp, ]
  s <- s[order(s$S_d, s$scenario), ]
  tb <- data.frame(
    No = seq_len(nrow(s)),
    S = s$S_d,
    str = sprintf("%.1f", if (sp == "heckman") s$rho else s$b1),
    tau = s$tau,
    eff = s$effect,
    theta = sprintf("(%.1f, %.1f, %.1f)", s$theta_AB, s$theta_AC, s$theta_AC - s$theta_AB),
    cor = sprintf("[%.2f, %.2f]", s$cor_min, s$cor_max)
  )
  k <- kbl(
    tb,
    format = "latex",
    booktabs = TRUE,
    escape = FALSE,
    row.names = FALSE,
    col.names = c(
      "No.",
      "$S_d$",
      if (sp == "heckman") "$\\rho$" else "$\\beta_1$",
      "$\\tau$",
      "Effect",
      "$(\\theta^{AB},\\theta^{AC},\\theta^{BC})$",
      "Spearman"
    ),
    # extra space where S_d changes
    linesep = ifelse(c(diff(s$S_d) != 0, FALSE), "\\addlinespace", ""),
    align = c("r", "r", "r", "r", "r", "c", "c"),
    caption = sprintf(
      "Scenarios of the full-NMA simulation under %s selection process, numbered as in the tables of results. $S_d$: population studies per design. Spearman: range over the designs of the rank correlation between $P(\\text{published}\\mid\\Sigma)$ and $\\mathrm{tr}(V)$ (negative values: Assumption 1 holds).",
      if (sp == "heckman") "Heckman-type" else "$t$-type"
    ),
    label = sprintf("sim-scenarios-%s", sp)
  ) |>
    kable_styling(latex_options = "hold_position", font_size = 8)
  save_kable(k, sprintf("simulations/scenarios/sce_%s.tex", sp))
}
