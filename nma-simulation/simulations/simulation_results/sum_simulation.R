## ============================================================================
##
## Full-NMA simulation: performance measures and LaTeX tables
##
##   per scenario, contrast, and heterogeneity (estimated / true tau):
##   PB      mean(est - theta), publication bias of the MLE
##   CP.n    coverage of the naive 95% CI (est -/+ 1.96 SE)
##   CP.wcb  coverage of the bias-adjusted range [adj_L, adj_U] (WCB)
##   W.wcb   mean width of the WCB
##   n       number of valid replicates; MCSE of a CP of 0.95 = sqrt(0.95 * 0.05 / n)
##   p_real  marginal selection probability (MSP): mean over the valid
##           replicates of the proportion of published studies, all designs
##
## ============================================================================

rm(list = ls())
library(kableExtra)
load("simulations/scenarios/set.RData")
K <- 2000
folder <- sprintf("simulations/simulation_results/full/K%d/", K)

summ <- list()
for (k in set$scenario) {
  f <- sprintf("%sscenario_%02d.RData", folder, k)
  if (!file.exists(f)) {
    message("missing, skipped: ", f)
    next
  }
  load(f) # DATA, sc
  d <- DATA[DATA$valid %in% TRUE, ]
  for (tm in c("estimated", "true")) {
    for (cc in c("AB", "AC", "BC")) {
      x <- d[d$tau_used == tm & d$contrast == cc, ]
      if (!nrow(x)) {
        next
      }
      th <- x$truth[1]
      inside <- function(L, U, v) mean(L <= v & v <= U)
      summ[[length(summ) + 1]] <- data.frame(
        scenario = k,
        tau_used = tm,
        contrast = cc,
        truth = th,
        n = nrow(x),
        PB = mean(x$est - th),
        CP.n = inside(x$naive_L, x$naive_U, th),
        CP.wcb = inside(x$adj_L, x$adj_U, th),
        W.wcb = mean(x$adj_U - x$adj_L),
        p_real = mean(x$p_real)
      )
    }
  }
}
summ <- do.call(rbind, summ)
summ <- merge(
  set[, c(
    "scenario",
    "selection",
    "strength",
    "rho",
    "b1",
    "effect",
    "S_d",
    "tau"
  )],
  summ,
  by = "scenario"
)
summ$MCSE <- sqrt(0.95 * 0.05 / summ$n)
# save(summ, file = sprintf("simulations/simulation_results/summary_K%d.RData", K))

## note under each table
note <- paste(
  "\\par\\vspace{4pt}\n\\begin{minipage}{\\linewidth}\\footnotesize\n\\textit{Note:}",
  "$S_d$: population studies per design;",
  "PB: publication bias of the MLE;",
  "Naive CP: coverage (\\%) of the naive 95\\% CI;",
  "CP and Width: coverage (\\%) and mean width of the WCB;",
  "Valid: number of valid replicates out of 1000;",
  "MSP: marginal selection probability, the mean proportion of published studies.\n\\end{minipage}"
)

## one wide table per selection process and heterogeneity estimate:
## one row per scenario, the contrasts AB, AC, BC side by side,
## sorted by S_d (population studies per design), then by scenario
for (sp in c("heckman", "ttype")) {
  for (tm in c("estimated", "true")) {
    s <- summ[summ$selection == sp & summ$tau_used == tm, ]
    if (!nrow(s)) {
      message("no results, table skipped: ", sp, ", ", tm, " tau, K = ", K)
      next
    }
    s <- s[order(s$S_d, s$scenario, s$contrast), ]
    # values common to the three contrasts (n and p_real do not depend on them)
    s1 <- s[!duplicated(s$scenario), ]
    # performance measures of one contrast, in the scenario order of s1
    perf <- function(cc) {
      x <- s[s$contrast == cc, ]
      x <- x[match(s1$scenario, x$scenario), ]
      data.frame(
        PB = sprintf("%.3f", x$PB),
        CPn = sprintf("%.1f", 100 * x$CP.n),
        CPw = sprintf("%.1f", 100 * x$CP.wcb),
        Ww = sprintf("%.3f", x$W.wcb)
      )
    }
    tb <- cbind(
      data.frame(
        No = seq_len(nrow(s1)),
        S = s1$S_d,
        # if/else, not ifelse(): sp is a scalar, so ifelse() would return only
        # the first rho (or b1) and repeat it in all rows
        str = sprintf("%.1f", if (sp == "heckman") s1$rho else s1$b1),
        tau = s1$tau,
        eff = s1$effect
      ),
      AB = perf("AB"),
      AC = perf("AC"),
      BC = perf("BC"),
      data.frame(n = s1$n, MSP = sprintf("%.3f", s1$p_real))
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
        rep(c("PB", "Naive CP", "CP", "Width"), 3),
        "Valid",
        "MSP"
      ),
      # extra space where S_d changes
      linesep = ifelse(c(diff(s1$S_d) != 0, FALSE), "\\addlinespace", ""),
      align = "r",
      caption = sprintf(
        "Simulation results of full NMA under %s selection process with %s $\\tau$ and $K=%d$ random samples",
        if (sp == "heckman") "Heckman-type" else "$t$-type",
        tm,
        K
      ),
      label = sprintf("sim-full-%s-%s", sp, tm)
    ) |>
      add_header_above(
        c(
          " " = 5,
          "$\\\\theta^{AB}$" = 4,
          "$\\\\theta^{AC}$" = 4,
          "$\\\\theta^{BC}$" = 4,
          " " = 2
        ),
        escape = FALSE
      ) |>
      kable_styling(
        latex_options = c("hold_position", "scale_down"),
        font_size = 8
      )
    # note below the table, in a box of the text width; footnote() with
    # threeparttable = TRUE takes the width before "scale_down" and overflows
    k[1] <- sub(
      "\\end{table}",
      paste0(note, "\n\\end{table}"),
      k[1],
      fixed = TRUE
    )
    save_kable(
      k,
      sprintf(
        "simulations/simulation_results/tab_full_%s_%s_K%d.tex",
        sp,
        tm,
        K
      )
    )
  }
}
