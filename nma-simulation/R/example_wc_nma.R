# =====================================================================
#  Example: worst-case bounds for publication bias in NMA with netmeta
#  Source R/wc_nma.R first.
# =====================================================================

library(netmeta)
source("R/wc_nma.R")

# ---------------------------------------------------------------------
# 1. Fit the NMA with netmeta as usual
#    (smoking cessation: 24 studies, 4 treatments, 2 three-arm studies)
# ---------------------------------------------------------------------
data(smokingcessation)
pw <- pairwise(
  list(treat1, treat2, treat3),
  event = list(event1, event2, event3),
  n = list(n1, n2, n3),
  data = smokingcessation,
  sm = "OR"
)
net <- netmeta(pw, reference.group = "A")
netgraph(net)

# ---------------------------------------------------------------------
# 2. Worst-case bounds with a common p for all designs
#    tau = "netmeta": the NMA estimates are netmeta's random-effects
#    estimates (common tau). Use tau = "design" for design-specific tau_d
#    estimated by ML, as in the paper.
# ---------------------------------------------------------------------
res <- wc_nma(
  net,
  comparisons = c("B:A", "C:A", "D:A", "D:C"), # effect of treat1 vs treat2
  p = seq(1, 0.5, by = -0.1),
  K = 200
)
print(res)
# est equals net$TE.random["B", "A"] etc.;
# adj_L, adj_U: estimate shifted by the worst-case bias bounds;
# cf_bound: closed-form bound of Proposition 1 (sharp for two-arm designs)

# design-specific contributions to the bounds (which designs matter most)
head(attr(res, "contrib"))

# ---------------------------------------------------------------------
# 3. Lower the publication probability of one design at a time
# ---------------------------------------------------------------------
designs <- wc_nma_data(net)$designs
P1 <- wc_p_one_at_a_time(designs, grid = c(0.8, 0.5))
res1 <- wc_nma(net, comparisons = "D:A", p = P1, K = 2000)
print(res1)

# ---------------------------------------------------------------------
# 4. Design-specific p from known unpublished studies (e.g. registries)
# ---------------------------------------------------------------------
p_d <- setNames(rep(1, length(designs)), designs)
p_d[c("A:B", "A:C")] <- c(0.75, 0.66)
res2 <- wc_nma(net, comparisons = c("B:A", "C:A"), p = t(p_d), K = 2000)
print(res2)

# ---------------------------------------------------------------------
# 5. Worst-case CI and P-value (SOCP) and the (A3) constraint
#    of Zhou et al. (2024) for comparison
# ---------------------------------------------------------------------
res3 <- wc_nma(
  net,
  comparisons = "D:A",
  p = c(1, 0.7),
  K = 1000,
  ci = TRUE,
  pvalue = TRUE
)
print(res3)
res4 <- wc_nma(net, comparisons = "D:A", p = 0.7, K = 500, constraint = "A3")
print(res4) # never narrower than the (A3#) bounds

# ---------------------------------------------------------------------
# 6. Data frame input (no netmeta object): columns
#    studlab, treat1, treat2, TE, seTE (multi-arm studies: all pairs)
# ---------------------------------------------------------------------
res5 <- wc_nma(
  as.data.frame(pw)[, c("studlab", "treat1", "treat2", "TE", "seTE")],
  comparisons = "D:A",
  p = 0.7,
  tau = "design",
  K = 1000
)
print(res5)
