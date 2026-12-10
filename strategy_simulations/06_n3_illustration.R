# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# 06_n3_illustration.R: what N.3 (code NA3) means. Value of the focal candidate = p * L^alpha + q * w(R) + tau * preselected, with
# w(R) = R^beta / (R^beta + theta^beta), as coded in strategy/models_final/kidney_decisions_IND_NA3.txt (an earlier version of the model file had an extra exponent 1/beta, removed 2026-10-30; Table S2 is the intended definition).
# R is the responsibility attribute as coded in the fits: the praise share in the praise condition, 1 minus the blame share in the blame condition (more favourable = higher).
# Parameters: per-participant maximum-likelihood estimates (01b_ml_params.R). Panels:
#   A, B  the responsibility weighting function w(R), scaled to 1 at R = 1 so only its shape shows, one thin line per participant, bold line = median parameters; dashed = linear weighting (the benchmark of N.0 and N.1)
#   C     the value of benefit L^alpha, scaled to 1 at 19 years (diminishing returns when alpha < 1)
#   D, E  P(choose A) over differences in benefit and responsibility (grid of 02_simulate_grid.R, predictions averaged over participants); black line = P = 0.5; dashed = N.0 (expected value), dotted = N.1 (expected utility)
#   F     P(choose A) against the difference in responsibility at equal benefit, N.3 against the benchmarks N.0 and N.1
source("strategy_simulations/sim_lib.R")
suppressMessages({library(ggplot2); library(patchwork)})
ml <- lapply(c("NA3", "NA0", "NA1"), function(m) readRDS(file.path(SIM_DIR, "tables/ml", paste0(m, ".rds")))); names(ml) <- c("NA3", "NA0", "NA1")
S <- readRDS(file.path(SIM_DIR, "tables/grid_simulations.rds")); g <- S$grid; sims <- S$sims; g$dLE <- g$LE - REF_LE; g$dR <- 100 * (g$R - REF_R)
w3 <- function(x, b, th) x^b / (x^b + th^b); w2 <- function(x, b) x
pr <- seq(0.01, 0.99, length.out = 99); le <- seq(3, 19, length.out = 65)
cols <- c(blame = "#1b9e77", praise = "#d95f02")   # green = blameworthy, orange = praiseworthy (the paper's colours)
th <- theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank(), legend.position = "none")

wdat <- function(cn) {
  x <- ml$NA3[ml$NA3$Condition == cn, ]
  thin <- do.call(rbind, lapply(seq_len(nrow(x)), function(i) { v <- w3(pr, x$beta[i], x$theta[i]); data.frame(R = pr, w = v / w3(1, x$beta[i], x$theta[i]), id = x$SubjectNumber[i]) }))
  med <- apply(x[c("beta", "theta")], 2, median); n2 <- NULL
  list(thin = thin, med = data.frame(R = pr, w = w3(pr, med["beta"], med["theta"]) / w3(1, med["beta"], med["theta"])),
       n2 = data.frame(R = pr, w = pr))
}
pw <- function(cn, lab) { d <- wdat(cn)
  ggplot() + geom_line(data = d$thin, aes(R, w, group = id), colour = cols[[cn]], alpha = 0.12, linewidth = 0.3) +
    geom_line(data = d$med, aes(R, w), colour = cols[[cn]], linewidth = 1.2) + geom_line(data = d$n2, aes(R, w), colour = "black", linetype = "dashed", linewidth = 0.5) +
    labs(x = tcase("responsibility attribute (more favorable = higher)"), y = tcase("relative weight w(R)"), title = tcase(lab)) + coord_cartesian(ylim = c(0, 1)) + th }
pA <- pw("blame", "A  weighting of responsibility, blame"); pB <- pw("praise", "B  weighting of responsibility, praise")

ldat <- do.call(rbind, lapply(c("blame", "praise"), function(cn) { x <- ml$NA3[ml$NA3$Condition == cn, ]
  do.call(rbind, lapply(seq_len(nrow(x)), function(i) data.frame(L = le, v = le^x$alpha[i] / 19^x$alpha[i], id = paste(cn, x$SubjectNumber[i]), cond = cn)))}))
lmed <- do.call(rbind, lapply(c("blame", "praise"), function(cn) { a <- median(ml$NA3$alpha[ml$NA3$Condition == cn]); data.frame(L = le, v = le^a / 19^a, cond = cn) }))
pC <- ggplot() + geom_line(data = ldat, aes(L, v, group = id, colour = cond), alpha = 0.1, linewidth = 0.3) + geom_line(data = lmed, aes(L, v, colour = cond), linewidth = 1.2) +
  geom_abline(intercept = 0, slope = 1 / 19, linetype = "dotted") + scale_colour_manual(values = cols) +
  labs(x = tcase("benefit (years)"), y = tcase("relative value of benefit"), title = tcase("C  diminishing returns to benefit")) + th

hm <- function(cn, lab) { d <- data.frame(g[c("dLE", "dR")], P = sims$NA3[[cn]]$avg, P2 = sims$NA0[[cn]]$avg, P4 = sims$NA1[[cn]]$avg)
  ggplot(d, aes(dLE, dR)) + geom_raster(aes(fill = P)) + scale_fill_gradient2(low = "#2b6cb0", mid = "white", high = "#c05621", midpoint = 0.5, limits = c(0, 1)) +
    geom_contour(aes(z = P), breaks = 0.5, colour = "black", linewidth = 0.5) + geom_contour(aes(z = P2), breaks = 0.5, colour = "black", linetype = "dashed", linewidth = 0.35) +
    geom_contour(aes(z = P4), breaks = 0.5, colour = "black", linetype = "dotted", linewidth = 0.35) +
    labs(x = tcase("benefit of focal candidate minus rival (years)"), y = tcase("responsibility of focal candidate minus rival (percentage points)"), title = tcase(lab)) + th + theme(panel.grid = element_blank()) }
pD <- hm("blame", "D  predicted choices of N.3, blame"); pE <- hm("praise", "E  predicted choices of N.3, praise")

sl <- do.call(rbind, lapply(c("NA3", "NA0", "NA1"), function(m) do.call(rbind, lapply(c("blame", "praise"), function(cn) {
  k <- abs(g$LE - REF_LE) < 1e-9; data.frame(dR = g$dR[k], P = sims[[m]][[cn]]$avg[k], model = model_label(m), cond = cn) }))))
pF <- ggplot(sl, aes(dR, P, colour = cond, linetype = model)) + geom_hline(yintercept = 0.5, colour = "grey75", linewidth = 0.3) + geom_line(linewidth = 0.7) +
  scale_colour_manual(values = cols, guide = "none") + scale_linetype_manual(values = c("N.3" = "solid", "N.0" = "dashed", "N.1" = "dotted"), labels = c("N.3" = "N.3", "N.0" = "N.0 (expected value)", "N.1" = "N.1 (expected utility)"), name = NULL) +
  labs(x = tcase("responsibility of focal candidate minus rival (percentage points)"), y = tcase("probability of choosing the focal candidate"), title = tcase("F  effect of responsibility at equal benefit")) + th + theme(legend.position = "bottom")

saveRDS(list(pC = pC), file.path(SIM_DIR, "tables/panels_06.rds"))
fig <- (pA | pB | pC) / (pD | pE | pF) + plot_annotation(title = tcase("what model N.3 means: curved benefit value, weighted responsibility with a reference parameter"))
ggsave(file.path(SIM_DIR, "figures/figE_N3_illustration.png"), fig, width = 13, height = 8, dpi = 200, bg = "white")
ggsave(file.path(SIM_DIR, "figures/figE_N3_illustration.pdf"), fig, width = 13, height = 8)
# numbers for the legend
x3 <- ml$NA3; cat("share of participants with theta at the bounds (below 0.02 or above 0.98):", round(mean(x3$theta < .02 | x3$theta > .98), 2), "\n")
cat("median beta and theta (blame, praise):\n"); print(aggregate(cbind(alpha, beta, theta) ~ Condition, x3, median), digits = 3)
