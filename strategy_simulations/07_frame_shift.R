# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# 07_frame_shift.R: how much do the parameters of N.3 that differ between the framing conditions matter for predicted choices?
# Table 2 shows that q (P = 0.005), p (P = 0.053) and beta (P = 0.042) are the parameters that differ most between the framing conditions (alpha, theta, tau do not).
# Counterfactual: every praise participant keeps their own maximum-likelihood parameters (01b_ml_params.R), except that one parameter (or several) is replaced by the value at the same rank
# of the blame distribution of that parameter (quantile mapping, so the whole distribution is moved to the blame distribution, not only its mean; a constant shift of the mean
# overshoots because the means are driven by a few large values of p and q).
#   A  P(choose A) against the difference in responsibility at equal life expectancy
#   B  P(choose A) against the difference in life expectancy at equal responsibility
#   C  on the real praise trials: share of trials on which the predicted choice (P > 0.5) flips relative to the baseline, and mean absolute change in P
source("strategy_simulations/sim_lib.R")
source(file.path(SIM_DIR, "ml_lib.R"))
suppressMessages({library(ggplot2); library(patchwork)})
mod <- read_model("NA3")
ml <- readRDS(file.path(SIM_DIR, "tables/ml/NA3.rds"))
praise <- ml[ml$Condition == "praise", ]; blame <- ml[ml$Condition == "blame", ]
PARS <- c("p", "q", "alpha", "beta", "theta", "r")
qmap <- function(x, ref) { u <- (rank(x, ties.method = "average") - 0.5) / length(x); as.numeric(quantile(ref, u, type = 7)) }
scen <- function(which) { d <- praise; for (nm in which) d[[nm]] <- qmap(praise[[nm]], blame[[nm]]); d }
print(rbind(praise_median = sapply(PARS, function(n) median(praise[[n]])), blame_median = sapply(PARS, function(n) median(blame[[n]]))), digits = 3)
SC <- list("Praise Baseline" = praise, "Shift q" = scen("q"), "Shift p" = scen("p"), "Shift Beta" = scen("beta"), "Shift q, p and Beta" = scen(c("q", "p", "beta")), "Shift All Six" = scen(PARS))
cols <- c("Praise Baseline" = "#d95f02", "Shift q" = "#7570b3", "Shift p" = "#1f78b4", "Shift Beta" = "#8c564b", "Shift q, p and Beta" = "black", "Shift All Six" = "grey35", "Blame (Fitted)" = "#1b9e77")
th <- theme_minimal(base_size = 9) + theme(panel.grid.minor = element_blank(), legend.position = "bottom")

G <- make_grid(); g <- G$grid; dLE <- g$LE - REF_LE; dR <- 100 * (g$R - REF_R)
grid_p <- function(par) rowMeans(sapply(seq_len(nrow(par)), function(i) model_p(mod, unlist(par[i, mod$pars]), G[c("Ava", "Avb", "Bva", "Bvb", "pre_A", "pre_B")])))
GP <- lapply(SC, grid_p); GP[["Blame (Fitted)"]] <- grid_p(blame)
sl <- function(sel, x) do.call(rbind, lapply(names(GP), function(n) data.frame(x = x[sel], P = GP[[n]][sel], scenario = n)))
dA <- sl(abs(g$LE - REF_LE) < 1e-9, dR); dB <- sl(abs(g$R - REF_R) < 1e-9, dLE)
lt <- c("Praise Baseline" = "solid", "Shift q" = "solid", "Shift p" = "solid", "Shift Beta" = "solid", "Shift q, p and Beta" = "longdash", "Shift All Six" = "dotted", "Blame (Fitted)" = "solid")
pl <- function(d, xl, ttl) ggplot(d, aes(x, P, colour = scenario, linetype = scenario)) + geom_hline(yintercept = 0.5, colour = "grey75", linewidth = 0.3) + geom_line(data = function(d) d[d$scenario %in% c("Praise Baseline", "Blame (Fitted)"), ], linewidth = 2.2, alpha = 0.4) + geom_line(data = function(d) d[!d$scenario %in% c("Praise Baseline", "Blame (Fitted)"), ], linewidth = 0.8) +
  scale_colour_manual(values = cols, name = NULL) + scale_linetype_manual(values = lt, name = NULL) + labs(x = tcase(xl), y = tcase("probability of choosing candidate A"), title = tcase(ttl)) + th
pA <- pl(dA, "responsibility of A minus reference (percentage points)", "A  effect of responsibility at equal life expectancy")
pB <- pl(dB, "life expectancy of A minus reference (years)", "B  effect of life expectancy at equal responsibility")

# real praise trials
tr <- load_trials(); tr <- tr[tr$Condition == "praise", ]
pred <- function(par) unlist(lapply(sort(unique(tr$SubjectNumber)), function(s) { k <- tr$SubjectNumber == s; e <- par[par$SubjectNumber == s, ]
  model_p(mod, unlist(e[1, mod$pars]), list(Ava = tr$Ava[k], Avb = tr$Avb[k], Bva = tr$Bva[k], Bvb = tr$Bvb[k], pre_A = tr$pre_A[k], pre_B = tr$pre_B[k])) }))
tr <- tr[order(tr$SubjectNumber), ]
TP <- lapply(SC, pred)
base <- TP[["Praise Baseline"]]
res <- do.call(rbind, lapply(names(SC)[-1], function(n) data.frame(scenario = n, flip = 100 * mean((TP[[n]] > .5) != (base > .5)), dP = mean(abs(TP[[n]] - base)))))
cat("praise trials:", nrow(tr), "\n"); print(res, digits = 3)
write.csv(res, file.path(SIM_DIR, "tables/frame_shift_effects.csv"), row.names = FALSE)
long <- rbind(data.frame(scenario = res$scenario, value = res$flip, what = tcase("trials with a different predicted choice (%)")),
              data.frame(scenario = res$scenario, value = 100 * res$dP, what = tcase("mean absolute change in choice probability (percentage points)")))
long$scenario <- factor(long$scenario, levels = names(SC)[-1])
pC <- ggplot(long, aes(scenario, value, fill = scenario)) + geom_col(width = 0.7) + geom_text(aes(label = sprintf("%.1f", value)), vjust = -0.3, size = 2.8) +
  facet_wrap(~what, scales = "free_y") + scale_fill_manual(values = cols, guide = "none") + scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = NULL, title = tcase("C  effect of each shift on the praise participants' real trials")) + th + theme(axis.text.x = element_text(angle = 30, hjust = 1))

saveRDS(list(pA = pA, pB = pB), file.path(SIM_DIR, "tables/panels_07.rds"))
fig <- (pA | pB) / pC + plot_layout(heights = c(1, 0.8)) + plot_annotation(title = tcase("what the framing differences in model N.3 mean for choices"))
ggsave(file.path(SIM_DIR, "figures/figF_frame_shift.png"), fig, width = 10, height = 8.5, dpi = 200, bg = "white")
ggsave(file.path(SIM_DIR, "figures/figF_frame_shift.pdf"), fig, width = 10, height = 8.5)
