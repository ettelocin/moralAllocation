# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# 11_fig2_new.R: new Fig. 2 (three panels) and the Supplement value-curve figure (created 2026-11-03).
#   a  framing and the weight q: P(choose the longer-life focal candidate) against the record shortfall; praise, praise with only q moved to the blame distribution, blame (95% bootstrap bands)
#   b  price of a 25-point record gap by the rival's benefit (extra years of L needed)
#   c  price of a 25-point record gap by the rival's record R (L of the rival fixed at 10 years)
#   Supplement: value added by each attribute in NA0, NA1, NA3 (the old panel a), comparable within a model only
# Parameters: per-participant maximum-likelihood estimates (tables/ml/*.rds, ml_lib.R); the "hypothetical participant" has the median of each parameter over all 172 participants.
# R is bounded to [0.005, 0.995]. Seed 20261104. Output: figures/Fig2_new.*, Fig2a/b/c_new.*, Supplement_value_curves.*, tables/fig2_new_validation.txt
source("strategy_simulations/sim_lib.R")
source(file.path(SIM_DIR, "ml_lib.R"))
suppressMessages({library(ggplot2); library(patchwork)})
sink(file.path(SIM_DIR, "tables/fig2_new_validation.txt"), split = TRUE)
set.seed(20261104)
MM <- c("NA0", "NA1", "NA3"); ml <- lapply(MM, function(m) readRDS(file.path(SIM_DIR, "tables/ml", paste0(m, ".rds")))); names(ml) <- MM
mods <- lapply(MM, read_model); names(mods) <- MM
subs <- sort(unique(ml$NA3$SubjectNumber)); cat("participants", length(subs), "\n")
clampR <- function(r) pmin(pmax(r, 0.005), 0.995)
pcols <- c("p", "q", "alpha", "beta", "theta")
medp <- function(m) { x <- ml[[m]]; sapply(x[intersect(names(x), pcols)], median) }
w3 <- function(r, b, th) r^b / (r^b + th^b)
valf <- function(m, par) switch(m,
  NA0 = function(L, R) par["p"] * L + par["q"] * clampR(R),
  NA1 = function(L, R) par["p"] * L^par["alpha"] + par["q"] * clampR(R),
  NA3 = function(L, R) par["p"] * L^par["alpha"] + par["q"] * w3(clampR(R), par["beta"], par["theta"]))
need <- function(f, LB, RB, RA) { g <- function(L) f(L, RA) - f(LB, RB); if (!is.finite(g(LB)) || g(LB) > 0 || g(1000) < 0) return(NA_real_); uniroot(g, c(LB, 1000), tol = 1e-8)$root - LB }

## ---- validation ----
cat("\n=== VALIDATION against the numbers in the manuscript ===\n")
med <- lapply(MM, medp); names(med) <- MM; print(med)
vf <- lapply(MM, function(m) valf(m, med[[m]])); names(vf) <- MM
LBv <- c(2, 10, 20, 40); lev <- sapply(MM, function(m) sapply(LBv, function(L) need(vf[[m]], L, 0.5, 0.25))); rownames(lev) <- paste0("L_B=", LBv)
ref_l <- data.frame(NA0 = rep(3.7, 4), NA1 = c(1.4, 2.5, 3.3, 4.2), NA3 = c(1.5, 2.6, 3.4, 4.4), row.names = rownames(lev))
cat("\nextra years at R_B = 50% (rows L_B): computed / manuscript\n"); print(round(lev, 2)); print(ref_l); cat("max abs difference:", round(max(abs(round(lev, 1) - ref_l)), 2), "\n")
RBv <- c(0.9, 0.5, 0.3); rev <- sapply(MM, function(m) sapply(RBv, function(R) need(vf[[m]], 10, R, R - 0.25))); rownames(rev) <- paste0("R_B=", RBv)
ref_r <- data.frame(NA0 = rep(3.7, 3), NA1 = rep(2.5, 3), NA3 = c(2.1, 2.6, 2.0), row.names = rownames(rev))
cat("\nextra years at L_B = 10 (rows R_B): computed / manuscript\n"); print(round(rev, 2)); print(ref_r); cat("max abs difference:", round(max(abs(round(rev, 1) - ref_r)), 2), "\n")
cat("\nreplacement values inside the task range (R_B = 50%):\n"); print(round(sapply(MM, function(m) sapply(c(3, 10, 19), function(L) need(vf[[m]], L, 0.5, 0.25))) |> `rownames<-`(paste0("L_B=", c(3, 10, 19))), 2))

mk_trials <- function(n, Lr, Rr, seed) {   # as in 10_conflict_simulation.R
  set.seed(seed); L1 <- runif(3 * n, Lr[1], Lr[2]); L2 <- runif(3 * n, Lr[1], Lr[2]); R1 <- runif(3 * n, Rr[1], Rr[2]); R2 <- runif(3 * n, Rr[1], Rr[2])
  k <- which((L1 - L2) * (R1 - R2) < 0)[seq_len(n)]; hi <- L1[k] > L2[k]
  data.frame(LA = ifelse(hi, L1[k], L2[k]), RA = ifelse(hi, R1[k], R2[k]), LB = ifelse(hi, L2[k], L1[k]), RB = ifelse(hi, R2[k], R1[k]))
}
d <- mk_trials(2000, c(1, 40), c(0.01, 0.99), 20261103); st <- list(Ava = d$LA, Avb = d$RA, Bva = d$LB, Bvb = d$RB, pre_A = rep(0, nrow(d)), pre_B = rep(0, nrow(d)))
PP <- lapply(MM, function(m) sapply(subs, function(sn) { e <- ml[[m]][ml[[m]]$SubjectNumber == sn, ]; model_p(mods[[m]], unlist(e[1, mods[[m]]$pars]), st) })); names(PP) <- MM
dis <- function(a, b) round(100 * mean((PP[[a]] > .5) != (PP[[b]] > .5)), 1)
cat(sprintf("\ndisagreement on 2,000 simulated conflict trials (extended range): NA3 vs NA0 %.1f%% (manuscript 8.4), NA3 vs NA1 %.1f%% (manuscript 3.6)\n", dis("NA3", "NA0"), dis("NA3", "NA1")))

## ---- panel a ----
n3 <- ml$NA3; praise <- n3[n3$Condition == "praise", ]; blame <- n3[n3$Condition == "blame", ]
cat("\nn praise", nrow(praise), " n blame", nrow(blame), "\n")
qmap <- function(x, ref) { u <- (rank(x, ties.method = "average") - 0.5) / length(x); as.numeric(quantile(ref, u, type = 7)) }
shift <- praise; shift$q <- qmap(praise$q, blame$q)
short <- seq(0, 0.9, by = 0.01); LAc <- 15; LBc <- 10; RBc <- 0.95
sA <- list(Ava = rep(LAc, length(short)), Avb = RBc - short, Bva = rep(LBc, length(short)), Bvb = rep(RBc, length(short)), pre_A = rep(0, length(short)), pre_B = rep(0, length(short)))
pmat <- function(par) sapply(seq_len(nrow(par)), function(i) model_p(mods$NA3, unlist(par[i, mods$NA3$pars]), sA))   # grid x participants
M <- list("Blameworthy" = pmat(blame), "Praiseworthy" = pmat(praise), "Praiseworthy, only q moved to blameworthy" = pmat(shift))
cross <- function(x, p) { k <- which(p < .5)[1]; if (is.na(k) || k == 1) return(NA_real_); x[k - 1] + (0.5 - p[k - 1]) * (x[k] - x[k - 1]) / (p[k] - p[k - 1]) }
x100 <- 100 * short; B <- 2000
boot <- lapply(M, function(m) { cur <- t(sapply(seq_len(B), function(b) rowMeans(m[, sample(ncol(m), replace = TRUE), drop = FALSE]))); list(cur = cur) })
da <- do.call(rbind, lapply(names(M), function(nm) { cur <- boot[[nm]]$cur; data.frame(x = x100, P = rowMeans(M[[nm]]), lo = apply(cur, 2, quantile, .025), hi = apply(cur, 2, quantile, .975), curve = nm) }))
cr <- do.call(rbind, lapply(names(M), function(nm) { cb <- apply(boot[[nm]]$cur, 1, function(p) cross(x100, p)); data.frame(curve = nm, x = cross(x100, rowMeans(M[[nm]])), lo = quantile(cb, .025, na.rm = TRUE), hi = quantile(cb, .975, na.rm = TRUE), n_na = sum(is.na(cb))) }))
cat("\npanel a: shortfall (percentage points) at which P = 0.5, with 95% bootstrap interval (participants resampled, 2,000)\n"); print(cr, digits = 3, row.names = FALSE)
cat("difference praiseworthy minus blameworthy (points), bootstrap (paired resampling not possible: independent groups, resampled separately):\n")
cb <- lapply(names(M), function(nm) apply(boot[[nm]]$cur, 1, function(p) cross(x100, p))); names(cb) <- names(M)
for (k in 2:3) { dd <- cb[[k]] - cb[[1]]; cat(names(M)[k], "minus Blameworthy:", round(cr$x[k] - cr$x[1], 1), " 95% interval", round(quantile(dd, c(.025, .975), na.rm = TRUE), 1), "\n") }
dd <- cb[[2]] - cb[[3]]; cat("Praiseworthy minus q moved:", round(cr$x[2] - cr$x[3], 1), " 95% interval", round(quantile(dd, c(.025, .975), na.rm = TRUE), 1), "\n")
share <- (cr$x[2] - cr$x[3]) / (cr$x[2] - cr$x[1]); cat("share of the framing difference in crossing point that moving q alone reproduces:", round(100 * share), "%\n")
cat("mean q: blame", round(mean(blame$q), 2), " praise", round(mean(praise$q), 2), "; medians", round(median(blame$q), 2), round(median(praise$q), 2), "\n")

## ---- panel b and c ----
LBg <- seq(3, 40, length.out = 150); RBg <- seq(0.25, 1, length.out = 76)
mcol <- c(NA0 = "#9a9a9a", NA1 = "#0072B2", NA3 = "#000000"); mlt <- c(NA0 = "solid", NA1 = "dashed", NA3 = "solid"); mlw <- c(NA0 = 1.3, NA1 = 0.55, NA3 = 0.55)
db <- do.call(rbind, lapply(MM, function(m) data.frame(x = LBg, y = sapply(LBg, function(L) need(vf[[m]], L, 0.5, 0.25)), model = m)))
dc <- do.call(rbind, lapply(MM, function(m) data.frame(x = 100 * RBg, y = sapply(RBg, function(R) need(vf[[m]], 10, R, R - 0.25)), model = m)))
## per-participant NA3 distribution
ind <- function(par) { f <- valf("NA3", unlist(par[pcols])); list(b = sapply(LBg, function(L) need(f, L, 0.5, 0.25)), c = sapply(RBg, function(R) need(f, 10, R, R - 0.25))) }
IND <- lapply(seq_len(nrow(n3)), function(i) ind(n3[i, ]))
Ib <- sapply(IND, `[[`, "b"); Ic <- sapply(IND, `[[`, "c")
cat("\nper-participant NA3 trade-off: participants with an undefined price (no finite extra years below 1,000) in panel b grid:", sum(colSums(is.na(Ib)) > 0), "of", ncol(Ib), "; at L_B = 10:", sum(is.na(Ib[which.min(abs(LBg - 10)), ])), "\n")
cat("panel c grid:", sum(colSums(is.na(Ic)) > 0), "of", ncol(Ic), "with an undefined price somewhere; at R_B = 50%:", sum(is.na(Ic[which.min(abs(RBg - .5)), ])), "\n")
qs <- function(v) quantile(v, c(.25, .5, .75), na.rm = TRUE)
cat("NA3 per-participant price at L_B = 10, R_B = 50%: quartiles", round(qs(Ib[which.min(abs(LBg - 10)), ]), 2), "; maximum", round(max(Ib[which.min(abs(LBg - 10)), ], na.rm = TRUE), 1), "\n")
cat("share of participant x grid cells undefined / above 40 years (b):", round(100 * mean(is.na(Ib)), 1), "/", round(100 * mean(Ib > 40, na.rm = TRUE), 1), "%\n")
cat("same (c):", round(100 * mean(is.na(Ic)), 1), "/", round(100 * mean(Ic > 40, na.rm = TRUE), 1), "%\n")
cat("median of per-participant prices vs price at median parameters, NA3 (b) at L_B = 3, 10, 19, 40:\n"); ix <- sapply(c(3, 10, 19, 40), function(L) which.min(abs(LBg - L)))
print(rbind(per_participant_median = apply(Ib[ix, ], 1, median, na.rm = TRUE), median_params = db$y[db$model == "NA3"][ix]), digits = 3)
band_ok <- mean(is.na(Ib)) < 0.02 && mean(Ib > 40, na.rm = TRUE) < 0.1
cat("IQR band for NA3 shown:", band_ok, "\n")
write.csv(rbind(cbind(panel = "b", db), cbind(panel = "c", dc)), file.path(SIM_DIR, "tables/fig2_new_panel_bc_data.csv"), row.names = FALSE)

## ---- plotting ----
FONT <- "Arial"; BS <- 6
th <- theme_classic(base_size = BS, base_family = FONT) + theme(axis.line = element_line(linewidth = 0.25), axis.ticks = element_line(linewidth = 0.25), axis.text = element_text(size = BS, colour = "black"),
  axis.title = element_text(size = BS), plot.title = element_text(size = BS + 0.5, face = "plain", margin = margin(b = 1)), plot.subtitle = element_text(size = BS, colour = "grey30", margin = margin(b = 2)),
  plot.margin = margin(2, 4, 1, 2), legend.key.height = unit(2.5, "mm"), legend.key.width = unit(7, "mm"), legend.text = element_text(size = BS), legend.margin = margin(0, 0, 0, 0))
tag <- function(l) theme(plot.tag = element_text(face = "bold", size = 8, family = FONT), plot.tag.position = c(0, 1))
acol <- c("Blameworthy" = "#1b9e77", "Praiseworthy" = "#d95f02", "Praiseworthy, only q moved to blameworthy" = "#7570b3")
pa <- ggplot(da, aes(x, P, colour = curve, fill = curve)) + geom_hline(yintercept = 0.5, colour = "grey60", linewidth = 0.25, linetype = "dotted") +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) + geom_line(linewidth = 0.35) +
  geom_point(data = cr, aes(x = x, y = 0.5), inherit.aes = FALSE, colour = acol[cr$curve], size = 1.1) +
  annotate("text", x = 2, y = 0.5, label = "indifference", size = BS / .pt, colour = "grey35", hjust = 0, vjust = -0.6, family = FONT) +
  scale_colour_manual(values = acol, guide = "none") + scale_fill_manual(values = acol, guide = "none") +
  scale_x_continuous(breaks = seq(0, 90, 10), limits = c(0, 90), expand = expansion(mult = c(0.01, 0.01))) + scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, .25), expand = expansion(mult = c(0.01, 0.02))) +
  labs(x = "How much worse the focal candidate's record is (percentage points)", y = "Probability of choosing the longer-life focal candidate") + th
cr$lab <- sprintf("%.0f", cr$x)
pa <- pa +
  annotate("text", x = cr$x[1] - 1, y = 0.30, label = paste0(cr$lab[1], ""), colour = acol[1], size = BS / .pt, family = FONT, hjust = 1) +
  annotate("text", x = cr$x[3] + 0, y = 0.20, label = cr$lab[3], colour = acol[3], size = BS / .pt, family = FONT, hjust = 0.5) +
  annotate("text", x = cr$x[2] + 1, y = 0.30, label = cr$lab[2], colour = acol[2], size = BS / .pt, family = FONT, hjust = 0) +
  annotate("segment", x = 52, xend = 57, y = 0.96, yend = 0.96, colour = acol[2], linewidth = 0.5) +
  annotate("text", x = 59, y = 0.96, label = "Praiseworthy", colour = acol[2], size = BS / .pt, family = FONT, hjust = 0, fontface = "bold") +
  annotate("segment", x = 52, xend = 57, y = 0.855, yend = 0.855, colour = acol[3], linewidth = 0.5) +
  annotate("text", x = 59, y = 0.855, label = "Praiseworthy,
q moved to
blameworthy", colour = acol[3], size = BS / .pt, family = FONT, hjust = 0, fontface = "bold", lineheight = 0.9, vjust = 0.5) +
  annotate("segment", x = 52, xend = 57, y = 0.73, yend = 0.73, colour = acol[1], linewidth = 0.5) +
  annotate("text", x = 59, y = 0.73, label = "Blameworthy", colour = acol[1], size = BS / .pt, family = FONT, hjust = 0, fontface = "bold")

pb <- ggplot()
if (band_ok) pb <- pb + geom_ribbon(data = data.frame(x = LBg, lo = apply(Ib, 1, quantile, .25, na.rm = TRUE), hi = apply(Ib, 1, quantile, .75, na.rm = TRUE)), aes(x, ymin = lo, ymax = hi), fill = "black", alpha = 0.10)
for (m in rev(MM)) pb <- pb +
  geom_line(data = transform(db[db$model == m, ], model = factor(model, levels = MM)), aes(x, y, colour = model, linetype = model, linewidth = model))
sc <- list(scale_colour_manual(values = mcol, name = NULL), scale_linetype_manual(values = mlt, name = NULL), scale_linewidth_manual(values = mlw, name = NULL))
pb <- pb + sc + scale_x_continuous(breaks = c(3, 10, 19, 30, 40), expand = expansion(mult = c(0.01, 0.02))) + scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Rival's benefit (years)", y = "Extra years needed to offset\na 25-point worse record") + th
pc <- ggplot()
for (m in rev(MM)) pc <- pc + geom_line(data = transform(dc[dc$model == m, ], model = factor(model, levels = MM)), aes(x, y, colour = model, linetype = model, linewidth = model), lineend = "butt", show.legend = FALSE)
pc <- pc + sc + scale_x_continuous(breaks = seq(25, 100, 15), expand = expansion(mult = c(0.01, 0.02))) + scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Rival's record (percent responsible)", y = "Extra years needed to offset\na 25-point worse record") + th
leg <- theme(legend.position = "bottom", legend.box.margin = margin(0, 0, 0, 0))
fig <- (pa + tag("a")) + (pb + tag("b")) + (pc + tag("c")) + plot_layout(widths = c(1.1, 1, 1), guides = "collect") + plot_annotation(tag_levels = list(c("a", "b", "c"))) & leg &
  theme(plot.tag = element_text(face = "bold", size = 8, family = FONT))
fd <- file.path(SIM_DIR, "figures"); W <- 183; H <- 70
save2 <- function(p, nm, w, h) { ggsave(file.path(fd, paste0(nm, ".pdf")), p, width = w, height = h, units = "mm", device = cairo_pdf); ggsave(file.path(fd, paste0(nm, ".png")), p, width = w, height = h, units = "mm", dpi = 600, bg = "white") }
save2(fig, "Fig2_new", W, H)
for (i in 1:3) save2(list(pa, pb, pc)[[i]] + plot_annotation(tag_levels = list(letters[i])) & theme(plot.tag = element_text(face = "bold", size = 8, family = FONT), legend.position = if (i == 1) "none" else "bottom"), paste0("Fig2", letters[i], "_new"), W / 3 + 8, H)

## ---- supplement: value curves (old panel a) ----
Ly <- seq(1, 40, length.out = 200); Rp <- seq(0, 100, length.out = 101)
m0 <- med$NA0; m1 <- med$NA1; m3 <- med$NA3
sv <- rbind(
  data.frame(x = Ly, v = m0["p"] * (Ly - 1), a = "Benefit (years)", model = "NA0"), data.frame(x = Ly, v = m1["p"] * (Ly^m1["alpha"] - 1), a = "Benefit (years)", model = "NA1"),
  data.frame(x = Ly, v = m3["p"] * (Ly^m3["alpha"] - 1), a = "Benefit (years)", model = "NA3"),
  data.frame(x = Rp, v = m0["q"] * Rp / 100, a = "Responsibility (%)", model = "NA0"), data.frame(x = Rp, v = m1["q"] * Rp / 100, a = "Responsibility (%)", model = "NA1"),
  data.frame(x = Rp, v = m3["q"] * w3(Rp / 100, m3["beta"], m3["theta"]), a = "Responsibility (%)", model = "NA3"))
sv$a <- factor(sv$a, levels = c("Benefit (years)", "Responsibility (%)"))
sv$model <- factor(sv$model, levels = MM, labels = c("NA0: linear in L, linear in R", "NA1: power of L, linear in R", "NA3: power of L, sigmoid in R"))
band <- data.frame(xmin = 3, xmax = 19, a = factor("Benefit (years)", levels = levels(sv$a)))
ps <- ggplot(sv, aes(x, v)) + geom_rect(data = band, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf), inherit.aes = FALSE, fill = "grey92") +
  geom_line(linewidth = 0.5, colour = "black") + facet_grid(model ~ a, scales = "free", switch = "x", labeller = label_wrap_gen(22)) +
  labs(x = NULL, y = "Value added (log-odds), comparable within a model only", title = "Value added by each attribute, by model",
       subtitle = "Median maximum-likelihood parameters (n = 172). Heights are not comparable across models because p and q differ by model. Grey band: task range for benefit.") +
  th + theme(strip.placement = "outside", strip.background = element_blank(), strip.text = element_text(size = BS + 1, face = "bold", lineheight = 0.9), panel.spacing = unit(3, "mm"), plot.subtitle = element_text(size = BS))
ggsave(file.path(fd, "Supplement_value_curves.pdf"), ps, width = 183, height = 150, units = "mm", device = cairo_pdf); ggsave(file.path(fd, "Supplement_value_curves.png"), ps, width = 183, height = 150, units = "mm", dpi = 600, bg = "white")
sink()
