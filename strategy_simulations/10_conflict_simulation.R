# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# 10_conflict_simulation.R: demonstration of how N.0 (expected value), N.1 (expected utility) and N.3 differ on CONFLICT trials only, with attribute values extended beyond the task range.
# A conflict trial pairs a candidate with the higher life expectancy (L) and the lower responsibility (R) against a candidate with the lower L and the higher R. Candidate A is always the higher-L candidate.
# Every participant's maximum-likelihood parameters (tables/ml) are used for each model; the trials are simulated, not the real trials (demonstration only; extended values extrapolate the fitted models).
#   1  random conflict trials, task range (L 3 to 19 years, R 0.05 to 0.95) and extended range (L 1 to 40 years, R 0.01 to 0.99): disagreement between models, share choosing the higher-L candidate
#   2  trade-off: extra years of L that offset 25 percentage points less R, median parameters, other candidate at 2 to 40 years
#   3  panel data for Fig. 2b: P(choose the higher-L candidate) against the shortfall in R, praise participants with their own N.3 parameters, with q moved to the blame distribution, and blame participants
# Output: tables/conflict_simulation.txt, tables/panels_10.rds
source("strategy_simulations/sim_lib.R")
source(file.path(SIM_DIR, "ml_lib.R"))
sink(file.path(SIM_DIR, "tables/conflict_simulation.txt"), split = TRUE)
ml <- lapply(c("NA0", "NA1", "NA3"), function(m) readRDS(file.path(SIM_DIR, "tables/ml", paste0(m, ".rds")))); names(ml) <- c("N.0", "N.1", "N.3")
mods <- list(N.0 = read_model("NA0"), N.1 = read_model("NA1"), N.3 = read_model("NA3"))
subs <- sort(unique(ml$N.3$SubjectNumber)); cat("participants", length(subs), "\n")
pred <- function(m, s) sapply(subs, function(sn) { e <- ml[[m]][ml[[m]]$SubjectNumber == sn, ]; model_p(mods[[m]], unlist(e[1, mods[[m]]$pars]), s) })   # trials x participants

make_trials <- function(n, Lr, Rr, seed) {
  set.seed(seed); L1 <- runif(3 * n, Lr[1], Lr[2]); L2 <- runif(3 * n, Lr[1], Lr[2]); R1 <- runif(3 * n, Rr[1], Rr[2]); R2 <- runif(3 * n, Rr[1], Rr[2])
  k <- which((L1 - L2) * (R1 - R2) < 0)[seq_len(n)]
  hi <- L1[k] > L2[k]                                           # candidate A = the higher-L candidate
  data.frame(LA = ifelse(hi, L1[k], L2[k]), RA = ifelse(hi, R1[k], R2[k]), LB = ifelse(hi, L2[k], L1[k]), RB = ifelse(hi, R2[k], R1[k]))
}
stim <- function(d) list(Ava = d$LA, Avb = d$RA, Bva = d$LB, Bvb = d$RB, pre_A = rep(0, nrow(d)), pre_B = rep(0, nrow(d)))
run <- function(lab, Lr, Rr) {
  d <- make_trials(2000, Lr, Rr, 20261103); P <- lapply(names(mods), function(m) pred(m, stim(d))); names(P) <- names(mods)   # P = probability that the higher-L candidate is chosen
  cat(sprintf("\n=== %s: L %g to %g years, R %g to %g; %d conflict trials x %d participants\n", lab, Lr[1], Lr[2], Rr[1], Rr[2], nrow(d), length(subs)))
  dis <- function(a, b) c(disagree = 100 * mean((P[[a]] > .5) != (P[[b]] > .5)), mean_abs_dP = 100 * mean(abs(P[[a]] - P[[b]])))
  print(round(rbind("N.3 vs N.0" = dis("N.3", "N.0"), "N.3 vs N.1" = dis("N.3", "N.1"), "N.1 vs N.0" = dis("N.1", "N.0")), 1))
  mL <- (d$LA + d$LB) / 2; mR <- (d$RA + d$RB) / 2
  tab <- function(g, nm) { cat("share of choices of the higher-L candidate (%), by", nm, "\n")
    print(round(do.call(rbind, lapply(split(seq_len(nrow(d)), g), function(k) sapply(P, function(p) 100 * mean(p[k, ] > .5)))), 1)) }
  tab(cut(mL, quantile(mL, 0:3 / 3), include.lowest = TRUE, labels = c("low", "middle", "high")), "mean L of the pair (terciles)")
  tab(cut(mR, quantile(mR, 0:3 / 3), include.lowest = TRUE, labels = c("low", "middle", "high")), "mean R of the pair (terciles)")
  invisible(list(d = d, P = P))
}
r1 <- run("task range", c(3, 19), c(0.05, 0.95)); r2 <- run("extended range", c(1, 40), c(0.01, 0.99))

cat("\n2. extra years of L that offset 25 percentage points less R (median parameters); other candidate B has R = 0.5 and A has R = 0.25\n")
md <- function(m) { x <- ml[[m]]; sapply(x[intersect(names(x), c("p", "q", "alpha", "beta", "theta"))], median) }
m0 <- md("N.0"); m1 <- md("N.1"); m3 <- md("N.3"); w3 <- function(r, b, th) r^b / (r^b + th^b)
val <- list(N.0 = function(L, R) m0["p"] * L + m0["q"] * R, N.1 = function(L, R) m1["p"] * L^m1["alpha"] + m1["q"] * R,
            N.3 = function(L, R) m3["p"] * L^m3["alpha"] + m3["q"] * w3(R, m3["beta"], m3["theta"]))
need <- function(f, LB, RB, RA) { g <- function(L) f(L, RA) - f(LB, RB); uniroot(g, c(LB, 1000), tol = 1e-8)$root - LB }
LBs <- c(2, 5, 10, 20, 30, 40)
tt <- sapply(val, function(f) sapply(LBs, function(LB) need(f, LB, 0.5, 0.25))); rownames(tt) <- paste0("B = ", LBs, " years"); print(round(tt, 2))
cat("\nthe same for R: extra years that offset a 25-point lower R at B's R = 0.9, 0.5, 0.3 (B at 10 years)\n")
tr <- sapply(val, function(f) sapply(c(0.9, 0.5, 0.3), function(RB) need(f, 10, RB, RB - 0.25))); rownames(tr) <- paste0("R of B = ", c(0.9, 0.5, 0.3)); print(round(tr, 2))

cat("\n3. panel data for Fig. 2b\n")
n3 <- ml$N.3; praise <- n3[n3$Condition == "praise", ]; blame <- n3[n3$Condition == "blame", ]
qmap <- function(x, ref) { u <- (rank(x, ties.method = "average") - 0.5) / length(x); as.numeric(quantile(ref, u, type = 7)) }
shift <- praise; shift$q <- qmap(praise$q, blame$q)
RBc <- 0.95; short <- seq(0, 0.9, length.out = 91); LBc <- 10; LAc <- 15       # A has 5 more years and a lower R by 'short'; B has 10 years and R = 0.95
s <- list(Ava = rep(LAc, length(short)), Avb = RBc - short, Bva = rep(LBc, length(short)), Bvb = rep(RBc, length(short)), pre_A = rep(0, length(short)), pre_B = rep(0, length(short)))
avg <- function(par) rowMeans(sapply(seq_len(nrow(par)), function(i) model_p(mods$N.3, unlist(par[i, mods$N.3$pars]), s)))
pd <- rbind(data.frame(x = 100 * short, P = avg(praise), scenario = "Praise Baseline"), data.frame(x = 100 * short, P = avg(shift), scenario = "Shift q"), data.frame(x = 100 * short, P = avg(blame), scenario = "Blame (Fitted)"))
ind <- function(d) { k <- which(d$P < .5)[1]; if (is.na(k)) NA else d$x[k] }
cat("responsibility shortfall (points) at which the higher-L candidate stops being preferred (P < 0.5):\n"); print(sapply(split(pd, pd$scenario), ind))
cat("probability of choosing the higher-L candidate at a 20-point shortfall:\n"); print(sapply(split(pd, pd$scenario), function(d) round(d$P[abs(d$x - 20) < 1e-6], 3)))
saveRDS(list(pd = pd, params = list(LB = LBc, LA = LAc, RB = RBc)), file.path(SIM_DIR, "tables/panels_10.rds"))
sink()
