# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# recovery_simulator_check.R: how accurate is the Euler simulator (sim_ddm in ddm_common.R) used to make the recovery datasets?
# Constant-drift diffusion with parameters of real participants (static full DDM estimates) is simulated at several time steps and compared with the exact
# first-passage distribution (Navarro and Fuss series, unit noise, absorbing boundaries 0 and a, start z a, drift v). Compares P(upper) and response-time
# quantiles at each boundary. The tDDM and aDDM simulators use the same scheme, with time-varying drift.
# Run from ddm/:  Rscript recovery_simulator_check.R [n=20000] [dts=0.002,0.001,0.0005]
args <- commandArgs(TRUE); kv <- function(k, d) { h <- args[startsWith(args, paste0(k, "="))]; if (length(h)) sub(paste0(k, "="), "", h[1]) else d }
n <- as.integer(kv("n", "20000")); dts <- as.numeric(strsplit(kv("dts", "0.002,0.001,0.0005"), ",")[[1]])
source("ddm_common.R")
E <- read.csv("estimates/static_DDM_full_stan_param_ests.csv", check.names = FALSE)
d <- read.csv("../paper_cache/stage/data_LR.csv")
set.seed(20261022)
sub <- c(1, 20, 58, 96, 134, 173)                     # the pre-specified participants (blame and praise)
# first-passage density at the LOWER boundary 0 for start w = z (relative), drift v, boundary a, unit noise (decision time u > 0): large-time series, K terms
f_lower <- function(u, a, v, w, K = 2000) {
  k <- 1:K
  vapply(u, function(ui) (pi / a^2) * exp(-v * a * w - v^2 * ui / 2) * sum(k * exp(-k^2 * pi^2 * ui / (2 * a^2)) * sin(k * pi * w)), 0)
}
exact <- function(a, v, w, qs) {
  u <- seq(0.002, 80, by = 0.002)   # long enough that the slow tail is not cut off
  lo <- f_lower(u, a, v, w); up <- f_lower(u, a, -v, 1 - w)            # upper boundary = lower boundary with mirrored drift and start
  p_up <- sum(up) * 0.002; p_lo <- sum(lo) * 0.002
  q <- function(f, p) { cdf <- cumsum(f) * 0.002 / p; sapply(qs, function(x) u[which(cdf >= x)[1]]) }
  list(p_up = p_up / (p_up + p_lo), q_up = q(up, p_up), q_lo = q(lo, p_lo))
}
qs <- c(0.1, 0.3, 0.5, 0.7, 0.9)
res <- list()
for (s in sub) {
  e <- E[E$SubjectNumber == s, ]; x <- d[d$SubjectNumber == s, ]
  a <- e$a; t0 <- e$t
  # a typical trial: mean drift of the participant's trials, mean start
  p <- unlist(e[, names(e) != "SubjectNumber"])
  tp <- ddm_trial_pars("static_DDM_full_stan", p, order_trials(x))
  for (dir in c("typical", "strong")) {
    v <- if (dir == "typical") median(abs(tp$v2)) else quantile(abs(tp$v2), 0.9); w <- median(tp$z)
    ex <- exact(a, v, w, qs)
    for (dt in dts) {
      sm <- sim_ddm(rep(v, n), rep(v, n), rep(0, n), rep(w, n), a, 0, dt = dt)
      up <- sm$resp == 1; q <- function(r) quantile(r, qs, names = FALSE, na.rm = TRUE)
      res[[length(res) + 1]] <- data.frame(subject = s, drift = dir, v = round(v, 3), a = round(a, 2), w = round(w, 2), dt = dt,
        p_up_exact = round(ex$p_up, 4), p_up_sim = round(mean(up, na.rm = TRUE), 4),
        med_up_exact = round(ex$q_up[3], 3), med_up_sim = round(q(sm$rt[up])[3], 3), q90_up_exact = round(ex$q_up[5], 3), q90_up_sim = round(q(sm$rt[up])[5], 3),
        med_lo_exact = round(ex$q_lo[3], 3), med_lo_sim = round(q(sm$rt[!up])[3], 3))
    }
  }
}
R <- do.call(rbind, res); R$d_med_up <- R$med_up_sim - R$med_up_exact; R$d_p <- R$p_up_sim - R$p_up_exact
print(R, row.names = FALSE)
cat("\nBy time step: mean absolute error of P(upper) and of the upper-boundary median RT (s); sampling error of P at n =", n, "is about", round(0.5 / sqrt(n), 4), "\n")
print(aggregate(cbind(abs_dp = abs(d_p), abs_dmed = abs(d_med_up), bias_med = d_med_up) ~ dt, R, mean), digits = 3)
write.csv(R, "estimates/recovery_simulator_check.csv", row.names = FALSE)
