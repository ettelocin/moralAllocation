# sim_cond_ml.R
# EXPLORATORY. Recovery of condition differences (see sim_cond_analyze.R). Per-participant maximum-likelihood N.3 (theta <= 1; bounds p, q in [-100, 100] / [-100, 5000], alpha, beta <= 5,
# r <= 50; 25 random starts) on the simulated data sim_n3w_data.csv. Raw parameters are saved (sim_n3_analyze2.R saved only derived quantities).
# Usage: Rscript sim_cond_ml.R [cores=8]
# Output: estimates/sim_cond_ml_est.csv (SubjectNumber, p, q, alpha, beta, theta, r)
# Author: N. Sullivan. Questions: n.sullivan@lse.ac.uk
suppressPackageStartupMessages(library(parallel))
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))
args <- commandArgs(TRUE); cores <- if (length(args) && grepl("^cores=", args[1])) as.integer(sub("cores=", "", args[1])) else 8
D <- read.csv(file.path(here, "sim_n3w_data.csv")); subs <- sort(unique(D$SubjectNumber))
vf <- function(x, L, R, pre) x[1] * L^x[3] + x[2] * (R^x[4] / (R^x[4] + x[5]^x[4])) + x[6] * pre
ml_fit <- function(s) {
  d <- D[D$SubjectNumber == s, ]; set.seed(1000 + s)
  nll <- function(x) { eta <- vf(x, d$lifeL, d$rL, d$pL) - vf(x, d$lifeR, d$rR, d$pR); -sum(d$choseL * plogis(eta, log.p = TRUE) + (1 - d$choseL) * plogis(-eta, log.p = TRUE)) }
  best <- list(value = Inf)
  for (k in 1:25) { x0 <- c(runif(1, -20, 40), runif(1, -20, 100), runif(1, .1, 2), runif(1, .3, 3), runif(1, .1, 1), runif(1, 0, 3))
    o <- try(optim(x0, nll, method = "L-BFGS-B", lower = c(-100, -100, .01, .01, .01, 0), upper = c(100, 5000, 5, 5, 1, 50)), silent = TRUE)
    if (!inherits(o, "try-error") && is.finite(o$value) && o$value < best$value) best <- o }
  c(SubjectNumber = s, setNames(best$par, c("p", "q", "alpha", "beta", "theta", "r")))
}
cl <- makeCluster(cores); clusterExport(cl, c("D", "vf", "ml_fit"), envir = environment())
est <- parLapplyLB(cl, subs, ml_fit, chunk.size = 1); stopCluster(cl)
write.csv(as.data.frame(do.call(rbind, est)), file.path(here, "estimates", "sim_cond_ml_est.csv"), row.names = FALSE)
cat("ML fits written:", length(est), "\n")
