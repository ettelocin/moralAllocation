# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# test_strategy_sim.R: does strategy_binval reproduce the choice probabilities of the JAGS model? (2026-10-23)
# For several models and participants: run the JAGS model for a short chain, take one posterior draw of the parameters together with the binval of the SAME iteration, then evaluate
# binval with strategy_binval at those parameter values. The two must agree to rounding. Run from the top folder of the release:  Rscript strategy/test_strategy_sim.R [models=NA2,NA4,AP5,RP2,AA0,NP1] [subjects=1,88]
suppressPackageStartupMessages(library(rjags))
args <- commandArgs(TRUE); kv <- function(k, d) { h <- args[startsWith(args, paste0(k, "="))]; if (length(h)) sub(paste0(k, "="), "", h[1], fixed = TRUE) else d }
models <- strsplit(kv("models", "NA2,NA4,AP5,RP2,AA0,NP1"), ",")[[1]]; subs <- as.integer(strsplit(kv("subjects", "1,88"), ",")[[1]])
top <- normalizePath(file.path("..")); mdir <- file.path("strategy", "models")
source("strategy/strategy_sim.R")
fb <- sort(list.files(file.path("rawData", "Raw_Data_Blame"), pattern = "_WRKdata[.]csv$", full.names = TRUE))
fp <- sort(list.files(file.path("rawData", "Raw_Data_Praise"), pattern = "_WRKdata[.]csv$", full.names = TRUE))
files <- c(fb, fp); cond <- c(rep("blame", length(fb)), rep("praise", length(fp)))
load.module("dic", quiet = TRUE)
res <- list()
for (s in subs) {
  T <- read.delim(files[s], strip.white = TRUE, check.names = FALSE); nm <- names(T); nm[duplicated(nm)] <- paste0(nm[duplicated(nm)], ".B"); names(T) <- nm
  set.seed(100 + s)
  v2 <- function(x) { x <- if (cond[s] == "blame") 1 - x else x; x[x == 0] <- x[x == 0] + 0.01 * runif(1); x[x == 1] <- x[x == 1] - 0.01 * runif(1); x }
  n <- nrow(T); col <- function(x) matrix(as.numeric(x), n, 1)
  dat <- list(choicedata = col(as.numeric(T$Who == T$PsnA_loct)), choiceAva = col(T$PsnA_V1), choiceAvb = col(v2(T$PsnA_V2)), choiceBva = col(T$PsnB_V1), choiceBvb = col(v2(T$PsnB_V2)),
              pApreSlct = col(T$PsnA_preSelected), pBpreSlct = col(T$PsnB_preSelected), numSubject = 1, numTrials = n)
  for (m in models) {
    mf <- file.path(mdir, paste0("kidney_decisions_IND_", m, ".txt")); mtxt <- readLines(mf, warn = FALSE)
    pr <- regmatches(mtxt, regexec("^[[:space:]]*([A-Za-z]+)[[]j[]][[:space:]]*~[[:space:]]*dunif[(][[:space:]]*([-0-9.]+)[[:space:]]*,[[:space:]]*([-0-9.]+)[[:space:]]*[)]", mtxt)); pr <- pr[lengths(pr) == 4]
    pars <- sapply(pr, `[`, 2); lo <- as.numeric(sapply(pr, `[`, 3)); hi <- as.numeric(sapply(pr, `[`, 4))
    ok <- FALSE
    for (att in 1:6) {                                                                    # a start that JAGS accepts (choice probabilities of exactly 0 or 1 are rejected)
      init <- setNames((lo + hi) / 2 * runif(length(pars), 0.6, 1.4), pars)             # central values with jitter, and a small phi (the sensitivity), so no probability is exactly 0 or 1
      if ("phi" %in% pars) init[["phi"]] <- 0.02 * att; if ("alpha" %in% pars) init[["alpha"]] <- 0.5; if ("beta" %in% pars) init[["beta"]] <- 1; init <- pmin(pmax(init, lo + 1e-3 * (hi - lo)), hi - 1e-3 * (hi - lo)); init <- as.list(init)
      jm <- tryCatch(jags.model(mf, data = dat, inits = c(init, list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = 7 + att)), n.chains = 1, n.adapt = 200, quiet = TRUE), error = function(e) NULL)
      if (!is.null(jm)) { ok <- TRUE; break }
    }
    if (!ok) { cat(m, "participant", s, ": no valid start found\n"); next }
    js <- jags.samples(jm, c(pars, "binval"), n.iter = 5, progress.bar = "none")
    k <- 3                                                                                # the third of the 5 draws
    pv <- setNames(lapply(pars, function(p) js[[p]][1, k, 1]), pars)
    ref <- as.numeric(js$binval[, 1, k, 1]); mine <- strategy_binval(mf, dat, pv)
    res[[length(res) + 1]] <- data.frame(model = m, subject = s, n_trials = n, max_abs_diff = max(abs(ref - mine)), mean_p = mean(mine))
  }
}
R <- do.call(rbind, res); print(R, row.names = FALSE)
cat("\nlargest absolute difference over all tests:", format(max(R$max_abs_diff), digits = 3), "\n")
