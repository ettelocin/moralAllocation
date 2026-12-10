# Strategy-model code: first author S. Yin; edited by N. Sullivan. Questions: n.sullivan@lse.ac.uk
# fit_strategy_models.R
# Fits the 36 decision-strategy models of the paper with JAGS from R (rjags),
# one participant at a time, and writes the estimates and fit statistics as CSV.
#
# It uses the 36 JAGS model files (strategy/models/kidney_decisions_IND_<model>.txt)
# and takes the parameter count k of each model, and the starting values, from
# strategy/models/model_settings.csv. The data are read from the raw
# per-participant CSV files.
#
# Settings (defaults; each can be switched)
#   Trials     Catch trials and trials with a response time outside rt_min..rt_max
#              (0.5 to 15 s, the limits used for the DDM data) are excluded.
#                                                           [trials=all uses all 351 recorded trials]
#   Starts     Each chain starts from its own values (the listed starting
#              value times a random factor between 0.5 and 2), so R-hat can
#              detect non-convergence.            [inits=script: the same point for all chains]
#   Length     Set by burnin, samples and thin (defaults 1,000 / 5,000 / 1).
#   DIC        Dbar + pD with pD = Dbar - D(posterior mean), the deviance being
#              evaluated at the posterior mean of each trial's choice
#              probability. An alternative, pD = Dbar - min(D), is also written
#              out as DIC_alt.
#   WAIC       From the pointwise log likelihood (the DDMs use WAIC too).
#   One JAGS run per participant. The model has independent priors per
#              participant, so the posterior is the same as in a joint run.
#   Posterior mean choice probability from binval (the probability) and not
#              prdkdata (0/1 draws from it): same expectation, no simulation noise.
#   Seeds are set. Starting values for parameters a model lacks are dropped.
# Coding of the data: choice = candidate A chosen; second attribute = proportion under
# praise framing and 1 - proportion under blame framing; exact 0 or 1 moved inward by up
# to 0.01. BIC = -2 LL + k log(N) with LL at the posterior mean choice probabilities.
#
# Convergence is reported for each parameter and also for the deviance and for
# the products phi*p, phi*q and phi*r. In every model the choice probability
# depends on phi only through phi times the value difference, so phi and the
# weights p, q, r are identified only through their products and the bounds of
# their priors. See strategy/README.txt.
#
# Usage
#   Rscript fit_strategy_models.R raw=<rawData> models=<strategy/models> cache=<dir> estimates=<dir> [key=value ...]
#   participants  [none] CSV with columns SubjectNumber, included (from pv1_build_trials.m); none = everyone
#   subjects      [all] or comma list;  only_models [all] or comma list such as NA2,NA4
#   trial_table   [none] path of the DDM trial table (data_LR.csv); with it, trials=table is the default: the fit uses exactly those trials
#   trials        [table if trial_table is given, else clean], clean or all;  rt_min [0.5]  rt_max [15]
#   inits         [dispersed] or script
#   chains [3]  burnin [1000]  samples [5000]  thin [1]  seed [20261011]  cores [2]  run [1]
# Fits are cached per setting: <cache>/<trials>_<inits>_b<burnin>_s<samples>_t<thin>/<model>/.
#
# Output in <estimates>
#   strategy_fit_summary.csv   one row per model per participant: trials, LL, BIC, DIC, pD, WAIC,
#                              R-hat (parameters, products, deviance), smallest effective sample size, seconds
#   strategy_model_table.csv   one row per model per condition: summed DIC and WAIC, mean and SD of BIC,
#                              alternative DIC, convergence counts
#   <model>_param_ests.csv     posterior means (and <model>_param_sds.csv, <model>_rhat.csv), one row per participant
#   <model>_product_ests.csv   posterior means (and _product_sds.csv) of the identified products phi*p, phi*q, phi*r (models with phi)
#   strategy_fit_settings.txt  versions and settings

suppressPackageStartupMessages({library(rjags); library(parallel)})
kv <- commandArgs(trailingOnly = TRUE)
arg <- function(key, default = NULL) {
  hit <- kv[startsWith(kv, paste0(key, "="))]
  if (length(hit) == 0) { if (is.null(default)) stop("missing argument: ", key) else return(default) }
  sub(paste0("^", key, "="), "", hit[1])
}
raw_dir <- arg("raw"); model_dir <- arg("models"); cache_root <- arg("cache"); est_dir <- arg("estimates")
part_csv <- arg("participants", "none"); subjects <- arg("subjects", "all"); only_models <- arg("only_models", "all")
trial_table <- arg("trial_table", "none")
trials_mode <- arg("trials", if (trial_table != "none") "table" else "clean"); rt_min <- as.numeric(arg("rt_min", "0.5")); rt_max <- as.numeric(arg("rt_max", "15"))
inits_mode <- arg("inits", "dispersed")
chains <- as.integer(arg("chains", "3")); burnin <- as.integer(arg("burnin", "1000")); nsamp <- as.integer(arg("samples", "5000"))
thin <- as.integer(arg("thin", "1"))
seed <- as.integer(arg("seed", "20261011")); cores <- as.integer(arg("cores", "2")); run <- arg("run", "1") == "1"
# Stuck chains (see "Stuck chains and refits" in the Supplementary Methods and strategy/README.txt). drop_stuck=1: a chain whose mean deviance exceeds the best chain's by more than
# stuck_thresh is dropped before any summary is computed; fewer than min_keep kept chains makes the fit fail (it is not cached; rerun with another seed).
# task_list: csv with columns model, SubjectNumber; only those fits are run (and collected into estimates).
drop_stuck <- arg("drop_stuck", "0") == "1"; stuck_thresh <- as.numeric(arg("stuck_thresh", "50")); min_keep <- as.integer(arg("min_keep", "3"))
task_list <- arg("task_list", "none")
pilot_chains <- as.integer(arg("pilot_chains", "0")); pilot_samples <- as.integer(arg("pilot_samples", "500"))   # informed starts, see fit_task
# Recovery (2026-10-23; see strategy/recovery_summary.R and strategy/run_recovery_model_nophi.R): sim_gen = a generating model (for example NA2), sim_params = its posterior-mean table (<model>_param_ests.csv with a SubjectNumber column),
# sim_rep = dataset index. The participant's choices are then REPLACED by Bernoulli draws from the generating model at that participant's parameter values (design unchanged; the draw does not depend
# on the fitted model, so all rivals see the same datasets) and the models selected by only_models are fitted to them. Use a separate cache and estimates folder per (gen, rep).
sim_gen <- arg("sim_gen", "none"); sim_rep <- as.integer(arg("sim_rep", "1")); sim_params <- arg("sim_params", "none")
sim_seed <- as.integer(arg("sim_seed", "20261011"))   # seed of the simulated choices; independent of seed (the MCMC seed), so a refit with another seed sees the same dataset
here_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])))
sim_tab <- NULL; sim_model_file <- NULL; strategy_binval <- NULL; strategy_evaluator_text <- NULL   # defined (and exported to the workers) only when simulating
if (sim_gen != "none") { source(file.path(here_dir, "strategy_sim.R")); sim_tab <- read.csv(sim_params, check.names = FALSE); sim_model_file <- file.path(model_dir, paste0("kidney_decisions_IND_", sim_gen, ".txt")) }
stopifnot(trials_mode %in% c("table", "clean", "all"), trials_mode != "table" || trial_table != "none", inits_mode %in% c("dispersed", "script"), nsamp %% thin == 0)
setting <- sprintf("%s_%s_b%d_s%d_t%d", trials_mode, inits_mode, burnin, nsamp, thin)
cache_root <- file.path(cache_root, setting)
for (p in c(cache_root, est_dir)) dir.create(p, recursive = TRUE, showWarnings = FALSE)

# ---- Participants: raw files in directory order, blame first (the numbering used everywhere else)
fb <- sort(list.files(file.path(raw_dir, "Raw_Data_Blame"), pattern = "_WRKdata\\.csv$", full.names = TRUE))
fp <- sort(list.files(file.path(raw_dir, "Raw_Data_Praise"), pattern = "_WRKdata\\.csv$", full.names = TRUE))
P <- data.frame(SubjectNumber = seq_along(c(fb, fp)), file = c(fb, fp),
                Condition = c(rep("blame", length(fb)), rep("praise", length(fp))), stringsAsFactors = FALSE)
if (part_csv != "none") {
  inc <- read.csv(part_csv)
  P <- P[P$SubjectNumber %in% inc$SubjectNumber[as.logical(inc$included)], ]
}
# Trial set "table": exactly the trials of the DDM trial table (paper_cache/stage/data_LR.csv), so that every strategy and
# DDM fit uses the same trials of the same participants. Keys are (SubjectNumber, Block, Trial).
keytab <- if (trials_mode == "table") read.csv(trial_table)[, c("SubjectNumber", "Block", "Trial")] else NULL
if (!is.null(keytab)) P <- P[P$SubjectNumber %in% unique(keytab$SubjectNumber), ]
if (subjects != "all") P <- P[P$SubjectNumber %in% as.integer(strsplit(subjects, ",")[[1]]), ]

# ---- Models: k and starting values from model_settings.csv; parameters and prior ranges from the model files
settings <- read.csv(arg("settings", file.path(model_dir, "model_settings.csv")), stringsAsFactors = FALSE)
mfiles <- sort(list.files(model_dir, pattern = "^kidney_decisions_IND_[A-Z]{2}[0-9]\\.txt$", full.names = TRUE))
M <- lapply(mfiles, function(mf) {
  name <- sub("^kidney_decisions_IND_(.*)\\.txt$", "\\1", basename(mf))
  st <- settings[settings$model == name, ]
  ini <- if (nrow(st) == 1 && nzchar(st$start_values)) strsplit(strsplit(st$start_values, ";")[[1]], "=") else list()
  inits <- setNames(as.numeric(sapply(ini, `[`, 2)), sapply(ini, `[`, 1))
  k <- if (nrow(st) == 1) as.integer(st$k) else NA_integer_
  mfile <- file.path(model_dir, paste0("kidney_decisions_IND_", name, ".txt"))
  mtxt <- readLines(mfile, warn = FALSE)
  pr <- regmatches(mtxt, regexec("^\\s*([A-Za-z]+)\\[j\\]\\s*~\\s*dunif\\(\\s*([-0-9.]+)\\s*,\\s*([-0-9.]+)\\s*\\)", mtxt))
  pr <- pr[lengths(pr) == 4]
  pars <- sapply(pr, `[`, 2)
  lo <- setNames(as.numeric(sapply(pr, `[`, 3)), pars); hi <- setNames(as.numeric(sapply(pr, `[`, 4)), pars)
  nstoch <- length(grep("^\\s*[A-Za-z]+\\[j\\]\\s*~", mtxt))
  if (nstoch != length(pars)) stop("model ", name, ": a prior that is not dunif(a, b) was found; dispersed starts need the range")
  if (is.na(k)) k <- length(pars)          # no settings row (a variant model): count the parameters
  if (!("phi" %in% pars) && k == length(pars) + 1L) k <- length(pars)   # weighted model without phi (models_final): the listed k counts the removed phi
  list(name = name, file = mfile, inits = inits[names(inits) %in% pars], dropped = setdiff(names(inits), pars),
       pars = pars, lo = lo, hi = hi, k_script = k, k_model = length(pars))
})
names(M) <- sapply(M, `[[`, "name")
if (only_models != "all") M <- M[names(M) %in% strsplit(only_models, ",")[[1]]]
cat(sprintf("fit_strategy_models.R | rjags %s, JAGS %s | %d models | %d participants | setting %s, chains %d | seed %d | run %d | cores %d\n",
            packageVersion("rjags"), jags.version(), length(M), nrow(P), setting, chains, seed, run, cores))
for (m in M) {
  if (m$k_script != m$k_model) cat(sprintf("NOTE %s: the fit script uses k = %d for BIC; the model file has %d parameters (%s)\n", m$name, m$k_script, m$k_model, paste(m$pars, collapse = ", ")))
  if (inits_mode == "script" && length(m$dropped) > 0) cat(sprintf("NOTE %s: starting value(s) for %s dropped; the model has no such parameter\n", m$name, paste(m$dropped, collapse = ", ")))
}

cache_file <- function(model, s) file.path(cache_root, model, sprintf("%s_sub%03d.rds", model, s))
tasks <- list()
for (m in M) {
  dir.create(file.path(cache_root, m$name), recursive = TRUE, showWarnings = FALSE)
  for (i in seq_len(nrow(P))) if (!file.exists(cache_file(m$name, P$SubjectNumber[i])))
    tasks[[length(tasks) + 1]] <- list(m = m, s = P$SubjectNumber[i], file = P$file[i], cond = P$Condition[i])
}
if (task_list != "none") {
  TL <- read.csv(task_list); keyTL <- paste(TL$model, TL$SubjectNumber)
  tasks <- tasks[paste(sapply(tasks, function(t) t$m$name), sapply(tasks, `[[`, "s")) %in% keyTL]
  cat(sprintf("task_list %s: %d fits listed\n", task_list, nrow(TL)))
}
cat(sprintf("%d fits cached, %d missing\n", length(M) * nrow(P) - length(tasks), length(tasks)))

rhat <- function(x) {            # x: iterations x chains; Gelman-Rubin potential scale reduction
  n <- nrow(x); if (ncol(x) < 2) return(NA_real_)
  W <- mean(apply(x, 2, var)); B <- n * var(colMeans(x))
  if (W == 0) return(NA_real_)
  sqrt(((n - 1) / n * W + B / n) / W)
}

fit_task <- function(task) {
  t0 <- Sys.time(); m <- task$m
  T <- read.delim(task$file, strip.white = TRUE, check.names = FALSE)
  nm <- names(T); nm[duplicated(nm)] <- paste0(nm[duplicated(nm)], ".B"); names(T) <- nm
  n_all <- nrow(T)
  if (trials_mode == "clean") T <- T[T$isCatch == 0 & T$choiceRT >= rt_min & T$choiceRT <= rt_max, ]
  if (trials_mode == "table") {
    kk <- keytab[keytab$SubjectNumber == task$s, ]
    T <- T[paste(T$numBlock, T$numTrial) %in% paste(kk$Block, kk$Trial), ]
    if (nrow(T) != nrow(kk)) stop(sprintf("participant %d: %d trials matched the trial table, which has %d", task$s, nrow(T), nrow(kk)))
  }
  set.seed(seed + task$s)
  v2 <- function(x) {                       # second attribute coded as described above
    x <- if (task$cond == "blame") 1 - x else x
    x[x == 0] <- x[x == 0] + 0.01 * runif(1); x[x == 1] <- x[x == 1] - 0.01 * runif(1); x
  }
  n <- nrow(T); col <- function(x) matrix(as.numeric(x), n, 1)
  choice <- as.numeric(T$Who == T$PsnA_loct)
  dat <- list(choicedata = col(choice), choiceAva = col(T$PsnA_V1), choiceAvb = col(v2(T$PsnA_V2)),
              choiceBva = col(T$PsnB_V1), choiceBvb = col(v2(T$PsnB_V2)),
              pApreSlct = col(T$PsnA_preSelected), pBpreSlct = col(T$PsnB_preSelected), numSubject = 1, numTrials = n)
  pv <- NULL
  if (sim_gen != "none") {                                  # recovery: replace the participant's choices by draws from the generating model
    prm <- sim_tab[sim_tab$SubjectNumber == task$s, , drop = FALSE]
    if (nrow(prm) != 1) stop("no parameters for participant ", task$s, " in ", sim_params)
    pv <- as.list(unlist(prm[, setdiff(names(prm), "SubjectNumber"), drop = FALSE]))
    pb <- strategy_binval(sim_model_file, dat, pv)
    set.seed(sim_seed + 7919 * sim_rep + task$s)
    choice <- rbinom(n, 1, pb); dat$choicedata <- col(choice)
    set.seed(seed + task$s)
  }
  # Starting values. "script": the listed values, the same for every chain. "dispersed": each
  # chain starts from the listed value times a random factor (0.5 to 2, then 0.8 to 1.25 if JAGS
  # rejects the start), kept inside the prior range. Starts drawn from the whole prior range do not
  # work: the priors are so wide that most of them give choice probabilities of exactly 0 or 1.
  base <- sapply(m$pars, function(p) if (p %in% names(m$inits)) m$inits[[p]] else (m$lo[[p]] + m$hi[[p]]) / 2)
  make_inits <- function(spread, nch = chains) lapply(seq_len(nch), function(ch) {
    v <- base
    if (spread > 1) {
      eps <- 1e-3 * (m$hi - m$lo)
      v <- pmin(pmax(base * exp(runif(length(base), -log(spread), log(spread))), m$lo + eps), m$hi - eps)
    }
    start <- as.list(setNames(v, m$pars))
    if (inits_mode == "script") start <- start[names(m$inits)]
    c(start, list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = seed + 100 * task$s + ch))
  })
  rjags::load.module("dic", quiet = TRUE)
  # Informed starts (pilot_chains > 0): a pilot of pilot_chains chains with dispersed starts (burn-in = burnin, pilot_samples draws) finds the better mode;
  # the final chains then start at random draws of the pilot chains whose mean deviance is within stuck_thresh of the best pilot chain.
  # Used for fits where most dispersed-start chains sit in a worse mode ("Stuck chains and refits", Supplementary Methods; strategy/README.txt). pilot_dev_means is stored in the result.
  pilot_dev_means <- NULL; pilot_start <- NULL
  if (pilot_chains > 0) {
    jp <- NULL
    for (spread in c(2, 1.25, 1)) {
      jp <- tryCatch(rjags::jags.model(m$file, data = dat, inits = make_inits(spread, pilot_chains), n.chains = pilot_chains, n.adapt = burnin, quiet = TRUE), error = function(e) NULL)
      if (!is.null(jp)) break
    }
    if (is.null(jp)) stop("JAGS rejected every set of starting values (pilot)")
    jps <- rjags::jags.samples(jp, c(m$pars, "deviance"), n.iter = pilot_samples, progress.bar = "none")
    pilot_dev_means <- colMeans(matrix(jps$deviance[1, , ], pilot_samples, pilot_chains))
    good <- which(pilot_dev_means <= min(pilot_dev_means) + stuck_thresh)
    pool <- expand.grid(it = seq_len(pilot_samples), ch = good)
    pick <- pool[sample(nrow(pool), chains), , drop = FALSE]
    pilot_start <- lapply(seq_len(chains), function(k) {
      st <- as.list(setNames(sapply(m$pars, function(p) jps[[p]][1, pick$it[k], pick$ch[k]]), m$pars))
      c(st, list(.RNG.name = "base::Mersenne-Twister", .RNG.seed = seed + 100 * task$s + 50 + k))
    })
  }
  jm <- NULL; start_spread <- NA
  if (!is.null(pilot_start)) {
    jm <- rjags::jags.model(m$file, data = dat, inits = pilot_start, n.chains = chains, n.adapt = burnin, quiet = TRUE)
  } else for (spread in if (inits_mode == "script") 1 else c(2, 1.25, 1)) {
    jm <- tryCatch(rjags::jags.model(m$file, data = dat, inits = make_inits(spread), n.chains = chains, n.adapt = burnin, quiet = TRUE),
                   error = function(e) NULL)
    if (!is.null(jm)) { start_spread <- spread; break }
  }
  if (is.null(jm)) stop("JAGS rejected every set of starting values")
  js <- rjags::jags.samples(jm, c(m$pars, "deviance", "binval"), n.iter = nsamp, thin = thin, progress.bar = "none")
  nk <- nsamp / thin
  raw_arr <- function(p) matrix(js[[p]][1, , ], nk, chains)                # iterations x chains, all chains
  dev_means <- colMeans(raw_arr("deviance"))
  keep <- if (drop_stuck) which(dev_means <= min(dev_means) + stuck_thresh) else seq_len(chains)
  if (drop_stuck && length(keep) < min_keep) stop(sprintf("only %d of %d chains within %g deviance units of the best (chain means %s)", length(keep), chains, stuck_thresh, paste(round(dev_means, 1), collapse = " ")))
  nch <- length(keep)
  arr <- function(p) raw_arr(p)[, keep, drop = FALSE]                      # iterations x kept chains
  draws <- sapply(m$pars, function(p) as.vector(arr(p)))
  rh <- sapply(m$pars, function(p) rhat(arr(p)))
  ess <- sapply(m$pars, function(p) sum(coda::effectiveSize(coda::as.mcmc.list(lapply(seq_len(nch), function(ch) coda::mcmc(arr(p)[, ch]))))))
  prod_names <- intersect(c("p", "q", "r"), m$pars)                         # identified combinations
  rh_prod <- if ("phi" %in% m$pars) sapply(prod_names, function(p) rhat(arr("phi") * arr(p))) else numeric(0)
  if (length(rh_prod) > 0) names(rh_prod) <- paste0("phi_x_", prod_names)
  # posterior mean and sd of the identified products phi*p, phi*q, phi*r (the mean of a product is not the product of the means)
  prod_mean <- if ("phi" %in% m$pars) sapply(prod_names, function(p) mean(draws[, "phi"] * draws[, p])) else numeric(0)
  prod_sd <- if ("phi" %in% m$pars) sapply(prod_names, function(p) sd(draws[, "phi"] * draws[, p])) else numeric(0)
  if (length(prod_mean) > 0) { names(prod_mean) <- names(prod_sd) <- paste0("phi_x_", prod_names) }
  dev <- arr("deviance")
  # pointwise quantities from the choice probability of each trial in each draw
  B <- matrix(js$binval, n, nk * chains)                                    # trials x draws (chain after chain)
  B <- B[, unlist(lapply(keep, function(ch) (ch - 1) * nk + seq_len(nk))), drop = FALSE]   # kept chains only
  B <- pmin(pmax(B, 1e-12), 1 - 1e-12)
  ll <- choice * log(B) + (1 - choice) * log(1 - B)
  pm <- rowMeans(B)
  LL <- sum(choice * log(pm) + (1 - choice) * log(1 - pm))                  # at the posterior mean choice probabilities
  dbar <- mean(-2 * colSums(ll)); pd <- dbar - (-2 * LL)
  mx <- apply(ll, 1, max)
  lppd <- sum(mx + log(rowMeans(exp(ll - mx)))); p_waic <- sum(apply(ll, 1, var))
  res <- list(sim_gen = sim_gen, sim_rep = sim_rep, sim_seed = sim_seed, source = if (is.null(pv)) NULL else unlist(pv), model = m$name, SubjectNumber = task$s, Condition = task$cond, n_trials = n, n_recorded = n_all,
              mean = colMeans(draws), sd = apply(draws, 2, sd), rhat = rh, ess = ess, rhat_products = rh_prod, prod_mean = prod_mean, prod_sd = prod_sd,
              rhat_deviance = rhat(dev),
              LL = LL, k_script = m$k_script, k_model = m$k_model,
              BIC = -2 * LL + log(n) * m$k_script,
              Dbar = dbar, pD = pd, DIC = dbar + pd, WAIC = -2 * (lppd - p_waic), p_waic = p_waic,
              deviance = as.vector(dev),
              setting = setting, start_spread = start_spread, chains = chains, chains_kept = nch, chain_dev_means = dev_means, pilot_chains = pilot_chains, pilot_dev_means = pilot_dev_means, burnin = burnin, samples = nsamp, thin = thin, seed = seed,
              seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  saveRDS(res, cache_file(m$name, task$s))
  msg <- sprintf("%s  %s sub %03d  %.0f s  BIC %.1f  max Rhat %.3f (products %.3f, deviance %.3f)", format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
                 m$name, task$s, res$seconds, res$BIC, max(rh, na.rm = TRUE),
                 if (length(rh_prod) > 0) max(rh_prod, na.rm = TRUE) else NA, res$rhat_deviance)
  cat(msg, "\n", file = file.path(cache_root, "progress.log"), append = TRUE)
  msg
}

if (run && length(tasks) > 0) {
  t0 <- Sys.time()
  safe <- function(task) tryCatch(fit_task(task), error = function(e) sprintf("FIT FAILED: %s sub %d: %s", task$m$name, task$s, conditionMessage(e)))
  nw <- max(1, min(cores, length(tasks)))
  cat(sprintf("%d fits to run on %d workers; progress is in %s\n", length(tasks), nw, file.path(cache_root, "progress.log")))
  if (nw == 1) msgs <- lapply(tasks, safe) else {
    cl <- makeCluster(nw)
    clusterExport(cl, c("fit_task", "cache_file", "cache_root", "rhat", "chains", "burnin", "nsamp", "thin", "seed", "setting",
                        "trials_mode", "inits_mode", "rt_min", "rt_max", "keytab", "drop_stuck", "stuck_thresh", "min_keep", "pilot_chains", "pilot_samples", "sim_gen", "sim_rep", "sim_seed", "sim_params", "sim_tab", "sim_model_file", "strategy_binval", "strategy_evaluator_text"), envir = environment())
    msgs <- parLapplyLB(cl, tasks, safe, chunk.size = 1)
    stopCluster(cl)
  }
  bad <- grep("^FIT FAILED", unlist(msgs), value = TRUE)
  for (b in bad) cat(b, "\n")
  cat(sprintf("%d fits (%d failed) in %.1f minutes on %d workers\n", length(tasks), length(bad), as.numeric(difftime(Sys.time(), t0, units = "mins")), nw))
}

# ---- Collect
summ <- NULL; tab <- NULL
g <- function(R, f) sapply(R, `[[`, f)
for (m in M) {
  files <- list.files(file.path(cache_root, m$name), pattern = "_sub\\d+\\.rds$", full.names = TRUE)
  if (length(files) == 0) next
  R <- lapply(files, readRDS); R <- R[vapply(R, function(r) r$SubjectNumber %in% P$SubjectNumber, logical(1))]
  if (length(R) == 0) next
  R <- R[order(g(R, "SubjectNumber"))]
  wide <- function(field) { x <- as.data.frame(do.call(rbind, lapply(R, `[[`, field))); x$SubjectNumber <- g(R, "SubjectNumber"); x }
  write.csv(wide("mean"), file.path(est_dir, paste0(m$name, "_param_ests.csv")), row.names = FALSE)
  write.csv(wide("sd"), file.path(est_dir, paste0(m$name, "_param_sds.csv")), row.names = FALSE)
  write.csv(wide("rhat"), file.path(est_dir, paste0(m$name, "_rhat.csv")), row.names = FALSE)
  if (all(vapply(R, function(r) length(r$prod_mean) > 0, TRUE))) {
    write.csv(wide("prod_mean"), file.path(est_dir, paste0(m$name, "_product_ests.csv")), row.names = FALSE)
    write.csv(wide("prod_sd"), file.path(est_dir, paste0(m$name, "_product_sds.csv")), row.names = FALSE)
  }
  mxp <- function(r) if (length(r$rhat_products) > 0) max(r$rhat_products, na.rm = TRUE) else NA_real_
  s <- data.frame(model = m$name, SubjectNumber = g(R, "SubjectNumber"), Condition = g(R, "Condition"),
                  n_trials = g(R, "n_trials"), n_recorded = g(R, "n_recorded"), LL = g(R, "LL"), BIC = g(R, "BIC"),
                  k_script = m$k_script, k_model = m$k_model,
                  DIC = g(R, "DIC"), Dbar = g(R, "Dbar"), pD = g(R, "pD"), WAIC = g(R, "WAIC"), p_waic = g(R, "p_waic"),
                  max_rhat = sapply(R, function(r) max(r$rhat, na.rm = TRUE)), max_rhat_products = sapply(R, mxp),
                  rhat_deviance = g(R, "rhat_deviance"), min_ess = sapply(R, function(r) min(r$ess)),
                  setting = g(R, "setting"), chains = g(R, "chains"),
                  chains_kept = sapply(R, function(r) if (is.null(r$chains_kept)) r$chains else r$chains_kept), seconds = round(g(R, "seconds")))
  summ <- rbind(summ, s)
  for (cond in c("blame", "praise")) {
    k <- which(s$Condition == cond); if (length(k) == 0) next
    D <- Reduce(`+`, lapply(R[k], `[[`, "deviance"))       # total deviance of the condition, draw by draw
    tab <- rbind(tab, data.frame(model = m$name, Condition = cond, n_participants = length(k),
                                 n_expected = sum(P$Condition == cond),
                                 DIC = sum(s$DIC[k]), Dbar = sum(s$Dbar[k]), pD = sum(s$pD[k]), WAIC = sum(s$WAIC[k]),
                                 mean_BIC = mean(s$BIC[k]), sd_BIC = sd(s$BIC[k]),
                                 DIC_alt = mean(D) + (mean(D) - min(D)),
                                 max_rhat = max(s$max_rhat[k]), n_rhat_below_1.01 = sum(s$max_rhat[k] < 1.01),
                                 n_rhat_products_below_1.01 = sum(s$max_rhat_products[k] < 1.01, na.rm = TRUE),
                                 n_rhat_deviance_below_1.01 = sum(s$rhat_deviance[k] < 1.01)))
  }
}
if (!is.null(summ)) {
  write.csv(summ, file.path(est_dir, "strategy_fit_summary.csv"), row.names = FALSE)
  write.csv(tab, file.path(est_dir, "strategy_model_table.csv"), row.names = FALSE)
  writeLines(c(sprintf("Collected %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
               sprintf("R %s, rjags %s, JAGS %s", getRversion(), packageVersion("rjags"), jags.version()),
               sprintf("Raw data: %s. Model files: %s.", raw_dir, model_dir),
               sprintf("Setting: %s (trials, starting values, burn-in, samples, thinning), %d chains.", setting, chains),
               if (trials_mode == "table") sprintf("Trials: exactly those of the DDM trial table %s (catch trials, response times outside 0.5 to 15 s and trials with dwell below 25%% of the response time excluded).", trial_table) else if (trials_mode == "clean") sprintf("Trials: catch trials and response times outside %g to %g s excluded.", rt_min, rt_max) else "Trials: all recorded trials.",
               sprintf("Fits collected: %d (%d models x up to %d participants).", nrow(summ), length(unique(summ$model)), nrow(P)),
               sprintf("R-hat below 1.01: all parameters in %d fits; phi-weighted products in %d; deviance in %d.",
                       sum(summ$max_rhat < 1.01), sum(summ$max_rhat_products < 1.01, na.rm = TRUE), sum(summ$rhat_deviance < 1.01))),
             file.path(est_dir, "strategy_fit_settings.txt"))
  cat(sprintf("wrote strategy_fit_summary.csv (%d fits) and strategy_model_table.csv in %s\n", nrow(summ), est_dir))
}
cat("fit_strategy_models.R done\n")
