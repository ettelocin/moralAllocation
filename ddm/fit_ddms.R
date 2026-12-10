# DDM estimation code: first author N. Desai; edited by N. Sullivan. Questions: n.sullivan@lse.ac.uk
# fit_ddms.R
# Fits the drift-diffusion models of the paper to each participant separately
# with RStan, caches one .rds per model per participant, and writes the
# estimates and fit statistics as plain CSV files.
#
# Models (ddm/models/*.stan), all with the priors of
# ddm/models/addm_2theta_att_full_stan.stan:
#   static_DDM_null_stan        preselection affects neither drift nor starting point
#   static_DDM_vonly_stan       preselection affects the drift rate
#   static_DDM_zonly_stan       preselection affects the starting point
#   static_DDM_full_stan        both (this is also tDDM 1)
#   addm_2theta_att_full_stan   attentional DDM, one discount per attribute
#   addm_1theta_stan_full       attentional DDM, one discount
#   tddm_life_later_stan        tDDM 2, life expectancy enters at time s
#   tddm_prob_later_stan        tDDM 3, responsibility enters at time s
# Trial subsets:
#   all        all retained trials
#   odd        odd-numbered retained trials in presentation order (cross-validation)
#   recovery   simulate from a table of estimates and refit (parameter recovery)
#
# A fit whose cache file exists is skipped, so an interrupted run resumes where
# it stopped. Run it as often as needed; with run=0 it only collects what is cached.
#
# Usage
#   Rscript fit_ddms.R trials=<csv> cache=<dir> estimates=<dir> [key=value ...]
# Keys (defaults in brackets)
#   trials      trial table in the layout of pv1_build_trials.m (required)
#   cache       folder for the per-fit .rds files (required)
#   estimates   folder for the CSV files described below (required)
#   models      [ddm/models next to this script] folder with the Stan files
#   compiled    [<cache>/../stan_compiled] folder for compiled models
#   manifest    [none] CSV with columns model, subset, param_csv; default is the paper's set
#   tables      [none] extra folder that receives <model>[_subset]_refit.csv (used by paper)
#   subjects    [all] or a comma list of participant numbers
#   chains [4]  iter [4000]  warmup [2000]  seed [20261011]
#   cores       [2] participants fitted in parallel; the chains of one fit run in sequence
#   keep_draws  [300] posterior draws kept per fit for posterior predictive checks
#   rec_subjects [all]  rec_datasets [25]   parameter recovery
#   run         [1] 1 = fit what is missing, 0 = only collect
#   only_models, only_subsets  [all] comma lists that restrict the model list
#
# Output in <estimates>
#   <model>_param_ests.csv          posterior means, one row per participant, same
#                                   layout: parameters, SubjectNumber
#   <model>_odd_param_ests.csv      the same for fits to odd trials
#   <model>_recovery.csv            recovered and source values, one row per simulated dataset
#   ddm_fit_summary.csv             one row per fit: WAIC, LOO, R-hat, effective sample
#                                   size, divergences, settings, seconds
#   ddm_waic_wide.csv               WAIC by participant (rows) and model (columns), subset "all"
#   ddm_fit_settings.txt            software versions and settings of the fits collected

suppressPackageStartupMessages({library(rstan); library(loo); library(parallel)})
raw <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", raw[grep("^--file=", raw)][1])))
kv <- commandArgs(trailingOnly = TRUE)
arg <- function(key, default = NULL) {
  hit <- kv[startsWith(kv, paste0(key, "="))]
  if (length(hit) == 0) { if (is.null(default)) stop("missing argument: ", key) else return(default) }
  sub(paste0("^", key, "="), "", hit[1])
}
trials_csv <- arg("trials"); cache_root <- arg("cache"); est_dir <- arg("estimates")
model_dir <- arg("models", file.path(here, "models"))
compiled_dir <- arg("compiled", file.path(dirname(cache_root), "stan_compiled"))
manifest_csv <- arg("manifest", "none"); tables_dir <- arg("tables", "none")
subjects <- arg("subjects", "all")
chains <- as.integer(arg("chains", "4")); iter <- as.integer(arg("iter", "4000")); warmup <- as.integer(arg("warmup", "2000"))
seed <- as.integer(arg("seed", "20261011")); cores <- as.integer(arg("cores", "2"))
ndraws <- as.integer(arg("keep_draws", "300")); run <- arg("run", "1") == "1"
rec_subjects <- arg("rec_subjects", "all"); rec_n <- as.integer(arg("rec_datasets", "25"))
rec_dt <- as.numeric(arg("rec_dt", "0.002"))   # Euler step of the recovery simulator; 0.0005 halves the boundary-overshoot bias twice (ddm/recovery_simulator_check.R)
source(file.path(here, "ddm_common.R"))

for (p in c(cache_root, est_dir, compiled_dir)) dir.create(p, recursive = TRUE, showWarnings = FALSE)
rstan_options(auto_write = TRUE)
set.seed(seed)

if (manifest_csv == "none") {
  a2 <- "addm_2theta_att_full_stan"
  manifest <- data.frame(
    model = c("static_DDM_null_stan", "static_DDM_vonly_stan", "static_DDM_zonly_stan", "static_DDM_full_stan",
              a2, "addm_1theta_stan_full", "tddm_life_later_stan", "tddm_prob_later_stan",
              "static_DDM_full_stan", a2, a2),
    subset = c(rep("all", 8), "odd", "odd", "recovery"),
    param_csv = c(rep("none", 10), file.path(est_dir, paste0(a2, "_param_ests.csv"))),
    stringsAsFactors = FALSE)
} else {
  manifest <- read.csv(manifest_csv, stringsAsFactors = FALSE)
}

# optional filters on the model list
sel_models <- arg("only_models", "all"); sel_subsets <- arg("only_subsets", "all")
if (sel_models != "all") manifest <- manifest[manifest$model %in% strsplit(sel_models, ",")[[1]], ]
if (sel_subsets != "all") manifest <- manifest[manifest$subset %in% strsplit(sel_subsets, ",")[[1]], ]

d <- read.csv(trials_csv)
all_subs <- sort(unique(d$SubjectNumber))
pick <- function(s) if (s == "all") all_subs else intersect(as.integer(strsplit(s, ",")[[1]]), all_subs)
subs <- pick(subjects)
cat(sprintf("fit_ddms.R | rstan %s | %d model rows | %d participants | chains %d iter %d warmup %d | seed %d | run %d | cores %d\n",
            as.character(packageVersion("rstan")), nrow(manifest), length(subs), chains, iter, warmup, seed, run, cores))
cat("trial table:", trials_csv, "md5", unname(tools::md5sum(trials_csv)), "\n")

# Recovery subsets (2026-10-23): "recovery" (all trials, source = the model's own estimates), "recovery_odd" (odd trials only, source = the odd-trial estimates),
# "modelrec" (model recovery: data simulated from gen_model's estimates, fitted by the model in column model; the seed does not depend on the fitted model, so every rival sees the same datasets).
# Optional manifest columns: subjects (participants separated by ";") and datasets (per row, overriding rec_subjects and rec_datasets), gen_model (modelrec only).
is_rec <- function(s) s %in% c("recovery", "recovery_odd", "modelrec")
row_subjects <- function(m) if ("subjects" %in% names(m) && !is.na(m$subjects) && nzchar(m$subjects)) gsub(";", ",", m$subjects) else rec_subjects
row_datasets <- function(m) if ("datasets" %in% names(m) && !is.na(m$datasets)) as.integer(m$datasets) else rec_n
tag_of <- function(m) if (m$subset == "all") m$model else if (m$subset == "modelrec") paste0(m$model, "_modelrec_", m$gen_model) else paste0(m$model, "_", m$subset)
cache_file <- function(m, s, rep = NA) {
  dir <- file.path(cache_root, tag_of(m))
  if (is.na(rep)) file.path(dir, sprintf("%s_sub%03d.rds", m$model, s))
  else file.path(dir, sprintf("%s_sub%03d_rep%02d.rds", m$model, s, rep))
}

# ---- One pass: fit what is missing, then collect everything cached and write the CSV files.
# Returns TRUE when a recovery row had to wait for its source estimates.
one_pass <- function() {
waiting <- FALSE
# Fits that are missing. Recovery datasets are simulated inside the worker.
tasks <- list(); models <- list()
for (i in seq_len(nrow(manifest))) {
  m <- manifest[i, ]
  dir.create(file.path(cache_root, tag_of(m)), recursive = TRUE, showWarnings = FALSE)
  need <- list()
  if (is_rec(m$subset)) {
    gen <- if (m$subset == "modelrec") m$gen_model else m$model
    if (!file.exists(m$param_csv)) { cat(sprintf("%s: source estimates not found yet (%s), skipped\n", tag_of(m), m$param_csv)); waiting <- TRUE; next }
    P <- read.csv(m$param_csv, check.names = FALSE)
    for (s in intersect(pick(row_subjects(m)), P$SubjectNumber)) {
      p <- unlist(P[P$SubjectNumber == s, names(P) != "SubjectNumber"])
      for (r in seq_len(row_datasets(m))) {
        f <- cache_file(m, s, r)
        if (!file.exists(f))
          need[[length(need) + 1]] <- list(file = f, subset = m$subset, gen_model = gen, source = p, s = s, seed = seed + 1000 * s + r,
                                           id = list(SubjectNumber = s, model = m$model, gen_model = gen, subset = m$subset, rep = r, source = p))
      }
    }
  } else {
    for (s in subs) {
      f <- cache_file(m, s)
      if (!file.exists(f))
        need[[length(need) + 1]] <- list(file = f, subset = m$subset, s = s, seed = seed + s,
                                         id = list(SubjectNumber = s, model = m$model, subset = m$subset))
    }
  }
  cat(sprintf("%s: %d fits missing\n", tag_of(m), length(need)))
  if (run && length(need) > 0) {
    if (is.null(models[[m$model]])) {
      src <- file.path(model_dir, paste0(m$model, ".stan")); dst <- file.path(compiled_dir, basename(src))
      if (!file.exists(dst) || tools::md5sum(dst) != tools::md5sum(src)) file.copy(src, dst, overwrite = TRUE)
      models[[m$model]] <- dst
    }
    for (k in seq_along(need)) need[[k]]$model <- m$model
    tasks <- c(tasks, need)
  }
}

# ---- Compile (one model at a time: compiling several at once needs several GB), then fit.
if (length(tasks) > 0) {
  t0 <- Sys.time()
  models <- lapply(models, stan_model)
  cat(sprintf("%d models ready after %.1f minutes\n", length(models), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  worker <- function(task) {
    x <- d[d$SubjectNumber == task$s, ]
    if (is_rec(task$subset)) {
      # one dataset simulated from the source estimates with the participant's own design and gaze
      x <- if (task$subset == "recovery_odd") subset_trials(x, "odd") else order_trials(x); set.seed(task$seed)
      tp <- ddm_trial_pars(task$gen_model, task$source, x)
      sim <- sim_ddm(tp$v1, tp$v2, tp$ts, tp$z, tp$a, tp$t, dt = rec_dt)
      ok <- !is.na(sim$rt); x <- x[ok, ]; x$RT <- sim$rt[ok]; x$choseL <- sim$resp[ok]
    } else {
      x <- subset_trials(x, task$subset)
    }
    task$data <- make_data(x)
    fit_one(task, models[[task$model]], chains, iter, warmup, ndraws)
  }
  safe <- function(task) tryCatch(worker(task), error = function(e) paste("FIT FAILED:", task$file, conditionMessage(e)))
  nw <- max(1, min(cores, length(tasks)))
  cat(sprintf("%d fits to run on %d workers; progress is in %s\n", length(tasks), nw, file.path(cache_root, "progress.log")))
  if (nw == 1) {
    msgs <- lapply(tasks, safe)
  } else {
    cl <- makeCluster(nw)
    clusterEvalQ(cl, suppressPackageStartupMessages({library(rstan); library(loo)}))
    clusterExport(cl, c("models", "chains", "iter", "warmup", "ndraws", "d", "worker", "cache_root",
                        "fit_one", "ddm_inits", "make_data", "subset_trials", "order_trials", "ddm_trial_pars", "sim_ddm", "rec_dt", "is_rec"),
                  envir = environment())
    msgs <- parLapplyLB(cl, tasks, safe, chunk.size = 1)
    stopCluster(cl)
  }
  bad <- grep("^FIT FAILED", unlist(msgs), value = TRUE)
  for (b in bad) cat(b, "\n")
  cat(sprintf("%d fits (%d failed) in %.1f minutes on %d workers\n", length(tasks), length(bad),
              as.numeric(difftime(Sys.time(), t0, units = "mins")), nw))
}

# ---- Collect whatever is cached and write the CSV files
num <- function(x) if (is.null(x)) NA_real_ else as.numeric(x)
summ <- NULL; done <- character(0)
for (i in seq_len(nrow(manifest))) {
  m <- manifest[i, ]; tag <- tag_of(m)
  if (m$subset == "modelrec") next                     # model-recovery fits are read from the cache by ddm/model_recovery_summary.R
  if (tag %in% done) next
  done <- c(done, tag)
  files <- list.files(file.path(cache_root, tag), pattern = "_sub\\d+(_rep\\d+)?\\.rds$", full.names = TRUE)
  est <- NULL
  for (f in files) {
    r <- readRDS(f)
    if (is_rec(m$subset)) { if (!(r$SubjectNumber %in% pick(row_subjects(m)))) next }
    else if (!(r$SubjectNumber %in% subs)) next
    row <- as.data.frame(t(r$summary[, "mean"]), check.names = FALSE)
    row$SubjectNumber <- r$SubjectNumber
    if (is_rec(m$subset)) {
      row$rep <- r$rep
      src <- as.data.frame(t(r$source), check.names = FALSE); names(src) <- paste0("source_", names(src))
      row <- cbind(row, src)
    }
    est <- rbind(est, row)
    summ <- rbind(summ, data.frame(model = m$model, subset = m$subset, SubjectNumber = r$SubjectNumber,
      rep = if (is_rec(m$subset)) r$rep else NA, n_trials = r$n_trials,
      waic = r$waic, p_waic = num(r$p_waic), elpd_loo = num(r$elpd_loo), looic = num(r$looic), n_pareto_k_above_0.7 = num(r$n_bad_k),
      max_rhat = r$max_rhat, min_ess_bulk = num(r$min_ess), n_divergent = num(r$n_divergent),
      chains = r$chains, iter = r$iter, warmup = r$warmup, seed = r$seed, seconds = round(r$seconds)))
  }
  out <- file.path(est_dir, if (is_rec(m$subset)) paste0(tag, ".csv") else paste0(tag, "_param_ests.csv"))
  tab <- if (tables_dir == "none") NA else file.path(tables_dir, paste0(tag, "_refit.csv"))
  # No cached fits: keep the estimate file (a result of earlier fits, so that deleting model_cache does not delete the estimates); only the cache-side table is removed.
  if (is.null(est)) { if (!is.na(tab) && file.exists(tab)) file.remove(tab); if (file.exists(out)) cat("  no cached fits; existing estimate file kept:", out, "
"); next }
  est <- est[order(est$SubjectNumber), ]
  write.csv(est, out, row.names = FALSE)
  if (!is.na(tab)) {
    k <- summ$model == m$model & summ$subset == m$subset
    key <- function(x) paste(x$SubjectNumber, if (is_rec(m$subset)) x$rep else 0)
    j <- match(key(est), key(summ[k, ]))
    e2 <- cbind(est, summ[k, c("waic", "max_rhat", "chains", "iter", "n_trials")][j, ])
    names(e2) <- gsub("\\[(\\d)\\]", "_\\1", names(e2))
    write.csv(e2, tab, row.names = FALSE)
  }
  cat(sprintf("wrote %s: %d fits\n", basename(out), nrow(est)))
}
if (!is.null(summ)) {
  summ <- summ[order(summ$model, summ$subset, summ$SubjectNumber, summ$rep), ]
  write.csv(summ, file.path(est_dir, "ddm_fit_summary.csv"), row.names = FALSE)
  a <- summ[summ$subset == "all", ]
  w <- reshape(a[, c("SubjectNumber", "model", "waic")], idvar = "SubjectNumber", timevar = "model", direction = "wide")
  names(w) <- sub("^waic\\.", "", names(w))
  write.csv(w[order(w$SubjectNumber), ], file.path(est_dir, "ddm_waic_wide.csv"), row.names = FALSE)
  set <- unique(summ[, c("subset", "chains", "iter", "warmup")])
  writeLines(c(sprintf("Collected %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
               sprintf("R %s, rstan %s, StanHeaders %s, loo %s", getRversion(), packageVersion("rstan"), packageVersion("StanHeaders"), packageVersion("loo")),
               sprintf("Trial table: %s (md5 %s)", trials_csv, unname(tools::md5sum(trials_csv))),
               sprintf("Fits collected: %d. Largest R-hat: %.3f. Fits with R-hat >= 1.01: %d. Fits with divergent transitions: %d.",
                       nrow(summ), max(summ$max_rhat), sum(summ$max_rhat >= 1.01), sum(summ$n_divergent > 0, na.rm = TRUE)),
               "Settings found among the collected fits (subset, chains, iter, warmup):",
               apply(set, 1, paste, collapse = ", ")),
             file.path(est_dir, "ddm_fit_settings.txt"))
  cat(sprintf("wrote ddm_fit_summary.csv (%d fits), ddm_waic_wide.csv, ddm_fit_settings.txt in %s\n", nrow(summ), est_dir))
}
waiting
}

if (one_pass() && run) {
  cat("second pass: the source estimates for the recovery fits may exist now\n")
  invisible(one_pass())
}
cat("fit_ddms.R done\n")
