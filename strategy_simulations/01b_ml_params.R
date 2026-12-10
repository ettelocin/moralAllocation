# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# 01b_ml_params.R: per-participant maximum-likelihood parameters for all 36 models (see ml_lib.R for why). Resumable: one rds per model in tables/ml/.
# Usage: Rscript 01b_ml_params.R [workers=6]. Light job (6 R workers, a few MB each).
source("strategy_simulations/sim_lib.R")
source(file.path(SIM_DIR, "ml_lib.R"))
args <- commandArgs(TRUE); workers <- if (length(args)) as.integer(sub("workers=", "", args[1])) else 6
dir.create(file.path(SIM_DIR, "tables/ml"), showWarnings = FALSE)
allp <- readRDS(file.path(SIM_DIR, "tables/params_by_model.rds"))
tr <- load_trials(); subs <- sort(unique(tr$SubjectNumber))
cl <- parallel::makeCluster(workers)
parallel::clusterExport(cl, c("allp", "tr", "MODELS", "MODEL_DIR", "read_model", "model_p", "neg_ll", "ml_fit", "pow", "step"))
for (m in MODELS) {
  f <- file.path(SIM_DIR, "tables/ml", paste0(m, ".rds")); if (file.exists(f)) next
  t0 <- Sys.time()
  res <- parallel::parLapplyLB(cl, subs, function(sn, m) {
    set.seed(20261029 + sn)
    mod <- read_model(m); e <- allp[[m]]; e <- e[e$SubjectNumber == sn, ]
    k <- tr$SubjectNumber == sn; s <- as.list(tr[k, c("Ava", "Avb", "Bva", "Bvb", "pre_A", "pre_B")]); y <- tr$choseA[k]
    fit <- ml_fit(mod, s, y, start = unlist(e[mod$pars]))
    c(SubjectNumber = sn, fit$par, ll = fit$ll, ll_marginal_means = -neg_ll(mod, unlist(e[mod$pars]), s, y))
  }, m = m)
  out <- as.data.frame(do.call(rbind, res)); out$Condition <- tr$Condition[match(out$SubjectNumber, tr$SubjectNumber)]; out$model <- m
  saveRDS(out, f)
  cat(m, "done in", round(as.numeric(Sys.time() - t0, units = "mins"), 1), "min; mean ll", round(mean(out$ll), 2), "(marginal means:", round(mean(out$ll_marginal_means), 2), ")\n")
}
parallel::stopCluster(cl)
allml <- lapply(MODELS, function(m) readRDS(file.path(SIM_DIR, "tables/ml", paste0(m, ".rds")))); names(allml) <- MODELS
saveRDS(allml, file.path(SIM_DIR, "tables/params_ml_by_model.rds"))
cat("wrote tables/params_ml_by_model.rds\n")
