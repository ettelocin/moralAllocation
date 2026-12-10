# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# 01_build_params.R: one table of fitted parameters for all 36 models and all participants, and the per-condition medians used by the simulations.
# All 36 models: the fits used in the paper (strategy/estimates_final; the additive models without phi, the product models with phi).
# These are the starting values for 01b_ml_params.R and the source of the medians in tables/parameter_medians.csv.
source("strategy_simulations/sim_lib.R")

FINAL_DIR <- file.path(AN_DIR, "strategy/estimates_final")

P <- read.csv(file.path(AN_DIR, "paper_cache/participants.csv"))
P <- P[P$included == 1, c("SubjectNumber", "Condition")]

get_params <- function(m) {
  e <- read.csv(file.path(FINAL_DIR, paste0(m, "_param_ests.csv")))
  e <- e[e$SubjectNumber %in% P$SubjectNumber, ]
  e <- e[order(e$SubjectNumber), ]
  e$model <- m; e$Condition <- P$Condition[match(e$SubjectNumber, P$SubjectNumber)]
  e
}
allp <- lapply(MODELS, get_params); names(allp) <- MODELS
saveRDS(allp, file.path(SIM_DIR, "tables/params_by_model.rds"))

rows <- list()
for (m in MODELS) {
  e <- allp[[m]]; pn <- setdiff(names(e), c("SubjectNumber", "model", "Condition"))
  for (cn in COND) for (p in pn) {
    v <- e[[p]][e$Condition == cn]
    rows[[length(rows) + 1]] <- data.frame(model = m, label = model_label(m), condition = cn, parameter = p, n = sum(!is.na(v)),
                                           median = median(v, na.rm = TRUE), q25 = quantile(v, .25, na.rm = TRUE), q75 = quantile(v, .75, na.rm = TRUE))
  }
}
med <- do.call(rbind, rows); rownames(med) <- NULL
write.csv(med, file.path(SIM_DIR, "tables/parameter_medians.csv"), row.names = FALSE)
cat("participants per model and condition (should be 87 and 85 where all fits exist):\n")
print(do.call(rbind, lapply(MODELS, function(m) data.frame(model = m, blame = sum(allp[[m]]$Condition == "blame"), praise = sum(allp[[m]]$Condition == "praise")))))
print(med[med$model %in% c("NA2", "NA4", "NP2"), ], digits = 3)
