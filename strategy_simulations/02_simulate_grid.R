# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# 02_simulate_grid.R: P(choose candidate A) on the stimulus grid (candidate B = reference 10 years, second attribute 0.5) for all 36 models and both conditions,
# from the per-participant maximum-likelihood parameters (01b_ml_params.R). For every model and condition:
#   avg     every participant's own parameters simulated, predicted probabilities averaged over participants (main specification: no single "average" parameter set
#           is coherent for the ridge-shaped and threshold parameters)
#   med     parameters = median across participants of each fitted parameter (the simple "average participant")
#   avg_pre as avg, but candidate A is the preselected candidate (preselection boost)
source("strategy_simulations/sim_lib.R")
source(file.path(SIM_DIR, "ml_lib.R"))
allp <- readRDS(file.path(SIM_DIR, "tables/params_ml_by_model.rds"))
G <- make_grid(); Gp <- make_grid(pre_A = 1)
out <- list()
for (m in MODELS) {
  e <- allp[[m]]; pn <- read_model(m)$pars
  for (cn in COND) {
    ec <- e[e$Condition == cn, ]
    pm <- as.data.frame(lapply(ec[pn], median, na.rm = TRUE))
    out[[m]][[cn]] <- list(avg = rowMeans(eval_R(m, ec[pn], G)), med = eval_R(m, pm, G)[, 1], avg_pre = rowMeans(eval_R(m, ec[pn], Gp)))
  }
  cat(m, "done\n")
}
saveRDS(list(grid = G$grid, sims = out), file.path(SIM_DIR, "tables/grid_simulations.rds"))
cat("max abs difference, median-parameter vs participant-average picture, by model (blame, praise):\n")
print(round(t(sapply(MODELS, function(m) sapply(COND, function(cn) max(abs(out[[m]][[cn]]$med - out[[m]][[cn]]$avg))))), 2))
