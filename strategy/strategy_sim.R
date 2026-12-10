# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# strategy_sim.R: choice probabilities of the 36 strategy models for given parameter values, for simulating data in the recovery checks (2026-10-23).
# The JAGS model files (strategy/models/kidney_decisions_IND_<model>.txt) have one structure: priors "par[j] ~ dunif(a, b)", a deterministic chain ending in binval[i,j], and two
# Bernoulli lines (choicedata = the data, prdkdata = the posterior predictive). Here the prior lines and the two Bernoulli lines are removed and the parameters are passed as data, so JAGS
# only evaluates binval = P(choose candidate A) for each trial. The model equations are the text of the model files, not a re-implementation.
# Used by strategy/fit_strategy_models.R (options sim_gen, sim_params, sim_rep) and tested by strategy/test_strategy_sim.R.

strategy_evaluator_text <- function(model_file) {
  txt <- readLines(model_file, warn = FALSE)
  prior <- grepl("^[[:space:]]*[A-Za-z]+[[]j[]][[:space:]]*~[[:space:]]*dunif", txt)
  bern <- grepl("^[[:space:]]*(choicedata|prdkdata)[[]i,j[]][[:space:]]*~[[:space:]]*dbern", txt)
  if (sum(bern) != 2) stop("unexpected Bernoulli lines in ", model_file)
  txt[!(prior | bern)]
}

# dat: the data list built by fit_strategy_models.R (choiceAva, choiceAvb, choiceBva, choiceBvb, pApreSlct, pBpreSlct, numSubject = 1, numTrials);
# params: named list or vector with the model's parameters (names as in the model file). Returns P(choose A) for every trial.
strategy_binval <- function(model_file, dat, params) {
  tf <- tempfile(fileext = ".txt"); on.exit(unlink(tf))
  writeLines(strategy_evaluator_text(model_file), tf)
  dd <- dat[setdiff(names(dat), "choicedata")]
  for (nm in names(params)) dd[[nm]] <- array(as.numeric(params[[nm]]), dim = 1)
  jm <- rjags::jags.model(tf, data = dd, n.chains = 1, n.adapt = 0, quiet = TRUE)
  b <- rjags::jags.samples(jm, "binval", n.iter = 1, progress.bar = "none")$binval
  as.numeric(b)
}
