HIERARCHICAL STRATEGY MODELS (SUPPLEMENTARY INFORMATION: MODEL COMPARISON UNDER PARTIAL POOLING)
===============================================================================================

The strategy models of the paper are fitted to each participant separately (strategy/, JAGS). This folder refits six of them, NA0 to NA5, in one
hierarchical Bayesian model each (Stan), to check that the ranking of the models survives partial pooling over participants. NA3 is the selected model.
Authorship: N. Sullivan. Questions: n.sullivan@lse.ac.uk

Files
-----
  gen_strat_hier.py         writes strat_NA0_hier.stan ... strat_NA5_hier.stan (do not edit the .stan files by hand; change the generator and rerun it)
  strat_NA*_hier.stan       the hierarchical models
  fit_strat_hier.R          fits one model:  Rscript fit_strat_hier.R NA3 [key=value ...]   (options in its header); writes fits/strat_<model>_cond/
  loo_strat.R               compares the fitted models: PSIS-LOO and WAIC on trials from the saved participant parameters; writes estimates/
  run_all_fits.sh           fits all six models and runs loo_strat.R (several hours; needs R with cmdstanr, loo, posterior, and CmdStan 2.40)
  estimates/                cached comparison, which the paper script reads (pipeline_lib/r/pv1_strategy_hier.R, called from section5_strategy.m; ids 5.H*)
      loo_strat_summary.csv       one row per model: elpd_loo, WAIC, SE, elpd difference NA3 minus model with its SE, Pareto k, sampler diagnostics
      loo_strat_participants.csv  summed elpd_loo per participant and model
      loo_strat_results.txt       the printed comparison
  popdiff.R                 Supplementary Table S13, hierarchical columns: population-level condition difference of NA3 on the natural scale (reads fits/strat_NA3_cond;
                            writes estimates/popdiff_results.txt)
  real_cond_table.R         Supplementary Table S13: two-stage (strategy/estimates_final, pooled t test) and hierarchical condition differences side by side
                            (writes estimates/real_cond_table.csv, .txt; runs without the fits, from estimates/popdiff_results.txt)
  shrinkage_simulation/     simulation of how well the hierarchical N.3 recovers extreme individuals (Extreme Test; reported with ids 5.S*) and how well the three
                            methods recover condition differences (Condition Test). README.txt there
Fits (fits/) are not included; they are about 1 GB. Without estimates/ the paper script reports the hierarchical lines as NOT RUN.

Models
------
The value functions are those of strategy/models_final (no sensitivity parameter phi). P(choose left) = inverse logit of V_left - V_right, with
V = p L (or p L^alpha) + q w(R) + r pre, where L is life expectancy in years, R the responsibility in [0.005, 0.995] oriented so that higher is better in
both conditions, and pre = 1 for the preselected candidate:
  NA0  p L       + q R                              + r pre
  NA1  p L^alpha + q R                              + r pre
  NA2  p L^alpha + q R^b / (R^b + (1-R)^b)^(1/b)    + r pre     (Tversky-Kahneman-type weighting)
  NA3  p L^alpha + q R^b / (R^b + theta^b)          + r pre     (reference point theta; the model selected in the paper)
  NA4  p L       + q R^b / (R^b + (1-R)^b)^(1/b)    + r pre
  NA5  p L       + q R^b / (R^b + theta^b)          + r pre
gen_strat_hier.py is the authority for these forms.
Each participant parameter (p, q identity link; alpha, beta, r log link; theta logit link) is mu + delta * condition + deviation, with condition coded
+0.5 praiseworthy and -0.5 blameworthy, correlated deviations (LKJ(2), non-centred) and weakly informative priors (in the .stan files). The bounds on p, q
and r used in some of the JAGS models (for example >= 0 in NA0, NA1) are not imposed here.

Settings used for the paper
---------------------------
NA3: 4 chains, 1000 warmup and 1000 sampling iterations, adapt_delta 0.9 (fitted with the same Stan program under the name n3_hier.stan during development; priors identical).
NA0, NA1, NA2, NA4, NA5: 4 chains, 500 warmup and 500 sampling iterations, adapt_delta 0.95, max_treedepth 12.
run_all_fits.sh reproduces these. Refitting gives the same results to Monte Carlo error, not to the digit.

Caveats
-------
- Several fits have divergent transitions, R-hat above 1.01 or low effective sample size (see estimates/loo_strat_summary.csv). The differences between models are large relative to
  this noise, but the individual elpd values are approximate.
- PSIS-LOO on trials has Pareto k warnings for some trials in every model. Results use 400 thinned posterior draws per model (seed 11).
- Leave-one-trial-out predicts new trials of the same participants, not new participants.
