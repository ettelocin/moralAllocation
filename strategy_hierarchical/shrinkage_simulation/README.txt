SHRINKAGE SIMULATION (DOES THE HIERARCHICAL MODEL PULL EXTREME INDIVIDUALS TOWARD THE MIDDLE?)
=============================================================================================

Hierarchical models shrink participant estimates toward the group mean. Social decisions may involve participants with extreme preferences, so this folder
tests, by simulation, how well the hierarchical N.3 recovers extreme individuals. This is the justification for using the per-participant (two-stage) fits for
the condition comparisons in the main manuscript. Author: N. Sullivan; n.sullivan@lse.ac.uk

Design
------
Choices of 86 participants (43 per condition, seed 1) are simulated from model N.3 on the real stimuli, with participant parameters (the truth) taken from the
per-participant maximum-likelihood fits (strategy/estimates_ml/NA3_param_ml.csv):
  ml  the raw ML parameters. Some sit on the optimiser's bounds (alpha = 5, r = 50, p = 100), which gives true values of the contribution of life expectancy up to 2e8.
  w   the same parameters winsorised at the 5th and 95th percentile (theta clipped to [0.02, 0.95]), so that no participant sits on a bound.
The data are fitted by the hierarchical N.3 with a normal population distribution (n3_hier.stan) or a multivariate-t population distribution (n3_hier_t.stan; participant
deviations scaled by 1/sqrt(w_j), w_j ~ Gamma(nu/2, nu/2), nu ~ Gamma(2, 0.1)), and by per-participant maximum likelihood (theta <= 1, 25 starting values).
Because the six N.3 parameters trade off along ridges, recovery is judged on quantities that the data identify: Rlife (contribution of the full life-expectancy range
to the value difference), Rresp (contribution of the full responsibility range), lratio (log of Rresp over Rlife), sens (SD of the value difference over the participant's trials) and r.
Reported: rank correlation with the truth, slope of the estimate on the truth, "extremes kept" (distance of the estimate from the median over that of the truth for the 10 percent
most extreme true values; 1 = full size), mean estimate and truth in the extreme deciles, and 95 percent interval coverage.

Files
-----
  sim_n3_fit.R          ml truth, normal population (writes sim_n3_data.csv, sim_n3_truth.csv, fits/sim_n3_mltruth)
  sim_n3_fit2.R         truth=w|ml, model=normal|t (writes sim_n3w_data.csv or reads sim_n3_data.csv; fits/sim_n3_<truth>_<model>)
  n3_hier.stan, n3_hier_t.stan   the hierarchical models
  sim_n3_analyze2.R     compares estimates with the truth; writes estimates/
  sim_cond_fit.R        Condition Test: hierarchical N.3 on the winsorised-truth data with the condition labels permuted (rep=1..4; rep 0 = observed labels = the fit of sim_n3_fit2.R)
  sim_cond_jags.R       Condition Test: the paper's two-stage JAGS fits (strategy/models_final NA3, informed restarts) on the same data
  sim_cond_ml.R         Condition Test: per-participant maximum likelihood on the same data
  sim_cond_analyze.R    Condition Test: estimate against truth for the three methods; false positives under permuted labels (Supplementary Information, Condition Test)
  run_all.sh            runs everything (about 18 to 24 hours)
  estimates/            cached results read by the paper script (pipeline_lib/r/pv1_shrinkage_sim.R, called from section5_strategy.m; ids 5.S*):
      sim_n3_estimates_<scenario>.csv      truth, hierarchical estimate and 95 percent interval, and ML estimate per simulated participant and quantity
      sim_n3_fit_diagnostics_<scenario>.csv sampler diagnostics (and nu for the t fits)
      sim_n3_ml.csv, sim_n3w_ml.csv        cached per-participant ML fits; sim_n3_results2.txt  the printed tables
      sim_cond_results.txt, sim_cond_results.csv   Condition Test results (the numbers in the Supplementary Information)
      sim_cond_jags_est.csv, sim_cond_ml_est.csv, sim_cond_labels_rep1..4.csv   its cached two-stage estimates and permuted labels
Fits and simulated data (fits/, sim_*_data.csv) are not included.

Caveats
-------
- Several of these fits have divergences, max-treedepth hits, R-hat above 1.01 or low ESS (the t fits are worse), see estimates/sim_n3_fit_diagnostics_*.csv.
- Per-participant ML is not a clean benchmark: on the simulated data it returns extreme values for some quantities (for example Rlife up to 2e8).
- The truth is itself a set of ML fits, a heavy-tailed but arbitrary population.