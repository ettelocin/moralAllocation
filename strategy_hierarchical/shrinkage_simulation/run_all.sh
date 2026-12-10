#!/bin/sh
# Shrinkage simulation: four hierarchical N.3 fits on simulated choices, then the comparison with the truth (about 6 to 12 hours; needs R with cmdstanr, posterior, CmdStan 2.40).
# Run from this folder.  Author: N. Sullivan; n.sullivan@lse.ac.uk
R="${RSCRIPT:-Rscript}"
$R sim_n3_fit.R threads=4 > sim_n3_mltruth.log 2>&1                      # raw ML truth, normal population (writes sim_n3_data.csv)
$R sim_n3_fit2.R truth=w model=normal threads=4 > sim_n3w_normal.log 2>&1   # winsorised truth, normal population
$R sim_n3_fit2.R truth=w model=t threads=4 > sim_n3w_t.log 2>&1            # winsorised truth, t population
$R sim_n3_fit2.R truth=ml model=t threads=4 > sim_n3ml_t.log 2>&1          # raw ML truth, t population
$R sim_n3_analyze2.R > sim_n3_analyze2.log 2>&1                            # writes estimates/
# Condition Test (Supplementary Information): the same simulated data (winsorised truth) with the observed labels (the fit above) and four permutations of the labels,
# analysed by the hierarchical model, the paper's two-stage JAGS fits and per-participant maximum likelihood (about 12 hours more).
for rep in 1 2 3 4; do $R sim_cond_fit.R rep=$rep threads=4 > sim_cond_rep$rep.log 2>&1; done
$R sim_cond_jags.R > sim_cond_jags.log 2>&1                                # two-stage JAGS (strategy/models_final NA3)
$R sim_cond_ml.R > sim_cond_ml.log 2>&1                                    # two-stage maximum likelihood
$R sim_cond_analyze.R > sim_cond_analyze.log 2>&1                          # writes estimates/sim_cond_results.*
