#!/bin/sh
# Fits the six hierarchical strategy models (NA0 to NA5) and compares them (loo_strat.R). About 30 to 60 minutes per model on 32 threads. Needs R with cmdstanr and CmdStan 2.40.
# NA3 was fitted for the paper with warmup 1000, sampling 1000, adapt_delta 0.9 (the N.3 fit); the others with warmup 500, sampling 500, adapt_delta 0.95, max_treedepth 12.
# Run from this folder.  Author: N. Sullivan; n.sullivan@lse.ac.uk
R="${RSCRIPT:-Rscript}"
$R fit_strat_hier.R NA3 chains=4 threads=8 warmup=1000 sampling=1000 adapt_delta=0.9 max_treedepth=10 > fit_NA3.log 2>&1
for m in NA2 NA4 NA5 NA1 NA0; do
  $R fit_strat_hier.R $m chains=4 threads=8 warmup=500 sampling=500 adapt_delta=0.95 max_treedepth=12 > fit_$m.log 2>&1
done
$R loo_strat.R > loo_strat.log 2>&1
$R popdiff.R > popdiff.log 2>&1                 # Table S13, hierarchical columns (estimates/popdiff_results.txt)
$R real_cond_table.R > real_cond_table.log 2>&1  # Table S13 (estimates/real_cond_table.*)
