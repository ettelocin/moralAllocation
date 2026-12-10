DDM FITS
========

Everything needed to estimate the drift-diffusion models of the paper from the raw-derived trial data, without MATLAB, and the estimates themselves.

    ddm/
      models/           Stan files, one per model
      fit_ddms.R        fits, caches, and writes the estimate files (all options in its header)
      run_all_fits.R    one-line launcher for the full-length fits
      ddm_common.R      data list, starting values, simulation, the function that runs one fit
      recovery_*.R      parameter-recovery design, simulator check and summaries
      estimates/        the results, as plain CSV (see below)

Authorship: the fitting code (fit_ddms.R, ddm_common.R, run_all_fits.R) and the Stan models: first author N. Desai; edited by N. Sullivan. The recovery scripts: N. Sullivan. Questions: n.sullivan@lse.ac.uk

How to run
----------

    Rscript ddm/run_all_fits.R              # all models, all and odd trials, 3 workers
    Rscript ddm/run_all_fits.R cores=2      # fewer workers
    Rscript ddm/run_all_fits.R run=0        # do not fit; rewrite the CSV files from what is cached

Run paper once first: it builds the trial table from the raw files.

The run can be stopped at any time and started again. Each fit is saved as soon as it finishes (one file per model per participant in
model_cache/fits_data_<tag>/stan/), and finished fits are skipped. The tag is a checksum of the trial table, so fits are tied to the data they were made on.

Where the results are
---------------------

  File in ddm/estimates/: Content
  <model>_param_ests.csv: Posterior means, one row per participant (parameter columns, then SubjectNumber).
  <model>_odd_param_ests.csv: The same for fits to odd-numbered trials (cross-validation).
  ddm_waic_wide.csv: WAIC by participant (rows) and model (columns), all trials. Column sums are the summed WAIC of the paper.
  ddm_fit_summary.csv: One row per fit: WAIC, effective number of parameters, LOO, high Pareto k count, largest R-hat, smallest effective sample size, divergent transitions, trials, chains, iterations, seed.
  <model>_recovery.csv: Parameter recovery: recovered and source values per simulated dataset.
  ddm_fit_settings.txt: Software versions, the trial table and its checksum, settings.

Models
------

  File: Model
  addm_2theta_att_full_stan.stan: Attentional DDM, one discount per attribute
  addm_1theta_stan_full.stan: Attentional DDM, one discount (the two-theta model with a single theta)
  static_DDM_{null,vonly,zonly,full}_stan.stan: Preselection in neither, the drift rate, the starting point, or both
  tddm_life_later_stan.stan, tddm_prob_later_stan.stan: tDDM 2 and tDDM 3 (reconstructed from the supplement's description; the likelihood is a GUESS)

tDDM 1 of the supplement has the same equations as the full static DDM, so that fit serves both.

Notes on the models
-------------------
- The likelihood: left choices use wiener(a, t, z, v) and right choices wiener(a, t, 1 - z, -v), the standard reflection for the lower boundary.
- Gaze enters as a trial average: the drift is one number per trial, a mix of the "looking left" and "looking right" drifts weighted by dwell shares. The order and timing of dwells within the trial are not used.
- Dwell shares ignore time off the candidates: atten_L + atten_R = 1 on every trial.
- Life expectancy enters in years and responsibility in percentage points (0 to 100, negative under blame framing), so the drift weights are on very different scales.
- The upper bound of non-decision time is each participant's fastest retained response.
- WAIC is computed from a pointwise log likelihood that repeats the model's likelihood exactly.
