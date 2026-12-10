STRATEGY-MODEL FITS (THE 36 BAYESIAN DECISION-STRATEGY MODELS)
==============================================================

    strategy/
      models/                    the original 36 JAGS model files, all with phi (kidney_decisions_IND_<model>.txt), from which make_models_nophi.R writes models_final/
      models_final/              the same models without the sensitivity parameter phi for the 18 additive models (see below); the files the final fits used
      fit_strategy_models.R      fits with JAGS from R, one participant per run; all options in its header
      run_all_fits.R             launcher for the full fits
      estimates_final/           the fits used in the paper (all 351 recorded trials per participant; provenance in fit_provenance.csv)
      estimates_ml/              per-participant maximum-likelihood parameters of NA2 and NA3 (recovery sources, shrinkage simulation)
      estimates_recovery_nophi_waic/  summaries of the strategy-model recovery (Supplementary Tables S6, S7)
      final_nophi_results/       model comparison tables of the final fits (Table S4)
      (The earlier and partial fit passes that estimates_final was assembled from are not included.)
      recovery_sources_ml/, run_recovery_*.R, make_*.R, *_summary.R   parameter and model recovery

  Why the additive models have no phi (Supplementary Methods). The additive models once had a choice-sensitivity parameter phi. Their
  choice probability depends on phi only through phi x p, phi x q and phi x tau, so phi is not identified apart from the scale of p, q and
  tau. The ordinary recovery with phi still looked good (r = 0.99 between recovered and source phi; estimates_recovery_with_phi/, a stored
  summary whose 200 fits are not included), so a decoupled test was run: phi was multiplied by 0.5, 2 or 4 and p, q and tau divided by the
  same factor, which leaves the choice probabilities unchanged, and NA2 (with phi) was refitted. The recovered phi barely followed the
  change (slope 0.20, SE 0.11; 1 = identified, 0 = not identified), so phi was removed (make_models_nophi.R: models/ -> models_final/).
  The test is kept because it is the evidence for that choice; no reported result uses phi. Files:
      recovery_sources/NA2_param_ests.csv   frozen NA2 source participants (fitted with phi)
      make_decoupled_sources.R              -> recovery_sources_decoupled/ (new phi and rescaled p, q, tau; reproduces the shipped files)
      run_phi_decoupled.R                   fits (with models/) -> ../model_cache/strategy_recovery_decoupled/ (included)
      phi_decoupled_summary.R               slope, SE and figure (run by paper)

Authorship: fit_strategy_models.R, run_all_fits.R and make_models_nophi.R: first author S. Yin; edited by N. Sullivan. All other scripts (recovery, summaries, simulations): N. Sullivan. Questions: n.sullivan@lse.ac.uk

Naming: first letter N / A / R = no, absolute, relative threshold; second letter A / P = Addition / Products; digit 0 to 5 = value-function variant (Table S2).

Settings of fit_strategy_models.R
-----------------------------------
- Trials: all 351 recorded trials (trials=all, used for estimates_final) or the trials of the DDM trial table (trials=clean / table).
- Starting values: each chain starts from its own values (inits=dispersed), so R-hat can detect non-convergence.
- DIC = Dbar + pD with pD = Dbar - D(posterior mean choice probabilities); WAIC from the pointwise log likelihood; BIC = -2 LL + k log N.
- One JAGS run per participant (the model has independent priors per participant); seeds are set.

Identification
--------------
1. The sensitivity phi is not identified. In all 36 models the choice probability is 1 / (1 + exp(phi * (V_B - V_A))) and every value is a
   sum of terms weighted by p, q and r. Multiplying phi by any constant and dividing p, q and r by it leaves every probability unchanged.
   Only the products phi*p, phi*q, phi*r are informed by the data. For the 18 additive models models_final/ therefore drops phi (the weights keep
   their meaning as the products; prior ranges are the original ranges times the upper bound of phi). The final fits use these models.
2. The life-expectancy weight trades off against its exponent. In models with a curvature parameter the term is p * LE^alpha: a large p with a small
   alpha and a small p with a large alpha fit almost equally well.
3. The reference-point weight is PR^beta / (PR^beta + theta^beta), which equals 0.5 at PR = theta.

Fit statistics (BIC, DIC, WAIC) are stable across settings; parameters along the unidentified directions are shaped by the prior bounds, so the identified
products, ratios such as q/p, and alpha and beta are the safer quantities for statements about parameters.

run_all_fits.R
----------------
- All 36 models at the paper's length, for the model comparison.
- Convergence (parameters, products, deviance) is reported per fit in strategy_fit_summary.csv.
Fits whose chains sit in different modes are refitted with a 12-chain pilot to find the better mode and 6 chains started there; chains more than 10 deviance
units above the best chain are dropped (at least 3 chains kept). estimates_final/fit_provenance.csv lists the source of each fit.
