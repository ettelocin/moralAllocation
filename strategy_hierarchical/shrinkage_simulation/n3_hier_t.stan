// n3_hier_t.stan  (n3_hier.stan with a multivariate-t population distribution; EXPLORATORY, shrinkage test)
// EXPLORATORY (not pre-registered). Hierarchical version of strategy model N.3 with framing condition as a predictor
// of every participant-level parameter. Replaces the two-stage approach (fit each
// participant, then compare conditions with t-tests) by one model over all participants.
//
// Value of a candidate:  V = p * L^alpha + q * R^beta / (R^beta + theta^beta) + r * preselected
// P(choose left) = inv_logit(V_left - V_right)     (same as strategy/models_final/kidney_decisions_IND_NA3.txt, no phi)
// L life expectancy (years), R responsibility in [0, 1] (higher is better in both conditions; bounded to [0.005, 0.995]).
//
// Participant parameters (link scale):  p, q (identity), log alpha, log beta, logit theta, log r.
// theta_j = mu + delta * cond_j + diag(sd) * Lcorr * z_j   with cond = +0.5 praiseworthy, -0.5 blameworthy,
// so mu is the grand mean and delta the praiseworthy minus blameworthy difference on the link scale.
// Non-centred parameterisation; correlations between parameters (the ridges of N.3) are estimated (LKJ).
//
// Heavy-tailed population: participant deviations are scaled by lambda_j = 1/sqrt(w_j), w_j ~ Gamma(nu/2, nu/2), so deviations are multivariate t with nu degrees of freedom.
// Author: N. Sullivan. Questions: n.sullivan@lse.ac.uk
functions {
  real partial_ll(array[] int idx, int start, int end, array[] int subj, array[] int y,
                  vector logLL, vector logLR, vector logRL, vector logRR, vector preL, vector preR,
                  vector p, vector q, vector al, vector be, vector lth, vector r) {
    array[end - start + 1] int s = subj[start:end];
    vector[end - start + 1] ps = p[s]; vector[end - start + 1] qs = q[s]; vector[end - start + 1] als = al[s];
    vector[end - start + 1] bes = be[s]; vector[end - start + 1] ths = lth[s]; vector[end - start + 1] rs = r[s];
    vector[end - start + 1] VL = ps .* exp(als .* logLL[start:end]) + qs .* inv_logit(bes .* (logRL[start:end] - ths)) + rs .* preL[start:end];
    vector[end - start + 1] VR = ps .* exp(als .* logLR[start:end]) + qs .* inv_logit(bes .* (logRR[start:end] - ths)) + rs .* preR[start:end];
    return bernoulli_logit_lpmf(y[start:end] | VL - VR);
  }
}
data {
  int<lower=1> N;                         // trials
  int<lower=1> J;                         // participants
  array[N] int<lower=1, upper=J> subj;
  vector[J] cond;                         // +0.5 praise, -0.5 blame
  vector[N] lifeL; vector[N] lifeR;
  vector[N] respL; vector[N] respR;       // responsibility, 0 to 1, higher better
  vector[N] preL;  vector[N] preR;        // 1 if that candidate was preselected
  array[N] int<lower=0, upper=1> y;       // 1 = chose left
  int<lower=1> grainsize;
  int<lower=0, upper=1> cond_effect;      // 0 fits the model without condition effects (for model comparison)
}
transformed data {
  int K = 6;
  array[N] int idx = linspaced_int_array(N, 1, N);
  vector[N] logLL = log(lifeL); vector[N] logLR = log(lifeR);
  vector[N] logRL = log(respL); vector[N] logRR = log(respR);
}
parameters {
  vector[K] mu;
  vector[K] delta;
  vector<lower=0>[K] sd_;
  cholesky_factor_corr[K] Lcorr;
  matrix[K, J] z;
  vector<lower=0>[J] w;                    // mixing weights (t population)
  real<lower=1> nu;                       // degrees of freedom
}
transformed parameters {
  matrix[J, K] par_;                       // link scale, one row per participant
  {
    matrix[K, J] dev = diag_pre_multiply(sd_, Lcorr) * z;
    for (j in 1:J)
      for (k in 1:K)
        par_[j, k] = mu[k] + (cond_effect ? delta[k] * cond[j] : 0) + dev[k, j] / sqrt(w[j]);
  }
}
model {
  // group means: p, q, log alpha, log beta, logit theta, log r
  mu[1] ~ normal(15, 20);   delta[1] ~ normal(0, 15);   sd_[1] ~ normal(0, 20);
  mu[2] ~ normal(20, 40);   delta[2] ~ normal(0, 20);   sd_[2] ~ normal(0, 50);
  mu[3] ~ normal(-1, 1);    delta[3] ~ normal(0, 1);    sd_[3] ~ normal(0, 1);
  mu[4] ~ normal(0.5, 1);   delta[4] ~ normal(0, 1);    sd_[4] ~ normal(0, 1);
  mu[5] ~ normal(1.5, 1);   delta[5] ~ normal(0, 1);    sd_[5] ~ normal(0, 1);      // tighter than v1 (1, 1.5, 1.5): theta is barely identified when it is near 1, which caused divergences
  mu[6] ~ normal(-0.5, 1.5); delta[6] ~ normal(0, 1.5); sd_[6] ~ normal(0, 1.5);
  Lcorr ~ lkj_corr_cholesky(2);
  to_vector(z) ~ std_normal();
  w ~ gamma(nu / 2, nu / 2);
  nu ~ gamma(2, 0.1);
  target += reduce_sum(partial_ll, idx, grainsize, subj, y, logLL, logLR, logRL, logRR, preL, preR,
                       par_[, 1], par_[, 2], exp(par_[, 3]), exp(par_[, 4]), log_inv_logit(par_[, 5]), exp(par_[, 6]));
}
generated quantities {
  // participant parameters on the natural scale, and group summaries by condition
  matrix[J, K] par_nat;
  vector[K] mean_blame; vector[K] mean_praise; vector[K] mean_diff;     // means of the participant parameters by condition
  vector[K] med_blame;  vector[K] med_praise;                           // group-level typical values (link scale back-transformed)
  corr_matrix[K] Omega = multiply_lower_tri_self_transpose(Lcorr);
  {
    int nb = 0; int np = 0;
    mean_blame = rep_vector(0, K); mean_praise = rep_vector(0, K);
    for (j in 1:J) {
      par_nat[j, 1] = par_[j, 1]; par_nat[j, 2] = par_[j, 2];
      par_nat[j, 3] = exp(par_[j, 3]); par_nat[j, 4] = exp(par_[j, 4]);
      par_nat[j, 5] = inv_logit(par_[j, 5]); par_nat[j, 6] = exp(par_[j, 6]);
      if (cond[j] > 0) { np += 1; mean_praise += par_nat[j]'; } else { nb += 1; mean_blame += par_nat[j]'; }
    }
    mean_blame /= nb; mean_praise /= np; mean_diff = mean_praise - mean_blame;
    for (k in 1:K) {
      real lb = mu[k] - 0.5 * (cond_effect ? delta[k] : 0); real lp = mu[k] + 0.5 * (cond_effect ? delta[k] : 0);
      if (k <= 2) { med_blame[k] = lb; med_praise[k] = lp; }
      else if (k == 5) { med_blame[k] = inv_logit(lb); med_praise[k] = inv_logit(lp); }
      else { med_blame[k] = exp(lb); med_praise[k] = exp(lp); }
    }
  }
}
