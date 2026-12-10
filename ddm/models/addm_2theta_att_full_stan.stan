// DDM estimation code: first author N. Desai; edited by N. Sullivan. Questions: n.sullivan@lse.ac.uk
// addm_2theta_att_full_stan.stan
// Multi-attribute attentional DDM with one discount per attribute.
//
// Wiener first-passage time likelihood; upper boundary = choose left.
// a boundary separation, t non-decision time, z relative starting point, v drift.
// Priors (as in addm_2theta_att_full_stan.stan):
//   a ~ gamma(3, 2), t ~ gamma(0.8, 2) on (0, rt_min), drift weights ~ normal(0, 5),
//   starting-point weights ~ normal(0, 2). See ddm/README.txt for what was checked and changed.
data {
  int<lower=0> N;
  vector[N] life_L;                      // life expectancy, left candidate (years)
  vector[N] life_R;
  vector[N] prob_L;                      // responsibility, left candidate (percent; negative under blame framing)
  vector[N] prob_R;
  vector[N] atten_L;                     // share of dwell time on the left candidate
  vector[N] atten_R;
  vector[N] default_LR;                  // 1 left preselected, -1 right preselected, 0 neither
  vector[N] rt;                          // response time (s)
  real rt_min;                           // fastest response of the participant (upper bound of t)
  array[N] int<lower=0, upper=1> resp;   // 1 = left (upper boundary), 0 = right
}

transformed data {
  // trials split by response, so that the likelihood is evaluated in two vectorised calls
  int N_up = sum(resp);
  array[N_up] int up;
  array[N - N_up] int lo;
  {
    int i = 0; int j = 0;
    for (n in 1:N) {
      if (resp[n] == 1) { i += 1; up[i] = n; } else { j += 1; lo[j] = n; }
    }
  }
}

parameters {
  real<lower=0> a;
  real<lower=0, upper=rt_min> t;
  real<lower=0, upper=1> theta_life;     // discount on unattended life expectancy (uniform prior from the bounds)
  real<lower=0, upper=1> theta_prob;     // discount on unattended responsibility
  real v0;
  real v_life;
  real v_prob;
  real v_default;
  vector[2] z_beta;
}

transformed parameters {
  vector[N] v;
  vector[N] z;
  v = v0 + v_default * default_LR
      + atten_L .* (v_life * (life_L - theta_life * life_R) + v_prob * (prob_L - theta_prob * prob_R))
      + atten_R .* (v_life * (theta_life * life_L - life_R) + v_prob * (theta_prob * prob_L - prob_R));
  z = inv_logit(z_beta[1] + z_beta[2] * default_LR);
}

model {
  a ~ gamma(3, 2);
  t ~ gamma(0.8, 2);
  v0 ~ normal(0, 5);
  v_life ~ normal(0, 5);
  v_prob ~ normal(0, 5);
  v_default ~ normal(0, 5);
  z_beta ~ normal(0, 2);
  target += wiener_lpdf(rt[up] | a, t, z[up], v[up]);
  target += wiener_lpdf(rt[lo] | a, t, 1 - z[lo], -v[lo]);
}

generated quantities {
  vector[N] log_lik;                     // pointwise log likelihood, for WAIC and LOO
  for (n in 1:N) {
    if (resp[n] == 1) log_lik[n] = wiener_lpdf(rt[n] | a, t, z[n], v[n]);
    else              log_lik[n] = wiener_lpdf(rt[n] | a, t, 1 - z[n], -v[n]);
  }
}
