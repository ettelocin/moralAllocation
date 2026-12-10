// DDM estimation code: first author N. Desai; edited by N. Sullivan. Questions: n.sullivan@lse.ac.uk
// static_DDM_null_stan.stan
// Static DDM, preselection influences neither drift nor starting point.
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
  vector[3] v_beta;                      // intercept, life expectancy, responsibility
  real z_raw;                            // starting point on the logit scale
}

transformed parameters {
  vector[N] v;
  vector[N] z;
  v = v_beta[1] + v_beta[2] * (life_L - life_R) + v_beta[3] * (prob_L - prob_R);
  z = rep_vector(inv_logit(z_raw), N);
}

model {
  a ~ gamma(3, 2);
  t ~ gamma(0.8, 2);
  v_beta ~ normal(0, 5);
  z_raw ~ normal(0, 2);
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
