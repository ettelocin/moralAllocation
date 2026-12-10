// DDM estimation code: first author N. Desai; edited by N. Sullivan. Questions: n.sullivan@lse.ac.uk
// tddm_prob_later_stan.stan
// tDDM 3: responsibility enters the drift at time s; life expectancy from the start.
//
// RECONSTRUCTION from the supplement. The supplement gives the drift
// of the full static DDM and "attribute difference = 0 if t < |s|". This file implements that as a
// two-stage diffusion: the drift is v1 (without the late attribute) until decision time s and
// v2 (with it) afterwards. The likelihood is the exact first-passage density of that process:
//   decision time <= s : the ordinary Wiener density with drift v1;
//   decision time >  s : the density of the position at time s (absorbing boundaries, drift v1)
//                        integrated against the first-passage density from that position with
//                        drift v2. Both are written as sine series, so the integral over position
//                        has a closed form and no numerical quadrature is needed.
// Checked against simulation and against the one-stage density: see ddm/reports/TDDM_likelihood.md.
// Upper boundary = choose left. Priors as in the aDDM file for the shared parameters;
// s ~ half-normal(0, 1) is set here (the prior is not stated).
functions {
  // Log density of a response at the UPPER boundary at response time rt.
  // a boundary separation, t non-decision time, w relative starting point,
  // v1 drift before decision time s, v2 drift after it. Unit diffusion noise.
  // For a response at the lower boundary call it with 1 - w, -v1, -v2.
  real tddm_upper_lpdf(real rt, real a, real t, real w, real v1, real v2, real s) {
    real u = rt - t - s;                 // decision time spent in the second stage
    real c = v1 - v2;
    real q = square(pi() / a) / 2;       // decay rate of the first sine mode
    // one-stage cases: response before the switch, or the same drift in both stages; and switch
    // times (or times since the switch) too short for 200 series terms, where the density is
    // within rounding of the one-stage density
    if (u <= 0 || abs(c) * a < 1e-8 || q * u * 40000 < 36) return wiener_lpdf(rt | a, t, w, v1);
    if (q * s * 40000 < 36) return wiener_lpdf(rt | a, t, w, v2);
    {
      int K = 1;
      int J = 1;
      real h = fmax(c * a, 0);           // taken out of the sum so that exp() cannot overflow
      real eca = exp(c * a - h);
      real emh = exp(-h);
      real g = pi() / a;
      real total = 0;
      while (K < 200 && q * s * (K + 1) * (K + 1) < 36) K += 1;
      while (J < 200 && q * u * (J + 1) * (J + 1) < 36) J += 1;
      {
        vector[K] A;
        vector[J] B;
        vector[K + J + 1] D;             // D[m + 1] holds the closed-form integral term for mode difference or sum m
        array[K * J] int idx_diff;
        array[K * J] int idx_sum;
        for (k in 1:K) A[k] = sin(k * pi() * w) * exp(-q * s * k * k);
        for (j in 1:J) B[j] = (j % 2 == 1 ? j : -j) * exp(-q * u * j * j);
        for (m in 0:(K + J)) D[m + 1] = (eca * (m % 2 == 0 ? 1 : -1) - emh) / (square(c) + square(m * g));
        // total = sum over k, j of A[k] * B[j] * (D[|k - j|] - D[k + j]). Entry (j, k) of the J x K matrix
        // sits at position (k - 1) * J + j (column-major). Two indexed vectors and one matrix-vector
        // product replace K separate dot products over freshly indexed vectors; this keeps the autodiff
        // tape near 2 * K * J nodes instead of about 5 * K * J (about 11 MB per trial at K = J = 200).
        // Same value and gradient as the earlier loop to rounding (3e-14 over 49 test points).
        for (k in 1:K) {
          for (j in 1:J) {
            idx_diff[(k - 1) * J + j] = abs(k - j) + 1;
            idx_sum[(k - 1) * J + j] = k + j + 1;
          }
        }
        total = dot_product(B, to_matrix(D[idx_diff] - D[idx_sum], J, K) * A);
      }
      return log(pi()) - 3 * log(a) - v1 * w * a - square(v1) * s / 2 + v2 * a - square(v2) * u / 2 + h
             + log(fmax(c * total, 1e-300));
    }
  }
}

data {
  int<lower=0> N;
  vector[N] life_L;                      // life expectancy, left candidate (years)
  vector[N] life_R;
  vector[N] prob_L;                      // responsibility, left candidate (percent; negative under blame framing)
  vector[N] prob_R;
  vector[N] atten_L;                     // not used by this model
  vector[N] atten_R;
  vector[N] default_LR;                  // 1 left preselected, -1 right preselected, 0 neither
  vector[N] rt;                          // response time (s)
  real rt_min;                           // fastest response of the participant (upper bound of t)
  array[N] int<lower=0, upper=1> resp;   // 1 = left (upper boundary), 0 = right
}

parameters {
  real<lower=0> a;
  real<lower=0, upper=rt_min> t;
  vector[4] v_beta;                      // intercept, life expectancy, responsibility, preselection
  vector[2] z_beta;                      // intercept, preselection
  real<lower=0> s;                       // entry time of the late attribute (s of decision time)
}

transformed parameters {
  vector[N] v1;                          // drift before s
  vector[N] v;                           // drift after s
  vector[N] z;
  v1 = v_beta[1] + v_beta[2] * (life_L - life_R) + v_beta[4] * default_LR;
  v = v1 + v_beta[3] * (prob_L - prob_R);
  z = inv_logit(z_beta[1] + z_beta[2] * default_LR);
}

model {
  a ~ gamma(3, 2);
  t ~ gamma(0.8, 2);
  v_beta ~ normal(0, 5);
  z_beta ~ normal(0, 2);
  s ~ normal(0, 1);                      // half-normal through the lower bound
  for (n in 1:N) {
    if (resp[n] == 1) target += tddm_upper_lpdf(rt[n] | a, t, z[n], v1[n], v[n], s);
    else              target += tddm_upper_lpdf(rt[n] | a, t, 1 - z[n], -v1[n], -v[n], s);
  }
}

generated quantities {
  vector[N] log_lik;                     // pointwise log likelihood, for WAIC and LOO
  for (n in 1:N) {
    if (resp[n] == 1) log_lik[n] = tddm_upper_lpdf(rt[n] | a, t, z[n], v1[n], v[n], s);
    else              log_lik[n] = tddm_upper_lpdf(rt[n] | a, t, 1 - z[n], -v1[n], -v[n], s);
  }
}
