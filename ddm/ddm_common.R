# DDM estimation code: first author N. Desai; edited by N. Sullivan. Questions: n.sullivan@lse.ac.uk
# ddm_common.R
# Shared helpers for the DDM scripts (ddm/fit_ddms.R and pipeline_lib/r/pv1_ddm_post.R):
# trial ordering and subsets, the Stan data list, initial values, simulation,
# and the function that runs and summarises one fit.
#
# The data list follows the variable names in ddm/models/addm_2theta_att_full_stan.stan.

# Trials of one participant in presentation order (Block, then Trial).
# Trials are ordered by Block and Trial (presentation order).
order_trials <- function(x) x[order(x$Block, x$Trial), ]

# "all", "odd" or "even" trials of one participant, counted over the retained
# trials in presentation order.
subset_trials <- function(x, subset) {
  x <- order_trials(x)
  i <- seq_len(nrow(x))
  if (subset == "odd") x[i %% 2 == 1, ] else if (subset == "even") x[i %% 2 == 0, ] else x
}

# Data list for every DDM in paper. Each Stan file reads the entries it
# declares; rstan ignores the others.
make_data <- function(x) {
  list(N = nrow(x),
       life_L = x$lifeL, life_R = x$lifeR,
       prob_L = x$probL, prob_R = x$probR,
       atten_L = x$gazeLeftProp, atten_R = x$gazeRightProp,   # proportion of dwell time on each candidate
       default_LR = x$preSelectLR,                            # 1 left preselected, -1 right, 0 none
       z_x = cbind(1, x$preSelectLR),                         # starting point: intercept + preselection
       rt = x$RT, rt_min = min(x$RT),
       resp = x$choseL)                                       # upper boundary = left
}

# Trial-level drift and starting point implied by one parameter vector.
# Returns v1 (drift before the switch time), v2 (drift after it), ts (switch
# time in decision time; 0 when the drift is constant), z, a and t.
# p is a named numeric vector with the Stan parameter names, e.g. "v_beta[2]".
ddm_trial_pars <- function(model, p, x) {
  g <- function(n) unname(p[n])
  lifeLR <- x$lifeL - x$lifeR; probLR <- x$probL - x$probR; def <- x$preSelectLR
  n <- nrow(x); ts <- rep(0, n)
  if (grepl("^addm_", model)) {
    th_l <- if (model == "addm_1theta_stan_full") g("theta") else g("theta_life")
    th_p <- if (model == "addm_1theta_stan_full") g("theta") else g("theta_prob")
    v1 <- g("v0") + g("v_default") * def +
      x$gazeLeftProp  * (g("v_life") * (x$lifeL - th_l * x$lifeR) + g("v_prob") * (x$probL - th_p * x$probR)) +
      x$gazeRightProp * (g("v_life") * (th_l * x$lifeL - x$lifeR) + g("v_prob") * (th_p * x$probL - x$probR))
    v2 <- v1
    z <- plogis(g("z_beta[1]") + g("z_beta[2]") * def)
  } else {
    vd <- if ("v_beta[4]" %in% names(p)) g("v_beta[4]") * def else 0
    life <- g("v_beta[2]") * lifeLR; prob <- g("v_beta[3]") * probLR
    v2 <- g("v_beta[1]") + life + prob + vd
    v1 <- v2
    if (model == "tddm_life_later_stan") { v1 <- v2 - life; ts <- rep(abs(g("s")), n) }
    if (model == "tddm_prob_later_stan") { v1 <- v2 - prob; ts <- rep(abs(g("s")), n) }
    z <- if ("z_raw" %in% names(p)) rep(plogis(g("z_raw")), n) else plogis(g("z_beta[1]") + g("z_beta[2]") * def)
  }
  list(v1 = v1, v2 = v2, ts = ts, z = z, a = g("a"), t = g("t"))
}

# Euler simulation of a diffusion between 0 and a with unit noise, start z * a,
# drift v1 before decision time ts and v2 afterwards. Vectorised over trials.
# Returns response time (decision time + t0; NA if no boundary is reached
# within tmax seconds of decision time) and response (1 = upper = left).
sim_ddm <- function(v1, v2, ts, z, a, t0, dt = 0.002, tmax = 30) {
  n <- length(v1)
  a <- rep_len(a, n); t0 <- rep_len(t0, n)   # scalars, or one value per trial
  x <- z * a; rt <- rep(NA_real_, n); resp <- rep(NA_integer_, n)
  act <- seq_len(n); k <- 0; sdt <- sqrt(dt)
  while (length(act) > 0 && k * dt < tmax) {
    v <- ifelse(k * dt < ts[act], v1[act], v2[act])
    x[act] <- x[act] + v * dt + sdt * rnorm(length(act))
    k <- k + 1
    up <- x[act] >= a[act]; lo <- x[act] <= 0
    done <- up | lo
    if (any(done)) {
      rt[act[done]] <- k * dt + t0[act[done]]
      resp[act[done]] <- as.integer(up[done])
      act <- act[!done]
    }
  }
  list(rt = rt, resp = resp)
}

# Initial values. Stan's default (uniform on -2..2 on the unconstrained scale)
# can start a drift weight per percentage point near 2, that is a drift of
# about 100, where the Wiener density underflows; chains then spend warm-up
# recovering or fail to start. These starts are near the prior centre with a
# little jitter per chain. They do not change the model or the posterior.
ddm_inits <- function(model, data, chains, seed) {
  set.seed(seed)
  nv <- c(static_DDM_null_stan = 3, static_DDM_vonly_stan = 4, static_DDM_zonly_stan = 3, static_DDM_full_stan = 4,
          tddm_life_later_stan = 4, tddm_prob_later_stan = 4)
  j <- function(k = 1) runif(k, -0.05, 0.05)
  lapply(seq_len(chains), function(ch) {
    out <- list(a = 2 + j(), t = data$rt_min * (0.5 + j()))
    if (grepl("^addm_", model)) {
      out <- c(out, list(v0 = j() / 10, v_life = j() / 10, v_prob = j() / 10, v_default = j() / 10, z_beta = j(2) / 10))
      if (model == "addm_1theta_stan_full") out$theta <- 0.5 + j()
      else { out$theta_life <- 0.5 + j(); out$theta_prob <- 0.5 + j() }
    } else {
      out$v_beta <- j(nv[[model]]) / 10
      if (model %in% c("static_DDM_null_stan", "static_DDM_vonly_stan")) out$z_raw <- j() / 10 else out$z_beta <- j(2) / 10
      if (grepl("^tddm_", model)) out$s <- 0.5 + j()
    }
    out
  })
}

# One participant-level fit. task is a list with fields file (cache .rds),
# data (Stan data list), seed, and id (a list of labels stored with the fit).
# The cache keeps posterior means and other summaries, WAIC and LOO, sampler
# diagnostics and ndraws posterior draws of the parameters (for posterior
# predictive checks). The full fit object is not kept.
fit_one <- function(task, mod, chains, iter, warmup, ndraws) {
  t0 <- Sys.time()
  fit <- rstan::sampling(mod, data = task$data, chains = chains, iter = iter, warmup = warmup,
                         seed = task$seed, refresh = 0, cores = 1,
                         init = if (is.null(task$init)) ddm_inits(task$model, task$data, chains, task$seed) else task$init,
                         pars = if (grepl("^tddm_", task$model)) c("v", "v1", "z") else c("v", "z"), include = FALSE)
  nm <- setdiff(names(fit), "lp__")
  nm <- nm[!grepl("^log_lik", nm)]
  sm <- rstan::summary(fit, pars = nm)$summary
  ll <- loo::extract_log_lik(fit, "log_lik", merge_chains = FALSE)
  w <- suppressWarnings(loo::waic(ll))
  lo <- suppressWarnings(loo::loo(ll, r_eff = loo::relative_eff(exp(ll))))
  sp <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
  dr <- as.matrix(fit, pars = nm)
  set.seed(task$seed)
  dr <- dr[sample(nrow(dr), min(ndraws, nrow(dr))), , drop = FALSE]
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  saveRDS(c(task$id, list(summary = sm, draws = dr,
                          waic = w$estimates["waic", "Estimate"], p_waic = w$estimates["p_waic", "Estimate"],
                          elpd_loo = lo$estimates["elpd_loo", "Estimate"], looic = lo$estimates["looic", "Estimate"],
                          n_bad_k = sum(lo$diagnostics$pareto_k > 0.7),
                          max_rhat = max(sm[, "Rhat"]), min_ess = min(sm[, "n_eff"]),
                          n_divergent = sum(sapply(sp, function(x) sum(x[, "divergent__"]))),
                          n_trials = task$data$N, chains = chains, iter = iter, warmup = warmup,
                          seed = task$seed, seconds = secs)), task$file)
  msg <- sprintf("%s  %s  %.0f s  max Rhat %.3f  WAIC %.1f", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), basename(task$file), secs,
                 max(sm[, "Rhat"]), w$estimates["waic", "Estimate"])
  cat(msg, "\n", file = file.path(dirname(dirname(task$file)), "progress.log"), append = TRUE)
  msg
}
