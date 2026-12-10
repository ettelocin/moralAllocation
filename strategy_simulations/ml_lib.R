# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# ml_lib.R: fast R evaluation of the 36 strategy models and per-participant maximum-likelihood parameters (created 2026-10-29).
# Why: the fitted JAGS parameters are posterior means of each parameter separately. For the models with a power function of life expectancy (alpha, p) and for
# the weighted models generally, p and alpha (q and beta, theta) trade off along a ridge, so the combination of marginal posterior means is NOT a parameter set that
# reproduces the fitted choice curve (checked: N.2 participant 1, log-likelihood -291 at the marginal means versus -127 in the fit summary; N.0 matches exactly).
# A simulation needs one coherent parameter set per participant, so each model is refitted by maximum likelihood within the models' own prior bounds,
# starting from the posterior means and from random points. These point estimates are used ONLY for the simulations, not for any fit statistic in the paper.
# The model equations are not re-written: the value lines of the JAGS model files are valid R once pow() and step() exist, so the text is evaluated directly.

pow <- function(a, b) a^b
step <- function(x) as.numeric(x >= 0)         # JAGS step(): 1 if x >= 0

read_model <- function(m, dir = MODEL_DIR) {
  txt <- readLines(file.path(dir, paste0("kidney_decisions_IND_", m, ".txt")), warn = FALSE)
  txt <- sub("#.*$", "", txt)
  pr <- txt[grepl("~[[:space:]]*dunif", txt)]
  nm <- sub("^[[:space:]]*([A-Za-z]+)\\[j\\].*$", "\\1", pr)
  lo <- as.numeric(sub("^.*dunif\\(([^,]+),.*$", "\\1", pr)); hi <- as.numeric(sub("^.*dunif\\([^,]+,([^)]+)\\).*$", "\\1", pr))
  ln <- txt[grepl("<-", txt)]
  ln <- gsub("\\[i,j\\]", "", ln); ln <- gsub("\\[j\\]", "", ln)
  list(name = m, pars = nm, lo = lo, hi = hi, exprs = lapply(ln, function(l) parse(text = l)[[1]]))
}

# s: list(Ava, Avb, Bva, Bvb, pre_A, pre_B) of equal-length vectors; par: named numeric vector. Returns P(choose A).
model_p <- function(mod, par, s) {
  env <- list2env(c(as.list(par), list(choiceAva = s$Ava, choiceAvb = s$Avb, choiceBva = s$Bva, choiceBvb = s$Bvb, pApreSlct = s$pre_A, pBpreSlct = s$pre_B)), parent = globalenv())
  for (e in mod$exprs) eval(e, env)
  env$binval
}

neg_ll <- function(mod, par, s, y) {
  b <- suppressWarnings(model_p(mod, par, s))
  if (any(!is.finite(b))) return(1e10)
  b <- pmin(pmax(b, 1e-12), 1 - 1e-12)
  -sum(y * log(b) + (1 - y) * log(1 - b))
}

# maximum-likelihood fit of one participant: optimisation in unit-scaled coordinates u (x = lo + u * (hi - lo), u clamped to [0, 1]),
# Nelder-Mead from the supplied start (posterior means) and n_start random starts; returns the best parameters and the log-likelihood
ml_fit <- function(mod, s, y, start = NULL, n_start = 12) {
  k <- length(mod$pars); rng <- mod$hi - mod$lo
  toX <- function(u) { u <- pmin(pmax(u, 0), 1); x <- mod$lo + u * rng; names(x) <- mod$pars; x }
  f <- function(u) neg_ll(mod, toX(u), s, y)
  starts <- replicate(n_start, runif(k), simplify = FALSE)
  if (!is.null(start)) starts <- c(list(pmin(pmax((start[mod$pars] - mod$lo) / rng, 0), 1)), starts)
  best <- NULL
  for (u0 in starts) {
    o <- optim(u0, f, method = "Nelder-Mead", control = list(maxit = 800 * k, reltol = 1e-9, parscale = rep(0.2, k)))
    o <- optim(o$par, f, method = "Nelder-Mead", control = list(maxit = 800 * k, reltol = 1e-10, parscale = rep(0.05, k)))   # restart from the optimum
    if (is.null(best) || o$value < best$value) best <- o
  }
  list(par = toX(best$par), ll = -best$value)
}

# all trials of the included participants, with the stimulus coding of the fit script (see 04_trial_predictions.R)
load_trials <- function() {
  raw <- "rawData/"
  P0 <- read.csv(file.path(AN_DIR, "paper_cache/participants.csv"))
  tr <- list(); sn <- 0
  for (cn in c("blame", "praise")) {
    fs <- list.files(paste0(raw, c(blame = "Raw_Data_Blame", praise = "Raw_Data_Praise")[cn]), pattern = "_WRKdata[.]csv$", full.names = TRUE)
    for (f in fs) {
      sn <- sn + 1
      T <- read.delim(f, strip.white = TRUE, check.names = FALSE); nm <- names(T); nm[duplicated(nm)] <- paste0(nm[duplicated(nm)], ".B"); names(T) <- nm
      r <- function(x) { x <- if (cn == "blame") 1 - x else x; pmin(pmax(x, 0.005), 0.995) }
      tr[[sn]] <- data.frame(SubjectNumber = sn, Condition = cn, Ava = T$PsnA_V1, Avb = r(T$PsnA_V2), Bva = T$PsnB_V1, Bvb = r(T$PsnB_V2),
                             pre_A = T$PsnA_preSelected, pre_B = T$PsnB_preSelected, choseA = as.numeric(T$Who == T$PsnA_loct))
    }
  }
  trials <- do.call(rbind, tr)
  trials[trials$SubjectNumber %in% P0$SubjectNumber[P0$included == 1], ]
}

# n x S matrix of P(choose A): par is a data frame with one row per participant (columns = model parameters); stim as in model_p (vectors shared by all participants)
eval_R <- function(m, par, stim) {
  mod <- read_model(m)
  sapply(seq_len(nrow(par)), function(i) model_p(mod, unlist(par[i, mod$pars]), stim))
}
