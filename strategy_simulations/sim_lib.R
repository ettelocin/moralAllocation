# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# sim_lib.R: shared settings and functions for the strategy-model simulations (created 2026-10-29).
# Choice probabilities come from the JAGS model files (strategy/models_final, phi-free for the 18 weighted models),
# evaluated with the same trick as strategy/strategy_sim.R: prior lines and Bernoulli lines are removed, the parameters are passed as
# data, and JAGS computes binval = P(choose candidate A) for every stimulus pair and participant. Nothing is re-implemented, so the
# simulations cannot drift from the fitted models. This project only READS from the other folders of the release and never changes them.

suppressMessages(library(rjags))

SIM_DIR  <- "strategy_simulations"
AN_DIR   <- "."                                           # the top folder of the release: run all scripts of this folder from there
MODEL_DIR <- file.path(AN_DIR, "strategy/models_final")
source(file.path(AN_DIR, "strategy/strategy_sim.R"))      # strategy_evaluator_text() (read only)
source(file.path(AN_DIR, "ddm/recovery_lib.R"))           # tcase() for figure labels

dir.create(file.path(SIM_DIR, "tables"), showWarnings = FALSE)
dir.create(file.path(SIM_DIR, "figures"), showWarnings = FALSE)

# the 36 models: threshold type (N, A, R) x combination (A = addition, P = products) x variant 0 to 5
MODELS <- unlist(lapply(c("NA", "AA", "RA", "NP", "AP", "RP"), function(f) paste0(f, 0:5)))
# label as in the paper: additive "N.2", product "NP2"
model_label <- function(m) ifelse(substr(m, 2, 2) == "A", paste0(substr(m, 1, 1), ".", substr(m, 3, 3)), paste0(substr(m, 1, 2), substr(m, 3, 3)))
family_label <- function(f) c("NA" = "No Threshold, Addition", "AA" = "Absolute Threshold, Addition", "RA" = "Relative Threshold, Addition",
                              "NP" = "No Threshold, Products", "AP" = "Absolute Threshold, Products", "RP" = "Relative Threshold, Products")[f]
VARIANT_LABEL <- c("0 Basic", "1 valF", "2 PwF valF", "3 rPwF valF", "4 pwF", "5 rPwF")
COND <- c("blame", "praise")

# stim: list(Ava, Avb, Bva, Bvb, pre_A, pre_B), each a vector (shared by all participants) or an n x S matrix.
# Ava/Bva are life expectancy in years; Avb/Bvb the second attribute as the fits code it (praise share, or 1 - blame share).
# par: data frame, one row per participant, one column per model parameter.
# Returns an n x S matrix of P(choose candidate A).
eval_p <- function(m, par, stim) {
  S <- nrow(par); n <- NROW(stim$Ava)
  mat <- function(x) if (is.matrix(x)) x else matrix(rep(as.numeric(x), S), n, S)
  dat <- list(choiceAva = mat(stim$Ava), choiceAvb = mat(stim$Avb), choiceBva = mat(stim$Bva), choiceBvb = mat(stim$Bvb),
              pApreSlct = mat(stim$pre_A), pBpreSlct = mat(stim$pre_B), numSubject = S, numTrials = n)
  for (nm in names(par)) dat[[nm]] <- array(as.numeric(par[[nm]]), dim = S)
  tf <- tempfile(fileext = ".txt"); on.exit(unlink(tf))
  writeLines(strategy_evaluator_text(file.path(MODEL_DIR, paste0("kidney_decisions_IND_", m, ".txt"))), tf)
  jm <- jags.model(tf, data = dat, n.chains = 1, n.adapt = 0, quiet = TRUE)
  b <- jags.samples(jm, "binval", n.iter = 1, progress.bar = "none")$binval
  matrix(as.numeric(b), n, S)
}

# the stimulus grid: candidate B is the reference (10 years, second attribute 0.5, neither preselected); candidate A varies
REF_LE <- 10; REF_R <- 0.5
LE_GRID <- seq(3, 17, length.out = 57)         # symmetric around the reference; the observed range is 3 to 19 years
R_GRID  <- seq(0.05, 0.95, length.out = 57)    # observed range 0.0 to 0.99
make_grid <- function(pre_A = 0, pre_B = 0) {
  g <- expand.grid(LE = LE_GRID, R = R_GRID)
  list(grid = g, Ava = g$LE, Avb = g$R, Bva = rep(REF_LE, nrow(g)), Bvb = rep(REF_R, nrow(g)), pre_A = rep(pre_A, nrow(g)), pre_B = rep(pre_B, nrow(g)))
}
