# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# make_recovery_manifests.R: manifests for the remaining parameter-recovery and the model-recovery fits of the Set A DDMs (2026-10-23). Run from ddm/:  Rscript make_recovery_manifests.R
# Manifest A and B (already run): aDDM two-theta, static full DDM (20 participants x 10 datasets), tDDM 2 and 3 (10 participants x 10 datasets).
# Manifest C: parameter recovery for every other Set A model fitted to participant data: static null, v-only, z-only DDM and the one-theta aDDM (all trials), and the two odd-trial fits
#   (static full DDM and two-theta aDDM, simulated with the odd-trial design and the odd-trial estimates). 20 participants x 10 datasets.
# Manifest D1 and D2: model recovery. A dataset is simulated from the generating model's estimates (participant's own design and gaze; seed independent of the fitted model) and every rival model
#   in the family is fitted to it; WAIC then says which model "wins" (ddm/model_recovery_summary.R). Families (the comparisons the paper makes): preselection DDMs (null, v-only, z-only, full),
#   attention (static full, one-theta aDDM, two-theta aDDM), timing (static full = tDDM 1, tDDM 2, tDDM 3). 2 datasets per participant; 20 participants (10 where a tDDM is involved).
#   D1: no tDDM fit involved. D2: every row that involves a tDDM (generating or fitted).
E <- normalizePath("estimates", winslash = "/")
S20 <- "1;20;39;58;77;96;115;134;153;173;10;29;48;67;86;105;124;143;162;172"; S10 <- "1;20;39;58;77;96;115;134;153;173"
est <- function(model, odd = FALSE) file.path(E, paste0(model, if (odd) "_odd" else "", "_param_ests.csv"))
row <- function(model, subset, param_csv, gen_model = "", subjects = S20, datasets = 10) data.frame(model = model, subset = subset, param_csv = param_csv, gen_model = gen_model, subjects = subjects, datasets = datasets)
nul <- "static_DDM_null_stan"; vo <- "static_DDM_vonly_stan"; zo <- "static_DDM_zonly_stan"; fu <- "static_DDM_full_stan"; a1 <- "addm_1theta_stan_full"; a2 <- "addm_2theta_att_full_stan"
t2 <- "tddm_life_later_stan"; t3 <- "tddm_prob_later_stan"
C <- rbind(row(nul, "recovery", est(nul)), row(vo, "recovery", est(vo)), row(zo, "recovery", est(zo)), row(a1, "recovery", est(a1)),
           row(fu, "recovery_odd", est(fu, TRUE)), row(a2, "recovery_odd", est(a2, TRUE)))
mr <- function(gen, fits, subjects = S20, datasets = 2) do.call(rbind, lapply(fits, function(f) row(f, "modelrec", est(gen), gen, subjects, datasets)))
D1 <- rbind(mr(nul, c(nul, vo, zo, fu)), mr(vo, c(nul, vo, zo, fu)), mr(zo, c(nul, vo, zo, fu)), mr(fu, c(nul, vo, zo, fu, a1, a2)),
            mr(a1, c(fu, a1, a2)), mr(a2, c(fu, a1, a2)))
D2 <- rbind(mr(fu, c(t2, t3), S10), mr(t2, c(fu, t2, t3), S10), mr(t3, c(fu, t2, t3), S10))
w <- function(x, f) { write.csv(x, f, row.names = FALSE); cat(f, ":", nrow(x), "rows\n") }
w(C, "recovery_manifest_C.csv"); w(D1, "recovery_manifest_D1.csv"); w(D2, "recovery_manifest_D2.csv")
n_fits <- function(x) sum(vapply(seq_len(nrow(x)), function(i) length(strsplit(x$subjects[i], ";")[[1]]) * x$datasets[i], 0))
cat("fits: C", n_fits(C), "; D1", n_fits(D1), "; D2", n_fits(D2), "\n")
