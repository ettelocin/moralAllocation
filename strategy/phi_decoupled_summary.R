# New code: author N. Sullivan. Questions: n.sullivan@lse.ac.uk
# phi_decoupled_summary.R: does the recovered phi follow the TRUE (decoupled) phi? (2026-10-27)
# Reads model_cache/strategy_recovery_decoupled/gen_NA2_rep<k>/<setting>/NA2/*.rds (fits to data simulated with phi rescaled and p, q, r rescaled inversely; the products phi*p, phi*q, phi*r are unchanged).
# Per source participant: recovered phi = posterior mean averaged over the datasets. Tests: (1) regression of log(recovered phi / original phi) on log(multiplier): slope 1 = phi identified, slope 0 = recovered phi
# follows the original value / the products, not the new phi; (2) correlations of the recovered phi with the new and with the original phi (log scale); (3) the products are recovered as before.
# Run from the top folder of the release:  Rscript strategy/phi_decoupled_summary.R [root=<analysis>] [out=strategy/estimates_recovery_decoupled] [figdir=<folder>]
args <- commandArgs(TRUE); kv <- function(k, d) { h <- args[startsWith(args, paste0(k, "="))]; if (length(h)) sub(paste0(k, "="), "", h[1], fixed = TRUE) else d }
if (nzchar(kv("root", ""))) setwd(kv("root", ""))
out <- kv("out", file.path("strategy", "estimates_recovery_decoupled")); dir.create(out, showWarnings = FALSE, recursive = TRUE); figdir <- kv("figdir", out); dir.create(figdir, showWarnings = FALSE, recursive = TRUE)
if (file.exists("ddm/recovery_lib.R")) source("ddm/recovery_lib.R") else tcase <- function(x) x
setting <- "all_dispersed_b1000_s5000_t1"; base <- file.path("model_cache", "strategy_recovery_decoupled")
map <- read.csv("strategy/recovery_sources_decoupled/NA2_decoupling_map.csv")
fs <- list.files(base, pattern = "[.]rds$", recursive = TRUE, full.names = TRUE)
if (length(fs) == 0) stop("no decoupled recovery fits yet")
F <- do.call(rbind, lapply(fs, function(f) { x <- readRDS(f); data.frame(rep = x$sim_rep, SubjectNumber = x$SubjectNumber, phi_rec = x$mean[["phi"]], phi_sd = x$sd[["phi"]], phi_true_new = x$source[["phi"]],
  px_rec = x$prod_mean[["phi_x_p"]], qx_rec = x$prod_mean[["phi_x_q"]], rx_rec = x$prod_mean[["phi_x_r"]], px_true = x$source[["phi"]] * x$source[["p"]], qx_true = x$source[["phi"]] * x$source[["q"]], rx_true = x$source[["phi"]] * x$source[["r"]],
  rhat_dev = x$rhat_deviance) }))
write.csv(F, file.path(out, "decoupled_fits.csv"), row.names = FALSE)
P <- do.call(rbind, lapply(split(F, F$SubjectNumber), function(z) data.frame(SubjectNumber = z$SubjectNumber[1], n = nrow(z), phi_rec = mean(z$phi_rec), phi_new = z$phi_true_new[1], px_rec = mean(z$px_rec), px_true = z$px_true[1],
  qx_rec = mean(z$qx_rec), qx_true = z$qx_true[1], rx_rec = mean(z$rx_rec), rx_true = z$rx_true[1])))
P <- merge(P, map[, c("SubjectNumber", "phi_orig", "multiplier")], by = "SubjectNumber"); write.csv(P, file.path(out, "decoupled_participants.csv"), row.names = FALSE)
P$lr <- log(P$phi_rec / P$phi_orig); P$lm <- log(P$multiplier)
cat("fits:", nrow(F), "from", length(unique(F$SubjectNumber)), "source participants (datasets per participant: min", min(P$n), ")\n")
cat("multipliers used:", paste(names(table(P$multiplier)), table(P$multiplier), sep = " x", collapse = "; "), "\n")
fit <- lm(lr ~ lm, P); cs <- summary(fit)$coefficients
cat(sprintf("\n(1) log(recovered phi / original phi) on log(multiplier): slope %.3f (SE %.3f, 95%% interval %.3f to %.3f); 1 = phi identified, 0 = not\n", cs[2, 1], cs[2, 2], cs[2, 1] - 1.96 * cs[2, 2], cs[2, 1] + 1.96 * cs[2, 2]))
cat(sprintf("(2) correlation (log scale) of recovered phi with the NEW phi: %.3f; with the ORIGINAL phi: %.3f; partial regression of log recovered phi on log new phi and log original phi:\n", cor(log(P$phi_rec), log(P$phi_new)), cor(log(P$phi_rec), log(P$phi_orig))))
print(round(summary(lm(log(phi_rec) ~ log(phi_new) + log(phi_orig), P))$coefficients, 3))
pr <- sapply(c("px", "qx", "rx"), function(k) c(r = cor(P[[paste0(k, "_rec")]], P[[paste0(k, "_true")]]), slope = unname(coef(lm(P[[paste0(k, "_rec")]] ~ P[[paste0(k, "_true")]]))[2])))
cat("\n(3) identified products, recovered against true (unchanged by the decoupling):\n"); print(round(pr, 3))
res <- data.frame(slope_logratio_on_logmult = cs[2, 1], se = cs[2, 2], r_new = cor(log(P$phi_rec), log(P$phi_new)), r_orig = cor(log(P$phi_rec), log(P$phi_orig)), n_participants = nrow(P), n_fits = nrow(F))
write.csv(res, file.path(out, "decoupled_summary.csv"), row.names = FALSE)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)
  D <- rbind(data.frame(x = P$phi_new, y = P$phi_rec, panel = "Recovered Phi Against the New (Decoupled) Phi"), data.frame(x = P$phi_orig, y = P$phi_rec, panel = "Recovered Phi Against the Original Phi"))
  g <- ggplot(D, aes(x, y)) + geom_abline(colour = "#1B9E77") + geom_point(alpha = 0.8) + facet_wrap(~panel, scales = "free_x") + scale_x_log10() + scale_y_log10() +
    labs(x = "Source Phi (Log Scale)", y = "Recovered Phi (Mean Over Datasets, Log Scale)", title = tcase("Is phi recovered when its products with p, q and r are held fixed?"),
         caption = "Green line: identity. If phi were identified the points would follow the identity line in the left panel.") + theme_classic(base_size = 12)
  ggsave(file.path(figdir, "phi_decoupled_recovery.png"), g, width = 10, height = 5, dpi = 300); ggsave(file.path(figdir, "phi_decoupled_recovery.pdf"), g, width = 10, height = 5); cat("saved figure phi_decoupled_recovery\n")
}
