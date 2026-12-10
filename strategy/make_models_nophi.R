# Strategy-model code: first author S. Yin; edited by N. Sullivan. Questions: n.sullivan@lse.ac.uk
# make_models_nophi.R
# Builds strategy/models_final/: the 36 JAGS model files used for the final strategy fits.
#
#   - The 18 weighted models (N.A, A.A, R.A: free weights p, q, r on the terms of the value) are the files in strategy/models with the
#     sensitivity phi REMOVED. In those files the choice probability is 1 / (1 + exp(phi * (V_B - V_A))) and V is a weighted sum,
#     so phi and the weights are identified only through the products phi*p, phi*q, phi*r (strategy/README.txt). Here
#     the choice probability is 1 / (1 + exp(V_B - V_A)) and p, q, r are those products. The prior range of each weight is the
#     original range times the original upper bound of phi (5), so the support of the products is unchanged.
#   - The 18 product models (N.P, A.P, R.P: no weights, V = f(L) * g(R) + r * preselection) keep phi: phi is identified there
#     because it is the only scale of the product term.
#   - The 12 reference-point models (variants 3 and 5, all of N/A/R, additive and products; they have the parameter theta) are corrected (2026-10-30):
#     the earlier files wrote the weight as PR^beta / (PR^beta + theta^beta)^(1/beta), the exponent 1/beta having been copied from variants 2 and 4,
#     where the denominator is (PR^beta + (1-PR)^beta)^(1/beta). Table S2 (the intended definition) is PR^beta / (PR^beta + theta^beta), so here
#     the exponent is removed from the theta models. The fits made with the exponent are archived (strategy/archive_invbeta).
#
# Usage: Rscript make_models_nophi.R <strategy/models folder> <output folder>
a <- commandArgs(trailingOnly = TRUE)
src_dir <- a[1]; out_dir <- a[2]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
phi_max <- 5
files <- sort(list.files(src_dir, pattern = "^kidney_decisions_IND_[A-Z]{2}[0-9]\\.txt$", full.names = TRUE))
stopifnot(length(files) == 36)
fmt <- function(x) format(x, scientific = FALSE, trim = TRUE)
for (f in files) {
  name <- sub("^kidney_decisions_IND_(.*)\\.txt$", "\\1", basename(f))
  txt <- readLines(f, warn = FALSE)
  fix_theta <- function(txt) {                            # reference-point models (variants 3 and 5): drop the exponent 1/beta of the denominator
    if (!grepl("[35]$", name)) return(txt)
    pat <- "/pow[(]([(]pow[(]choice[AB]vb[[]i,j[]],beta[[]j[]][)][+]pow[(][(]?theta[[]j[]][)]?,beta[[]j[]][)][)]),1/beta[[]j[]][)]"
    stopifnot(sum(grepl(pat, txt)) == 2)
    txt <- gsub(pat, "/\\1", txt)
    stopifnot(!any(grepl("1/beta", txt)))
    c("# Reference-point model: weight PR^beta / (PR^beta + theta^beta), WITHOUT the exponent 1/beta that the earlier file had (strategy/make_models_nophi.R; Table S2 is the intended definition).", txt)
  }
  if (substr(name, 2, 2) == "P") {                       # product models: unchanged except the theta correction
    if (grepl("[35]$", name)) writeLines(fix_theta(txt), file.path(out_dir, basename(f))) else file.copy(f, file.path(out_dir, basename(f)), overwrite = TRUE)
    next
  }
  i_phi <- grep("^\\s*phi\\[j\\]\\s*~\\s*dunif\\(0,\\s*5\\)", txt)
  i_bin <- grep("exp\\(phi\\[j\\]\\*\\(Vfb\\[i,j\\]-Vfa\\[i,j\\]\\)\\)", txt)
  stopifnot(length(i_phi) == 1, length(i_bin) == 1)
  txt[i_bin] <- sub("exp\\(phi\\[j\\]\\*\\(Vfb\\[i,j\\]-Vfa\\[i,j\\]\\)\\)", "exp(Vfb[i,j]-Vfa[i,j])", txt[i_bin])
  txt <- txt[-i_phi]
  for (par in c("p", "q", "r")) {                        # weights: ranges times the original upper bound of phi
    pat <- sprintf("^(\\s*%s\\[j\\]\\s*~\\s*dunif\\()\\s*([-0-9.]+)\\s*,\\s*([-0-9.]+)\\s*\\)", par)
    i <- grep(pat, txt); stopifnot(length(i) == 1)
    m <- regmatches(txt[i], regexec(pat, txt[i]))[[1]]
    txt[i] <- sprintf("%s%s,%s)", m[2], fmt(as.numeric(m[3]) * phi_max), fmt(as.numeric(m[4]) * phi_max))
  }
  stopifnot(!any(grepl("phi", txt)))
  hdr <- c(sprintf("# Model %s WITHOUT the sensitivity phi (strategy/make_models_nophi.R, derived from strategy/models/kidney_decisions_IND_%s.txt).", name, name),
           "# The choice probability depended on phi only through phi*p, phi*q, phi*r, so phi was removed and p, q, r now stand for those products;",
           "# their prior ranges are the original ranges times 5, the original upper bound of phi.")
  writeLines(c(hdr, fix_theta(txt)), file.path(out_dir, basename(f)))
}
cat(sprintf("wrote %d files to %s\n", length(files), out_dir))
