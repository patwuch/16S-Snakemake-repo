#!/usr/bin/env Rscript
# Alpha and beta diversity for reza250909 under the Diet x Radiation factorial.
# Greengenes2 only: Silva138's phylogenetic metrics are not used.
#
# Ported from tisha251224/additional_comparison_scripts/run_diversity_factorial.R.
# Since 2026-11-24 every test is one of the report's five comparisons
# (comparisons.tsv): four pairs "<ref> vs <treat>", treated group positive, and the
# Diet x Radiation interaction.
#   alpha      one linear model per metric on all 32 mice, value ~ Group; each pair is
#              the coefficient Group<treat> with <ref> as reference (t test), so every
#              pair uses all mice for the residual. The interaction is the Diet:Radiation
#              coefficient of value ~ Diet * Radiation (the same saturated model).
#   PERMANOVA  each pair on its own 16 mice, distance ~ Group, free permutations
#              (PERMANOVA has no coefficient to read); the interaction is the
#              Diet:Radiation term of distance ~ Diet * Radiation on all 32 mice.
#   PERMDISP   each pair's two groups (betadisper + permutest); the interaction is the
#              Diet:Radiation term of the factorial ANOVA on distances to each cell's
#              centroid, tested by permuting those distances.
# BH across metrics within each analysis x comparison.
#
# Usage (from anywhere):
#   apptainer exec --bind /srv/projects/16S-Snakemake-repo:/srv/projects/16S-Snakemake-repo \
#     /srv/projects/16S-Snakemake-repo/containers/qiime2-2025.10-amplicon-core.sif \
#     Rscript run_diversity_factorial.R [--permutations 9999]

suppressPackageStartupMessages({ library(vegan) })

DIET_LEVELS      <- c("Control", "SCFAs")
RADIATION_LEVELS <- c("None", "IR")
TERMS <- c("Diet", "Radiation", "Diet:Radiation")
GROUPS <- c("Control", "IR", "SCFAs", "SCFAs+IR")
COMPARISONS <- read.delim(file.path(dirname(normalizePath(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE))[1])), "comparisons.tsv"), stringsAsFactors = FALSE, na.strings = "")
PAIRS <- COMPARISONS[COMPARISONS$key != "interaction", ]
INTERACTION <- COMPARISONS$label[COMPARISONS$key == "interaction"]

THIS_DIR  <- dirname(normalizePath(sub("^--file=", "",
              grep("^--file=", commandArgs(FALSE), value = TRUE))[1]))
STUDY_DIR <- dirname(THIS_DIR)
CORE      <- file.path(STUDY_DIR, "qiime2_artifacts", "core-metrics-results")
OUT_DIR   <- file.path(STUDY_DIR, "comparison-Diet-x-Radiation-factorial")
TAB_DIR   <- file.path(OUT_DIR, "tables")
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)

args <- commandArgs(trailingOnly = TRUE)
arg_val <- function(flag, default = NULL) {
  i <- match(flag, args); if (is.na(i) || i == length(args)) default else args[i + 1L]
}
NPERM <- as.integer(arg_val("--permutations", "9999"))

# Shannon, Simpson, evenness, Chao1, Jaccard and Bray-Curtis come from the
# database-agnostic ASV table (rules/diversity.smk feeds them
# table-analysis-rarefied.qza, rarefied to 12,277 here); Faith PD and UniFrac
# read the Greengenes2 table and tree, rarefied to 7,557.
alpha_metrics <- data.frame(
  metric = c("shannon", "simpson", "evenness", "chao1", "faith_pd"),
  db     = c("any", "any", "any", "any", "Greengenes2"),
  file   = c("shannon-vector.qza", "simpson-vector.qza", "evenness-vector.qza",
             "chao1-vector.qza", "Greengenes2-faith-pd-vector.qza"))
beta_metrics <- data.frame(
  metric = c("jaccard", "bray_curtis", "unweighted_unifrac", "weighted_unifrac"),
  db     = c("any", "any", "Greengenes2", "Greengenes2"),
  file   = c("jaccard-distance-matrix.qza", "bray-curtis-distance-matrix.qza",
             "Greengenes2-unweighted-unifrac-distance-matrix.qza",
             "Greengenes2-weighted-unifrac-distance-matrix.qza"))

export_qza <- function(qza, want) {
  tmp <- file.path(tempdir(), basename(tools::file_path_sans_ext(qza)))
  dir.create(tmp, recursive = TRUE, showWarnings = FALSE)
  ok <- system2("qiime", c("tools", "export", "--input-path", shQuote(qza),
                           "--output-path", shQuote(tmp)), stdout = FALSE, stderr = FALSE)
  f <- file.path(tmp, want)
  if (ok != 0 || !file.exists(f)) stop("export failed for ", qza)
  f
}

# Type II F table for a univariate response: rows Diet, Radiation, Diet:Radiation.
type2_lm <- function(y, d) {
  d$y <- y
  a1 <- anova(lm(y ~ Diet * Radiation, data = d))   # Radiation | Diet
  a2 <- anova(lm(y ~ Radiation * Diet, data = d))   # Diet | Radiation
  rbind(Diet = a2["Diet", ], Radiation = a1["Radiation", ], "Diet:Radiation" = a1["Diet:Radiation", ])
}

# ---------- metadata ----------
meta <- read.delim(file.path(OUT_DIR, "metadata_factorial.tsv"), header = TRUE, row.names = 1,
                   sep = "\t", check.names = FALSE, stringsAsFactors = FALSE,
                   quote = "", comment.char = "")
meta$Diet      <- factor(meta$Diet, levels = DIET_LEVELS)
meta$Radiation <- factor(meta$Radiation, levels = RADIATION_LEVELS)
meta$Group     <- factor(meta$Group, levels = GROUPS)
if (anyNA(meta$Diet) || anyNA(meta$Radiation) || anyNA(meta$Group)) stop("Diet/Radiation outside declared levels.")
message("[diversity] ", nrow(meta), " samples; design:")
print(table(meta$Diet, meta$Radiation))

results <- list(); alpha_long <- list(); disper_long <- list()
row_of <- function(...) data.frame(..., stringsAsFactors = FALSE)
check_n <- function(common, what)
  if (length(common) != nrow(meta)) message("[", what, "] WARNING: ", nrow(meta) - length(common),
                                            " sample(s) absent from the artifact")

# ---------- alpha ----------
for (i in seq_len(nrow(alpha_metrics))) {
  m <- alpha_metrics[i, ]
  tab <- read.delim(export_qza(file.path(CORE, m$file), "alpha-diversity.tsv"), row.names = 1, check.names = FALSE)
  common <- intersect(rownames(meta), rownames(tab)); check_n(common, m$metric)
  d <- meta[common, ]; d$value <- tab[common, 1]
  alpha_long[[i]] <- row_of(sampleid = rownames(d), metric = m$metric, db = m$db,
                            Diet = as.character(d$Diet), Radiation = as.character(d$Radiation), value = d$value)
  # Weak at n = 32; flags, not gates.
  fit <- lm(value ~ Diet * Radiation, data = d)
  shapiro_p  <- tryCatch(shapiro.test(residuals(fit))$p.value, error = function(e) NA_real_)
  levene_p   <- tryCatch({ z <- abs(residuals(fit)); anova(lm(z ~ interaction(d$Diet, d$Radiation)))[1, "Pr(>F)"] },
                         error = function(e) NA_real_)
  # effect = treated minus reference (pairs), or the interaction coefficient.
  coefs <- lapply(seq_len(nrow(PAIRS)), function(k) {
    dd <- d; dd$Group <- relevel(dd$Group, PAIRS$ref[k])
    summary(lm(value ~ Group, data = dd))$coefficients[paste0("Group", PAIRS$treat[k]), ]
  })
  coefs[[length(coefs) + 1L]] <- summary(fit)$coefficients["DietSCFAs:RadiationIR", ]
  for (k in seq_along(coefs))
    results[[length(results) + 1L]] <- row_of(analysis = "alpha", metric = m$metric, db = m$db,
      term = c(PAIRS$label, INTERACTION)[k], n = nrow(d), statistic = coefs[[k]][["t value"]],
      effect = coefs[[k]][["Estimate"]], p_raw = coefs[[k]][["Pr(>|t|)"]],
      resid_normal_p = shapiro_p, var_homog_p = levene_p)
  message(sprintf("[alpha] %-9s n=%d  %s", m$metric, nrow(d),
                  paste(sprintf("%s p=%.4f", c(PAIRS$label, INTERACTION), sapply(coefs, `[[`, "Pr(>|t|)")), collapse = "  ")))
}

# ---------- beta ----------
for (i in seq_len(nrow(beta_metrics))) {
  m <- beta_metrics[i, ]
  dm <- as.matrix(read.delim(export_qza(file.path(CORE, m$file), "distance-matrix.tsv"), row.names = 1, check.names = FALSE))
  common <- intersect(rownames(meta), rownames(dm)); check_n(common, m$metric)
  d <- meta[common, ]
  dist_sub <- as.dist(dm[common, common])

  # Pairs: each on its own 16 mice. effect = R2 (PERMANOVA); PERMDISP effect =
  # treated minus reference mean distance to centroid.
  for (k in seq_len(nrow(PAIRS))) {
    s <- rownames(d)[d$Group %in% c(PAIRS$ref[k], PAIRS$treat[k])]
    dp <- d[s, ]; dp$Group <- droplevels(relevel(dp$Group, PAIRS$ref[k]))
    ds <- as.dist(dm[s, s])
    set.seed(42); ap <- adonis2(ds ~ Group, data = dp, permutations = NPERM)
    results[[length(results) + 1L]] <- row_of(analysis = "beta_permanova", metric = m$metric, db = m$db,
      term = PAIRS$label[k], n = length(s), statistic = ap["Model", "F"], effect = ap["Model", "R2"],
      p_raw = ap["Model", "Pr(>F)"], resid_normal_p = NA_real_, var_homog_p = NA_real_)
    bd <- betadisper(ds, dp$Group)
    set.seed(42); pt <- permutest(bd, permutations = NPERM)
    results[[length(results) + 1L]] <- row_of(analysis = "beta_dispersion", metric = m$metric, db = m$db,
      term = PAIRS$label[k], n = length(s), statistic = pt$tab[1, "F"],
      effect = unname(bd$group.distances[PAIRS$treat[k]] - bd$group.distances[PAIRS$ref[k]]),
      p_raw = pt$tab[1, "Pr(>F)"], resid_normal_p = NA_real_, var_homog_p = NA_real_)
    disper_long[[length(disper_long) + 1L]] <- row_of(sampleid = names(bd$distances), metric = m$metric,
      db = m$db, grouping = PAIRS$label[k], group = as.character(dp$Group), distance = unname(bd$distances))
  }
  # Interaction: the Diet:Radiation term of the full model (last term, so its sum of
  # squares is the same in either term order).
  set.seed(42); ad1 <- adonis2(dist_sub ~ Diet * Radiation, data = d, permutations = NPERM, by = "terms")
  results[[length(results) + 1L]] <- row_of(analysis = "beta_permanova", metric = m$metric, db = m$db,
    term = INTERACTION, n = length(common), statistic = ad1["Diet:Radiation", "F"], effect = ad1["Diet:Radiation", "R2"],
    p_raw = ad1["Diet:Radiation", "Pr(>F)"], resid_normal_p = NA_real_, var_homog_p = NA_real_)
  bd <- betadisper(dist_sub, droplevels(d$Group))
  z_cell <- unname(bd$distances)
  disper_long[[length(disper_long) + 1L]] <- row_of(sampleid = names(bd$distances), metric = m$metric,
    db = m$db, grouping = "Cell", group = as.character(d$Group), distance = z_cell)
  # Split the Cell dispersion by term: PERMDISP is an ANOVA on
  # distance-to-centroid, so fit the factorial (Type II) on the Cell distances
  # and test each term by permuting distances across samples.
  zF <- function(z) type2_lm(z, d)[TERMS, "F value"]
  obs <- zF(z_cell)
  set.seed(42); perm <- replicate(NPERM, zF(sample(z_cell)))
  zp <- (rowSums(perm >= obs) + 1) / (NPERM + 1)
  results[[length(results) + 1L]] <- row_of(analysis = "beta_dispersion", metric = m$metric,
    db = m$db, term = INTERACTION, n = length(common), statistic = obs[3], effect = NA_real_,
    p_raw = zp[3], resid_normal_p = NA_real_, var_homog_p = NA_real_)
  pr <- do.call(rbind, tail(results, 2 * nrow(PAIRS) + 2))
  pm <- pr[pr$analysis == "beta_permanova", ]
  message(sprintf("[beta]  %-18s %s", m$metric, paste(sprintf("%s p=%.4f (R2=%.3f)", pm$term, pm$p_raw, pm$effect), collapse = "  ")))
}

res <- do.call(rbind, results)
# BH within each analysis x comparison family: the metrics in one family are
# alternative views of the same samples, not independent questions.
res$p_BH <- NA_real_
fam <- paste(res$analysis, res$term)
for (f in unique(fam)) { k <- fam == f & !is.na(res$p_raw); res$p_BH[k] <- p.adjust(res$p_raw[k], method = "BH") }

outfile <- file.path(TAB_DIR, "diversity_factorial.tsv")
write.table(res, outfile, sep = "\t", quote = FALSE, row.names = FALSE)
message("\n[diversity] Wrote ", outfile)
write.table(do.call(rbind, alpha_long), file.path(TAB_DIR, "diversity_alpha_values.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, disper_long), file.path(TAB_DIR, "diversity_dispersion_distances.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

message("\n[diversity] Significant after BH (q < 0.05):")
sig <- res[!is.na(res$p_BH) & res$p_BH < 0.05, ]
if (nrow(sig) == 0) message("    none") else
  for (j in seq_len(nrow(sig))) message(sprintf("    %-26s %-18s %-14s p=%.4g  q=%.4g",
    sig$analysis[j], sig$metric[j], sig$term[j], sig$p_raw[j], sig$p_BH[j]))
