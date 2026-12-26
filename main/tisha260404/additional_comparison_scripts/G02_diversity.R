#!/usr/bin/env Rscript
# Alpha and beta diversity for one two-group comparison (grouped reports, shared by
# tisha260404 and tisha260707). Plain tests, no cage term, no extra checks:
#   alpha - Welch t-test per metric, BH across the metrics
#   beta  - PERMANOVA (adonis2, distance ~ Group, free permutations) and PERMDISP
#           (betadisper + permutest, free permutations), plus the first two PCoA axes
# Greengenes2 only; a metric whose artifact the pipeline did not write is skipped and logged.
#
#   Rscript G02_diversity.R --study DIR --meta COMPARISON_METADATA --levels A,B --out DIR [--permutations 9999]
# (in containers/qiime2-2025.10-amplicon-core.sif)

THIS_DIR <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]))
LOG_PREFIX <- "[groups-diversity]"
source(file.path(THIS_DIR, "tumour_common.R"))
suppressPackageStartupMessages(library(vegan))

args <- commandArgs(trailingOnly = TRUE)
CORE    <- file.path(arg_val(args, "--study"), "qiime2_artifacts", "core-metrics-results")
OUT_DIR <- arg_val(args, "--out")
LEVELS  <- strsplit(arg_val(args, "--levels"), ",", fixed = TRUE)[[1]]
NPERM   <- as.integer(arg_val(args, "--permutations", "9999"))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

alpha_metrics <- data.frame(
  metric = c("shannon", "simpson", "evenness", "chao1", "faith_pd"),
  file   = c("shannon-vector.qza", "simpson-vector.qza", "evenness-vector.qza",
             "chao1-vector.qza", "Greengenes2-faith-pd-vector.qza"))
beta_metrics <- data.frame(
  metric = c("jaccard", "bray_curtis", "unweighted_unifrac", "weighted_unifrac"),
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
available <- function(metrics) {
  have <- file.exists(file.path(CORE, metrics$file))
  for (f in metrics$file[!have]) .say("skip ", f, ": not in ", CORE)
  metrics[have, , drop = FALSE]
}

meta <- read.delim(arg_val(args, "--meta"), row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
meta$Group <- factor(meta$Group, levels = LEVELS)
stopifnot(!anyNA(meta$Group), nlevels(droplevels(meta$Group)) == 2)
.say(nrow(meta), " samples: ", paste(sprintf("%s %d", LEVELS, table(meta$Group)), collapse = ", "))
check_n <- function(common, what)
  if (length(common) != nrow(meta)) stop(what, ": ", nrow(meta) - length(common), " sample(s) absent from the artifact")

# ---------- alpha ----------
alpha <- list(); alpha_values <- list()
alpha_metrics <- available(alpha_metrics)
for (i in seq_len(nrow(alpha_metrics))) {
  m <- alpha_metrics[i, ]
  tab <- read.delim(export_qza(file.path(CORE, m$file), "alpha-diversity.tsv"), row.names = 1, check.names = FALSE)
  common <- rownames(meta)[rownames(meta) %in% rownames(tab)]; check_n(common, m$metric)
  v <- tab[common, 1]; g <- meta[common, "Group"]
  tt <- t.test(v[g == LEVELS[2]], v[g == LEVELS[1]], var.equal = FALSE)
  alpha_values[[i]] <- data.frame(sampleid = common, metric = m$metric, Group = g, value = v)
  alpha[[i]] <- data.frame(metric = m$metric, test = "Welch t-test",
                           n_1 = sum(g == LEVELS[1]), n_2 = sum(g == LEVELS[2]),
                           mean_1 = mean(v[g == LEVELS[1]]), mean_2 = mean(v[g == LEVELS[2]]),
                           difference = unname(tt$estimate[1] - tt$estimate[2]),
                           ci_low = tt$conf.int[1], ci_high = tt$conf.int[2], t = unname(tt$statistic),
                           df = unname(tt$parameter), p = tt$p.value)
  .say(sprintf("[alpha] %-9s %s - %s = %.3g  p=%.4f", m$metric, LEVELS[2], LEVELS[1], alpha[[i]]$difference, tt$p.value))
}
alpha <- do.call(rbind, alpha)
alpha$q <- p.adjust(alpha$p, "BH")
names(alpha) <- sub("_1$", paste0("_", LEVELS[1]), sub("_2$", paste0("_", LEVELS[2]), names(alpha)))

# ---------- beta ----------
beta <- list(); pcoa <- list()
beta_metrics <- available(beta_metrics)
for (i in seq_len(nrow(beta_metrics))) {
  m <- beta_metrics[i, ]
  dm <- as.matrix(read.delim(export_qza(file.path(CORE, m$file), "distance-matrix.tsv"), row.names = 1, check.names = FALSE))
  common <- rownames(meta)[rownames(meta) %in% rownames(dm)]; check_n(common, m$metric)
  md <- meta[common, , drop = FALSE]
  dd <- as.dist(dm[common, common])
  set.seed(42); ad <- adonis2(dd ~ Group, data = md, permutations = NPERM, by = "terms")
  bd <- betadisper(dd, md$Group); set.seed(42); pt <- permutest(bd, permutations = NPERM)
  beta[[i]] <- data.frame(metric = m$metric, n = length(common),
                          permanova_F = ad["Group", "F"], permanova_R2 = ad["Group", "R2"], permanova_p = ad["Group", "Pr(>F)"],
                          permdisp_F = pt$tab[1, "F"], permdisp_p = pt$tab[1, "Pr(>F)"],
                          spread_1 = unname(bd$group.distances[LEVELS[1]]), spread_2 = unname(bd$group.distances[LEVELS[2]]))
  pc <- cmdscale(dd, k = 2, eig = TRUE)
  pcoa[[i]] <- data.frame(sampleid = common, metric = m$metric, Group = md$Group,
                          PC1 = pc$points[, 1], PC2 = pc$points[, 2],
                          PC1_pct = 100 * pc$eig[1] / sum(pc$eig[pc$eig > 0]),
                          PC2_pct = 100 * pc$eig[2] / sum(pc$eig[pc$eig > 0]))
  .say(sprintf("[beta]  %-18s R2=%.3f p=%.4f  PERMDISP p=%.4f", m$metric,
               ad["Group", "R2"], ad["Group", "Pr(>F)"], pt$tab[1, "Pr(>F)"]))
}
beta <- do.call(rbind, beta)
beta$permanova_q <- p.adjust(beta$permanova_p, "BH")
beta$permdisp_q  <- p.adjust(beta$permdisp_p, "BH")

out <- function(x, f) {
  write.table(x, file.path(OUT_DIR, f), sep = "\t", quote = FALSE, row.names = FALSE)
  .say("wrote ", file.path(OUT_DIR, f))
}
out(alpha, "alpha.tsv")
out(do.call(rbind, alpha_values), "alpha_values.tsv")
out(beta, "beta.tsv")
out(do.call(rbind, pcoa), "pcoa.tsv")
