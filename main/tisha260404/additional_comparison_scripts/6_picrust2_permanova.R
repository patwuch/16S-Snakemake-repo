#!/usr/bin/env Rscript
# Whole-profile test of PICRUSt2's predictions against tumour volume, one per
# level (MetaCyc pathways, KO, EC): PERMANOVA on Bray-Curtis distances between
# samples' relative profiles, ~ Treatment + log10_volume, marginal terms, 9,999
# permutations restricted within cage (volume varies within cage; Treatment is
# constant within cage, so it gets R2 and F only, as in 2_diversity.R). Spread as
# in 2_diversity.R: each sample's distance from its fitted position under the same
# formula, lmerTest::lmer(distance ~ Treatment + log10_volume + (1|Cage)). Also the
# first two PCoA axes and the per-sample distances (PICRUSt2_dispersion_values.tsv).
#
#   Rscript 6_picrust2_permanova.R --picrust2 DIR --meta M --out DIR --treatment-ref LEVEL
# (in containers/qiime2-2025.10-amplicon-core.sif)

THIS_DIR <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]))
LOG_PREFIX <- "[picrust2-permanova]"
source(file.path(THIS_DIR, "tumour_common.R"))
suppressPackageStartupMessages({ library(vegan); library(permute) })

args <- commandArgs(trailingOnly = TRUE)
PIC <- file.path(arg_val(args, "--picrust2"), "pipeline")
OUT <- arg_val(args, "--out")
TREAT_REF <- arg_val(args, "--treatment-ref")
NPERM <- 9999L
FILES <- c(MetaCyc = "pathways_out/path_abun_unstrat.tsv.gz",
           KO = "KO_metagenome_out/pred_metagenome_unstrat.tsv.gz",
           EC = "EC_metagenome_out/pred_metagenome_unstrat.tsv.gz")

meta <- read.delim(arg_val(args, "--meta"), row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
lv <- unique(meta$Treatment)
meta$Treatment <- factor(meta$Treatment, levels = c(intersect(TREAT_REF, lv), sort(setdiff(lv, TREAT_REF))))
meta$Cage <- factor(meta$Cage)
meta$log10_volume <- log10(meta$TumourVolume)

res <- list(); pcoa <- list(); disp <- list()
for (level in names(FILES)) {
  ab <- as.matrix(read.delim(gzfile(file.path(PIC, FILES[[level]])), row.names = 1, check.names = FALSE)[, rownames(meta)])
  d <- vegdist(t(sweep(ab, 2, colSums(ab), "/")), method = "bray")
  set.seed(42)
  ad <- adonis2(d ~ Treatment + log10_volume, data = meta, by = "margin",
                permutations = how(blocks = meta$Cage, nperm = NPERM))
  dv <- meta; dv$distance <- residual_dispersion(d, meta, "Treatment + log10_volume")
  fm <- lmerTest::lmer(distance ~ Treatment + log10_volume + (1 | Cage), data = dv)
  co <- summary(fm)$coefficients["log10_volume", ]
  disp[[level]] <- data.frame(sampleid = rownames(meta), level = level, distance = dv$distance)
  res[[level]] <- data.frame(level = level, n_features = nrow(ab),
    analysis = c("permanova", "permanova", "dispersion"), term = c("Treatment", "log10_volume", "log10_volume"),
    F = c(ad["Treatment", "F"], ad["log10_volume", "F"], NA),
    R2 = c(ad["Treatment", "R2"], ad["log10_volume", "R2"], NA),
    p = c(NA, ad["log10_volume", "Pr(>F)"], co[["Pr(>|t|)"]]),
    permutations = c(NA, "within cage", NA),
    coef = c(NA, NA, co[["Estimate"]]), se = c(NA, NA, co[["Std. Error"]]), df = c(NA, NA, co[["df"]]),
    singular = c(NA, NA, lme4::isSingular(fm)))
  pc <- cmdscale(d, k = 2, eig = TRUE)
  pos <- pc$eig[pc$eig > 0]
  pcoa[[level]] <- data.frame(sampleid = rownames(meta), level = level, PC1 = pc$points[, 1], PC2 = pc$points[, 2],
                              PC1_pct = 100 * pc$eig[1] / sum(pos), PC2_pct = 100 * pc$eig[2] / sum(pos))
  .say(sprintf("%-7s %5d features  volume R2=%.3f p=%.4f  dispersion coef=%.3g p=%.4f", level, nrow(ab),
               ad["log10_volume", "R2"], ad["log10_volume", "Pr(>F)"], co[["Estimate"]], co[["Pr(>|t|)"]]))
}
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
write.table(do.call(rbind, res), file.path(OUT, "PICRUSt2_permanova.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, pcoa), file.path(OUT, "PICRUSt2_pcoa.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, disp), file.path(OUT, "PICRUSt2_dispersion_values.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
