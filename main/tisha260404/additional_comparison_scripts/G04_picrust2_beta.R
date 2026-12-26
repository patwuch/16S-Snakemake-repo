#!/usr/bin/env Rscript
# Whole-profile tests on PICRUSt2 predictions for one two-group comparison (grouped
# reports, shared by tisha260404 and tisha260707). For each database (MetaCyc, EC, KO):
# Bray-Curtis between samples' relative profiles, PERMANOVA (distance ~ Group, free
# permutations) and PERMDISP (free permutations), plus the first two PCoA axes.
#
#   Rscript G04_picrust2_beta.R --in DIR --meta COMPARISON_METADATA --levels A,B --out DIR [--permutations 9999]
# DIR holds <database>/counts.tsv from 6_prep_picrust2.py. (in containers/qiime2-2025.10-amplicon-core.sif)

THIS_DIR <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]))
LOG_PREFIX <- "[groups-picrust2-beta]"
source(file.path(THIS_DIR, "tumour_common.R"))
suppressPackageStartupMessages(library(vegan))

args <- commandArgs(trailingOnly = TRUE)
IN_DIR  <- arg_val(args, "--in")
OUT_DIR <- arg_val(args, "--out")
LEVELS  <- strsplit(arg_val(args, "--levels"), ",", fixed = TRUE)[[1]]
NPERM   <- as.integer(arg_val(args, "--permutations", "9999"))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

meta <- read.delim(arg_val(args, "--meta"), row.names = 1, stringsAsFactors = FALSE)
meta$Group <- factor(meta$Group, levels = LEVELS)
stopifnot(!anyNA(meta$Group))

beta <- list(); pcoa <- list()
for (db in c("MetaCyc", "EC", "KO")) {
  x <- read.delim(file.path(IN_DIR, db, "counts.tsv"), row.names = 1, check.names = FALSE)
  missing <- setdiff(rownames(meta), rownames(x))
  if (length(missing)) stop(db, ": samples missing: ", paste(missing, collapse = ", "))
  x <- as.matrix(x[rownames(meta), , drop = FALSE])
  x <- x[, colSums(x) > 0, drop = FALSE]
  dd <- vegdist(x / rowSums(x), method = "bray")
  set.seed(42); ad <- adonis2(dd ~ Group, data = meta, permutations = NPERM, by = "terms")
  bd <- betadisper(dd, meta$Group); set.seed(42); pt <- permutest(bd, permutations = NPERM)
  beta[[db]] <- data.frame(database = db, n = nrow(meta), features = ncol(x),
                           permanova_F = ad["Group", "F"], permanova_R2 = ad["Group", "R2"], permanova_p = ad["Group", "Pr(>F)"],
                           permdisp_F = pt$tab[1, "F"], permdisp_p = pt$tab[1, "Pr(>F)"],
                          spread_1 = unname(bd$group.distances[LEVELS[1]]), spread_2 = unname(bd$group.distances[LEVELS[2]]))
  pc <- cmdscale(dd, k = 2, eig = TRUE)
  pcoa[[db]] <- data.frame(sampleid = rownames(meta), database = db, Group = meta$Group,
                           PC1 = pc$points[, 1], PC2 = pc$points[, 2],
                           PC1_pct = 100 * pc$eig[1] / sum(pc$eig[pc$eig > 0]),
                           PC2_pct = 100 * pc$eig[2] / sum(pc$eig[pc$eig > 0]))
  .say(sprintf("%-8s R2=%.3f p=%.4f  PERMDISP p=%.4f", db, ad["Group", "R2"], ad["Group", "Pr(>F)"], pt$tab[1, "Pr(>F)"]))
}
write.table(do.call(rbind, beta), file.path(OUT_DIR, "picrust2_beta.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, pcoa), file.path(OUT_DIR, "picrust2_pcoa.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
.say("wrote ", OUT_DIR)
