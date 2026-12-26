#!/usr/bin/env Rscript
# Community-level tests of PICRUSt2's predicted profiles, one per level (MetaCyc pathways, KO,
# EC), for the report's five comparisons (comparisons.tsv): Bray-Curtis distances between
# samples' relative profiles; PERMANOVA and PERMDISP on each pair's 16 mice (distance ~ Group),
# and for the interaction the Diet:Radiation term of distance ~ Diet * Radiation on all 32 mice
# with PERMDISP's interaction from the factorial ANOVA on distances to each group's centroid
# (permuted). 9,999 permutations, seed 42. Raw p only: one test per level x comparison, as before.
#
# Until 2026-11-24 this tested the factorial terms (diet, radiation, interaction) instead of
# the four pairs.
#
# Writes tables/PICRUSt2_permanova.tsv.
#
# Usage, in containers/ancombc2-env.sif (vegan):
#   Rscript picrust2_permanova.R

suppressPackageStartupMessages(library(vegan))
THIS_DIR <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]))
OUT_DIR  <- file.path(dirname(THIS_DIR), "comparison-Diet-x-Radiation-factorial")
PIC      <- file.path(OUT_DIR, "picrust2", "pipeline")
NPERM <- 9999L
FILES <- c(MetaCyc = "pathways_out/path_abun_unstrat.tsv.gz",
           KO = "KO_metagenome_out/pred_metagenome_unstrat.tsv.gz",
           EC = "EC_metagenome_out/pred_metagenome_unstrat.tsv.gz")

meta <- read.delim(file.path(OUT_DIR, "metadata_factorial.tsv"), row.names = 1, check.names = FALSE,
                   stringsAsFactors = FALSE, quote = "", comment.char = "", na.strings = character(0))
CMP <- read.delim(file.path(THIS_DIR, "comparisons.tsv"), stringsAsFactors = FALSE, na.strings = "")
PAIRS <- CMP[CMP$key != "interaction", ]
INTERACTION <- CMP$label[CMP$key == "interaction"]
m <- data.frame(Group = factor(meta$Group, c("Control", "IR", "SCFAs", "SCFAs+IR")),
                Diet = factor(meta$Diet, c("Control", "SCFAs")), Radiation = factor(meta$Radiation, c("None", "IR")),
                row.names = rownames(meta))
type2_F <- function(z) {
  a <- anova(lm(z ~ Diet * Radiation, data = m)); a["Diet:Radiation", "F value"]
}
out <- do.call(rbind, lapply(names(FILES), function(lv) {
  ab <- as.matrix(read.delim(gzfile(file.path(PIC, FILES[[lv]])), row.names = 1, check.names = FALSE)[, rownames(meta)])
  dm <- as.matrix(vegdist(t(sweep(ab, 2, colSums(ab), "/")), method = "bray"))
  rows <- lapply(seq_len(nrow(PAIRS)), function(k) {
    s <- rownames(m)[m$Group %in% c(PAIRS$ref[k], PAIRS$treat[k])]
    g <- droplevels(relevel(m[s, "Group"], PAIRS$ref[k])); d <- as.dist(dm[s, s])
    set.seed(42); ap <- adonis2(d ~ g, permutations = NPERM)
    bd <- betadisper(d, g); set.seed(42); pt <- permutest(bd, permutations = NPERM)
    data.frame(level = lv, n_features = nrow(ab), analysis = c("permanova_bray_curtis", "permdisp_bray_curtis"),
               term = PAIRS$label[k], statistic = c(ap["Model", "F"], pt$tab[1, "F"]),
               effect = c(ap["Model", "R2"], unname(bd$group.distances[PAIRS$treat[k]] - bd$group.distances[PAIRS$ref[k]])),
               p = c(ap["Model", "Pr(>F)"], pt$tab[1, "Pr(>F)"]))
  })
  d <- as.dist(dm)
  set.seed(42); a1 <- adonis2(d ~ Diet * Radiation, data = m, permutations = NPERM, by = "terms")
  z <- unname(betadisper(d, m$Group)$distances)
  obs <- type2_F(z); set.seed(42); perm <- replicate(NPERM, type2_F(sample(z)))
  rows[[length(rows) + 1L]] <- data.frame(level = lv, n_features = nrow(ab),
    analysis = c("permanova_bray_curtis", "permdisp_bray_curtis"), term = INTERACTION,
    statistic = c(a1["Diet:Radiation", "F"], obs), effect = c(a1["Diet:Radiation", "R2"], NA),
    p = c(a1["Diet:Radiation", "Pr(>F)"], (sum(perm >= obs) + 1) / (NPERM + 1)))
  do.call(rbind, rows)
}))
write.table(out, file.path(OUT_DIR, "tables", "PICRUSt2_permanova.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(out, row.names = FALSE)
