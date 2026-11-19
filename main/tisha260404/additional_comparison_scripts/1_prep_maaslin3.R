#!/usr/bin/env Rscript
# MaAsLin3 inputs for the tumour-volume analysis: the Greengenes2 species
# collapse of the study BIOM, as plain TSVs (maaslin3-env has no BIOM reader).
#   counts_Greengenes2.tsv   samples x features, raw counts
#   metadata.tsv             Treatment, Cage, TumourGroup, log10_reads,
#                            log10_volume (when the input has TumourVolume)
#   feature_key.tsv          feature id -> Greengenes2 lineage
# Shared by tisha260404 and tisha260707; every path is an argument.
#
#   Rscript 1_prep_maaslin3.R --biom B --taxonomy T --meta M --out DIR
# (in containers/qiime2-2025.10-amplicon-core.sif)

THIS_DIR <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]))
LOG_PREFIX <- "[tumour-prep]"
source(file.path(THIS_DIR, "tumour_common.R"))
suppressPackageStartupMessages(library(biomformat))

args <- commandArgs(trailingOnly = TRUE)
out_dir <- arg_val(args, "--out")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

otu  <- read_biom_auto(arg_val(args, "--biom"))
meta <- read.delim(arg_val(args, "--meta"), row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
missing <- setdiff(rownames(meta), colnames(otu))
if (length(missing)) stop("metadata samples missing from the BIOM: ", paste(missing, collapse = ", "))
otu <- otu[, rownames(meta), drop = FALSE]

# Full ASV library depth, before the collapse drops unannotated reads.
meta$log10_reads <- log10(colSums(otu))

tax_map <- read_taxonomy_map(arg_val(args, "--taxonomy"))
counts  <- collapse_to_level(otu[rowSums(otu) > 0, , drop = FALSE], tax_map, COLLAPSE_LEVEL)

# Lineages carry ";" and spaces that R rewrites in column names.
ids <- sprintf("F%03d", seq_len(nrow(counts)))
write.table(data.frame(feature = ids, taxon = rownames(counts)),
            file.path(out_dir, "feature_key.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
tab <- t(counts); colnames(tab) <- ids
write.table(data.frame(sample = rownames(tab), tab, check.names = FALSE),
            file.path(out_dir, "counts_Greengenes2.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
keep_cols <- intersect(c("Treatment", "Cage", "TumourGroup", "log10_reads"), names(meta))
# Tumour volume (mm3), right-skewed: fitted on the log scale.
if ("TumourVolume" %in% names(meta)) {
  stopifnot(!anyNA(meta$TumourVolume), all(meta$TumourVolume > 0))
  meta$log10_volume <- log10(meta$TumourVolume)
  keep_cols <- c(keep_cols, "log10_volume")
}
write.table(data.frame(sample = rownames(meta), meta[, keep_cols]),
            file.path(out_dir, "metadata.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
.say(sprintf("wrote %d samples x %d features to %s", ncol(counts), nrow(counts), out_dir))
