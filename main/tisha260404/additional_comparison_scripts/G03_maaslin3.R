#!/usr/bin/env Rscript
# MaAsLin3 1.5.7 for one two-group comparison (grouped reports, shared by tisha260404
# and tisha260707): ~ Group, nothing else. TSS + log2; median comparison off.
#   abundance  - log2 share over the samples carrying the feature
#   prevalence - presence/absence over all samples (logistic, augmented)
# An abundance coefficient counts only if the feature is present in at least
# --min-samples samples of each group; otherwise it is marked not identifiable.
# BH within each model over the fitted features. No leave-one-out or other checks.
#
#   Rscript G03_maaslin3.R --in DIR --counts FILE --key FILE --meta COMPARISON_METADATA
#     --levels A,B --out PREFIX [--min-samples 2]
# Writes PREFIX_rows.tsv and PREFIX_summary.tsv. (in containers/maaslin3-env.sif)

THIS_DIR <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]))
LOG_PREFIX <- "[groups-maaslin3]"
source(file.path(THIS_DIR, "tumour_common.R"))
suppressPackageStartupMessages(library(maaslin3))
stopifnot(packageVersion("maaslin3") == "1.5.7")

args <- commandArgs(trailingOnly = TRUE)
IN_DIR <- arg_val(args, "--in")
LEVELS <- strsplit(arg_val(args, "--levels"), ",", fixed = TRUE)[[1]]
OUT    <- arg_val(args, "--out")
MIN_SAMPLES <- as.integer(arg_val(args, "--min-samples", "2"))
ALPHA <- 0.05
TERM  <- paste0("Group", LEVELS[2])
INDUCED <- "^Prevalence association possibly induced"

counts <- read.delim(file.path(IN_DIR, arg_val(args, "--counts")), row.names = 1, check.names = FALSE)
meta <- read.delim(arg_val(args, "--meta"), row.names = 1, stringsAsFactors = FALSE)[, "Group", drop = FALSE]
missing <- setdiff(rownames(meta), rownames(counts))
if (length(missing)) stop("samples missing from the counts: ", paste(missing, collapse = ", "))
counts <- counts[rownames(meta), , drop = FALSE]
meta$Group <- factor(meta$Group, levels = LEVELS)
stopifnot(!anyNA(meta$Group))
counts <- counts[, colSums(counts > 0) >= MIN_SAMPLES, drop = FALSE]
.say(sprintf("%s: ~ Group (%s), %d features x %d samples", basename(OUT),
             paste(sprintf("%s %d", LEVELS, table(meta$Group)), collapse = " vs "), ncol(counts), nrow(counts)))

set.seed(1)
tmp <- tempfile("maaslin3_")
r <- maaslin3(input_data = counts, input_metadata = meta, output = tmp, formula = "~ Group",
              min_prevalence = 0, normalization = "TSS", transform = "LOG",
              median_comparison_abundance = FALSE, median_comparison_prevalence = FALSE,
              augment = TRUE, warn_prevalence = TRUE, cores = 1,
              plot_summary_plot = FALSE, plot_associations = FALSE, save_models = FALSE, verbosity = "ERROR")
unlink(tmp, recursive = TRUE)

res <- do.call(rbind, lapply(c("abundance", "prevalence"), function(model) {
  x <- r[[paste0("fit_data_", model)]]$results
  x <- x[x$name == TERM, ]
  if (nrow(x) == 0) stop("term ", TERM, " not in the ", model, " fit")
  data.frame(model = model, feature = x$feature, coef = x$coef, stderr = x$stderr,
             p = x$pval_individual, error = x$error, N_not_zero = x$N_not_zero, stringsAsFactors = FALSE)
}))
carriers <- sapply(LEVELS, function(l) colSums(counts[meta$Group == l, , drop = FALSE] > 0))
res[[paste0("carriers_", LEVELS[1])]] <- carriers[res$feature, 1]
res[[paste0("carriers_", LEVELS[2])]] <- carriers[res$feature, 2]
ab <- res$model == "abundance" & !is.na(res$p)
few <- ab & (carriers[res$feature, 1] < MIN_SAMPLES | carriers[res$feature, 2] < MIN_SAMPLES)
res$error[few] <- "absent from a group: coefficient not identifiable"
fitted <- !is.na(res$p) & (is.na(res$error) | grepl(INDUCED, res$error))
res$p[!fitted] <- NA
res$q <- ave(res$p, res$model, FUN = function(p) p.adjust(p, "BH"))
res$call <- !is.na(res$q) & res$q < ALPHA
res$error <- gsub("\\s*[\r\n]+\\s*", " ", res$error)
key <- read.delim(file.path(IN_DIR, arg_val(args, "--key")), stringsAsFactors = FALSE, quote = "")
res$taxon <- key$taxon[match(res$feature, key$feature)]
stopifnot(!anyNA(res$taxon))
res <- res[order(res$model, res$p, na.last = TRUE), ]
write.table(res, paste0(OUT, "_rows.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

summ <- do.call(rbind, lapply(c("abundance", "prevalence"), function(model) {
  x <- res[res$model == model, ]
  f <- !is.na(x$p)
  data.frame(model = model, samples = nrow(meta), fitted = sum(f), calls = sum(x$call),
             up = sum(x$call & x$coef > 0), down = sum(x$call & x$coef < 0),
             raw_p_below_05 = sum(f & x$p < 0.05), expected_by_chance = round(0.05 * sum(f), 1),
             min_q = if (any(f)) min(x$q[f]) else NA_real_, median_coef = if (any(f)) median(x$coef[f]) else NA_real_)
}))
write.table(summ, paste0(OUT, "_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
options(width = 200)
print(summ, digits = 3, right = FALSE)
