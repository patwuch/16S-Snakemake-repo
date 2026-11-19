#!/usr/bin/env Rscript
# MaAsLin3 1.5.7 for the tumour-volume analysis, shared by tisha260404 and
# tisha260707. TSS + log2, both models tested against zero:
#   abundance  - log2 share of reads over the samples where the feature is
#                present; median comparison off, so an effect is a change in
#                share of reads, not in absolute amount.
#   prevalence - presence/absence over all samples (logistic, augmented).
#
# An abundance coefficient counts only if the feature is present in at least
# --min-samples samples of each level its term compares. Abundance is fitted on
# present samples only; a level with no such samples makes the fit rank
# deficient and R silently drops an aliased column, changing what the
# remaining coefficients mean. The same check covers every term, a continuous
# one included: a feature whose carriers leave any fixed effect inestimable
# (e.g. all in one Treatment arm) is not fitted.
#
# Kept as fitted despite MaAsLin3's error column: the warn_prevalence flag, and
# its "<4 average observations per random effect group" advisory, which it
# writes on every prevalence row whenever cages average under 4 mice. Both are
# flagged in their own columns. Any other per-feature error leaves p NA. lme4
# refusing the cage term on a feature seen in too few mice or cages is one such
# error, counted in cage_term_failed; a whole fit failing stops the run.
#
# BH within (model, term) over fitted features. Robustness: every call is
# refitted without each sample in turn and holds only if q < ALPHA with the
# same sign in all refits.
#
#   Rscript 1_maaslin3.R --in DIR --formula F --terms T1,T2 --tag NAME
#     --treatment-ref LEVEL [--subset-col COL --subset-val VAL] [--min-samples 2]
#     [--slope-min 3]   (per-arm slope fits, ~ Treatment * volume: abundance terms need this
#                        many carriers in every arm; off by default)
#     [--counts counts_Greengenes2.tsv --key feature_key.tsv]   (file names inside --in;
#     the PICRUSt2 step points them at predicted-function tables)
# (in containers/maaslin3-env.sif). Inputs from 1_prep_maaslin3.R.

THIS_DIR <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]))
LOG_PREFIX <- "[tumour-maaslin3]"
source(file.path(THIS_DIR, "tumour_common.R"))
suppressPackageStartupMessages(library(maaslin3))
stopifnot(packageVersion("maaslin3") == "1.5.7")

args <- commandArgs(trailingOnly = TRUE)
IN_DIR      <- arg_val(args, "--in")
FORMULA     <- arg_val(args, "--formula")
TERMS       <- strsplit(arg_val(args, "--terms"), ",", fixed = TRUE)[[1]]
TAG         <- arg_val(args, "--tag")
TREAT_REF   <- arg_val(args, "--treatment-ref")
SUBSET_COL  <- arg_val(args, "--subset-col", NA)
SUBSET_VAL  <- arg_val(args, "--subset-val", NA)
MIN_SAMPLES <- as.integer(arg_val(args, "--min-samples", "2"))
SLOPE_MIN   <- as.integer(arg_val(args, "--slope-min", NA))
COUNTS_FILE <- arg_val(args, "--counts", "counts_Greengenes2.tsv")
KEY_FILE    <- arg_val(args, "--key", "feature_key.tsv")
ALPHA <- 0.05
SEED  <- 1
FACTORS <- c("Treatment", "TumourGroup")
INDUCED  <- "^Prevalence association possibly induced"
SMALL_RE <- "^<4 average observations per random effect group"
RE_DEGENERATE <- "number of levels of each grouping factor|grouping factors must have > 1 sampled level"

counts <- read.delim(file.path(IN_DIR, COUNTS_FILE), row.names = 1, check.names = FALSE)
meta   <- read.delim(file.path(IN_DIR, "metadata.tsv"), row.names = 1, stringsAsFactors = FALSE)
stopifnot(identical(rownames(counts), rownames(meta)))
if (!is.na(SUBSET_COL)) {
  keep <- meta[[SUBSET_COL]] == SUBSET_VAL
  if (!any(keep)) stop("no samples with ", SUBSET_COL, " == ", SUBSET_VAL)
  meta <- meta[keep, , drop = FALSE]; counts <- counts[keep, , drop = FALSE]
}
lv <- unique(meta$Treatment)
meta$Treatment   <- factor(meta$Treatment, levels = c(intersect(TREAT_REF, lv), sort(setdiff(lv, TREAT_REF))))
stopifnot(!anyNA(meta$Treatment))
if ("TumourGroup" %in% names(meta)) {
  meta$TumourGroup <- factor(meta$TumourGroup, levels = c("Low", "High"))
  stopifnot(!anyNA(meta$TumourGroup))
}

# Applied once to the full data so leave-one-out refits keep the same features.
counts <- counts[, colSums(counts > 0) >= MIN_SAMPLES, drop = FALSE]
n <- nrow(counts)
.say(sprintf("%s: %s, %d features x %d samples", TAG, FORMULA, ncol(counts), n))
print(table(meta$Cage, meta$Treatment))

# The factor and the two levels a term compares; NULL for a covariate.
term_levels <- lapply(setNames(TERMS, TERMS), function(t) {
  for (f in FACTORS) {
    l <- sub(paste0("^", f), "", t)
    if (startsWith(t, f) && l %in% levels(meta[[f]])) return(list(factor = f, levels = c(levels(meta[[f]])[1], l)))
  }
  NULL
})

fit <- function(rows) {
  set.seed(SEED)
  out <- tempfile("maaslin3_")
  r <- tryCatch(
    maaslin3(input_data = counts[rows, , drop = FALSE], input_metadata = meta[rows, , drop = FALSE], output = out,
             formula = FORMULA, min_prevalence = 0, normalization = "TSS", transform = "LOG",
             median_comparison_abundance = FALSE, median_comparison_prevalence = FALSE,
             augment = TRUE, warn_prevalence = TRUE, cores = 1,
             plot_summary_plot = FALSE, plot_associations = FALSE, save_models = FALSE, verbosity = "ERROR"),
    error = function(e) {
      dropped <- setdiff(rownames(meta), rownames(meta)[rows])
      msg <- sprintf("MaAsLin3 fit failed (tag %s, formula %s, %d samples%s): %s", TAG, FORMULA, length(rows),
                     if (length(dropped)) paste0(", without ", paste(dropped, collapse = ",")) else "",
                     conditionMessage(e))
      writeLines(msg, file.path(IN_DIR, paste0("MaAsLin3_tumour_", TAG, "_error.txt")))
      stop(msg, "\nA failure here usually means the (1|Cage) random effect is degenerate for this sample set. ",
           "Recorded in MaAsLin3_tumour_", TAG, "_error.txt; not dropping it silently.", call. = FALSE)
    })
  unlink(out, recursive = TRUE)
  list(abundance = r$fit_data_abundance$results, prevalence = r$fit_data_prevalence$results)
}

# TRUE where `feature` is present in >= MIN_SAMPLES samples of each level the term compares.
identifiable <- function(feature, term, rows) {
  tl <- term_levels[[term]]
  if (is.null(tl)) return(rep(TRUE, length(feature)))
  ok <- rep(TRUE, length(feature))
  for (l in tl$levels) {
    s <- rows[meta[[tl$factor]][rows] == l]
    ok <- ok & colSums(counts[s, feature, drop = FALSE] > 0) >= MIN_SAMPLES
  }
  ok
}

# TRUE where the fixed effects are all estimable on the samples carrying
# `feature`, the only samples its abundance model sees. Otherwise R drops an
# aliased column (say Treatment, when every carrier is in one arm) and every
# remaining coefficient, a continuous one included, loses that adjustment.
FIXED_RHS <- lme4::nobars(as.formula(FORMULA))
full_rank <- function(feature, rows) {
  vapply(feature, function(f) {
    s <- rows[counts[rows, f] > 0]
    X <- model.matrix(FIXED_RHS, meta[s, , drop = FALSE])
    length(s) > ncol(X) && qr(X)$rank == ncol(X)
  }, logical(1))
}

rows_table <- function(f, rows) {
  out <- do.call(rbind, lapply(TERMS, function(term) do.call(rbind, lapply(c("abundance", "prevalence"), function(model) {
    x <- f[[model]][f[[model]]$name == term, ]
    if (nrow(x) == 0) stop("term ", term, " not in the ", model, " fit; terms present: ",
                           paste(unique(f[[model]]$name), collapse = ", "))
    data.frame(term = term, model = model, feature = x$feature, coef = x$coef, stderr = x$stderr,
               p = x$pval_individual, error = x$error, N_not_zero = x$N_not_zero, stringsAsFactors = FALSE)
  }))))
  bad <- rep(FALSE, nrow(out))
  for (term in TERMS) {
    i <- which(out$term == term & out$model == "abundance" & !is.na(out$p))
    bad[i] <- !identifiable(out$feature[i], term, rows)
  }
  out$error[bad] <- "absent from a compared level: coefficient not identifiable"
  # Per-arm slope fits (--slope-min): every term is a volume slope within an arm or the
  # difference between arms, so each arm needs enough carriers to draw a line through.
  if (!is.na(SLOPE_MIN)) {
    i <- which(out$model == "abundance" & !is.na(out$p) & !bad)
    few <- Reduce(`|`, lapply(levels(meta$Treatment), function(l) {
      s <- rows[meta$Treatment[rows] == l]
      colSums(counts[s, out$feature[i], drop = FALSE] > 0) < SLOPE_MIN
    }))
    out$error[i[few]] <- sprintf("fewer than %d carriers in an arm: per-arm slope not estimated", SLOPE_MIN)
    bad[i[few]] <- TRUE
  }
  i <- which(out$model == "abundance" & !is.na(out$p) & !bad)
  deficient <- !full_rank(out$feature[i], rows)
  out$error[i[deficient]] <- "rank deficient on the samples carrying it: an adjustment term was dropped"
  fitted <- !is.na(out$p) & (is.na(out$error) | grepl(INDUCED, out$error) | grepl(SMALL_RE, out$error))
  out$p[!fitted] <- NA
  out$q <- ave(out$p, out$model, out$term, FUN = function(p) p.adjust(p, "BH"))
  out[order(match(out$term, TERMS), out$model, out$feature), ]
}

all_rows <- seq_len(n)
res <- rows_table(fit(all_rows), all_rows)
id <- paste(res$term, res$model, res$feature)

loo <- sapply(all_rows, function(s) {
  keep <- setdiff(all_rows, s)
  r <- rows_table(fit(keep), keep)
  r <- r[match(id, paste(r$term, r$model, r$feature)), ]
  ifelse(!is.na(r$q) & r$q < ALPHA & sign(r$coef) == sign(res$coef), 1L, 0L)
})
res$call <- !is.na(res$q) & res$q < ALPHA
res$loo_holds_in <- rowSums(loo)
res$robust <- res$call & res$loo_holds_in == n
res$induced_flag <- grepl(INDUCED, res$error)
res$small_re_flag <- grepl(SMALL_RE, res$error)
res$cage_term_failed <- grepl(RE_DEGENERATE, res$error)

# lme4 warnings can span lines; one line per row keeps the TSV readable.
res$error <- gsub("\\s*[\r\n]+\\s*", " ", res$error)
key_tab <- read.delim(file.path(IN_DIR, KEY_FILE), stringsAsFactors = FALSE, quote = "")
res$taxon <- key_tab$taxon[match(res$feature, key_tab$feature)]
stopifnot(!anyNA(res$taxon))
write.table(res, file.path(IN_DIR, paste0("MaAsLin3_tumour_", TAG, "_rows.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

summ <- do.call(rbind, lapply(TERMS, function(term) {
  a <- res[res$term == term & res$model == "abundance", ]
  p <- res[res$term == term & res$model == "prevalence", ]
  data.frame(term = term, samples = n,
             abund_fitted = sum(!is.na(a$p)), abund_calls = sum(a$call), abund_robust = sum(a$robust),
             abund_up = sum(a$call & a$coef > 0), abund_down = sum(a$call & a$coef < 0),
             median_abund_coef = median(a$coef[!is.na(a$p)]),
             abund_not_identifiable = sum(grepl("^absent from a compared level", a$error)),
             abund_rank_deficient = sum(grepl("^rank deficient", a$error)),
             abund_cage_term_failed = sum(a$cage_term_failed),
             prev_fitted = sum(!is.na(p$p)), prev_calls = sum(p$call), prev_robust = sum(p$robust),
             prev_up = sum(p$call & p$coef > 0), prev_down = sum(p$call & p$coef < 0),
             prev_induced_flag = sum(p$call & p$induced_flag),
             prev_cage_term_failed = sum(p$cage_term_failed))
}))
write.table(summ, file.path(IN_DIR, paste0("MaAsLin3_tumour_", TAG, "_summary.tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
options(width = 200)
print(summ, digits = 3, right = FALSE)
