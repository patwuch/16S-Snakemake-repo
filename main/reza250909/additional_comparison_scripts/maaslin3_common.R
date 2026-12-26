# Shared by run_maaslin3_rows.R and check_maaslin3_median.R: inputs, the
# feature filter, the report's five rows and one MaAsLin3 1.5.7 fit per pair
# of reference levels. The rows and fits match run_picrust2_maaslin3.R.
# The caller sets THIS_DIR and `args` before sourcing.
suppressPackageStartupMessages(library(maaslin3))
stopifnot(packageVersion("maaslin3") == "1.5.7")

OUT_DIR <- file.path(dirname(THIS_DIR), "comparison-Diet-x-Radiation-factorial")
MA_DIR  <- file.path(OUT_DIR, "tables", "maaslin3")
FIG_DIR <- file.path(OUT_DIR, "figures")
ALPHA <- 0.05
DIETS <- c("Control", "SCFAs"); RADS <- c("None", "IR")
FORMULA <- "~ Diet * Radiation + log10_reads"
# The four pairwise comparisons are coefficients of the same model coded as four
# groups (a reparametrisation of the saturated 2 x 2, so identical fits).
GROUP_FORMULA <- "~ Group + log10_reads"
GROUPS <- c("Control", "IR", "SCFAs", "SCFAs+IR")
CELL <- list(Control = c("Control", "None"), IR = c("Control", "IR"),
             SCFAs = c("SCFAs", "None"), "SCFAs+IR" = c("SCFAs", "IR"))

# >= 4 of 32 is MaAsLin3's min_prevalence 0.10. Applied once to the full data,
# so leave-one-out refits keep the same features.
i <- match("--min-samples", args)
MIN_SAMPLES <- if (is.na(i)) 4L else as.integer(args[i + 1L])
TAG <- sprintf("Greengenes2_min%d", MIN_SAMPLES)

counts <- read.delim(file.path(MA_DIR, "counts_Greengenes2.tsv"), row.names = 1, check.names = FALSE)
meta   <- read.delim(file.path(MA_DIR, "metadata.tsv"), row.names = 1, stringsAsFactors = FALSE)
stopifnot(identical(rownames(counts), rownames(meta)),
          identical(as.vector(table(factor(meta$Diet, DIETS), factor(meta$Radiation, RADS))), rep(8L, 4)))
counts <- counts[, colSums(counts > 0) >= MIN_SAMPLES, drop = FALSE]
n <- nrow(counts)
message(sprintf("[maaslin3] %s: %d features x %d samples", TAG, ncol(counts), n))

# Each report row is the direct coefficient `term` of the fit whose reference
# levels are "<diet> <radiation>"; `cells` are the groups it compares.
# fit: the row's own abundance fit (named by the row); coding: the reference levels it uses.
row_ <- function(row, coding, term, cells) list(row = row, stratum = "", family = row, fit = row, coding = coding,
                                                term = term, cells = cells)
cl <- function(d, r) expand.grid(x = d, y = r, stringsAsFactors = FALSE)
# The report's comparisons, from comparisons.tsv (shared with every script). A pair
# "<ref> vs <treat>" is coefficient Group<treat> of the four-group fit with <ref> as
# reference, so the treated group is on the positive side. The interaction is the
# Diet x Radiation term of the factorial fit (positive: radiation raises the taxon
# more on SCFAs than on the control diet).
COMPARISONS <- read.delim(file.path(THIS_DIR, "comparisons.tsv"), stringsAsFactors = FALSE, na.strings = "")
ROWS <- lapply(seq_len(nrow(COMPARISONS)), function(i) {
  cm <- COMPARISONS[i, ]
  if (cm$key == "interaction")
    return(row_(cm$label, "Control None", "DietSCFAs:RadiationIR", cl(DIETS, RADS)))
  cells <- data.frame(x = c(CELL[[cm$ref]][1], CELL[[cm$treat]][1]), y = c(CELL[[cm$ref]][2], CELL[[cm$treat]][2]),
                      stringsAsFactors = FALSE)
  row_(cm$label, paste("Group", cm$ref), paste0("Group", cm$treat), cells)
})
FITS <- vapply(ROWS, `[[`, "", "fit")                 # one abundance fit per row, on its own taxa
CODINGS <- unique(vapply(ROWS, `[[`, "", "coding"))   # presence fits, on every taxon
ROWTAB <- do.call(rbind, lapply(ROWS, function(r) data.frame(row = r$row, stratum = r$stratum, family = r$family,
                                                             fit = r$fit, coding = r$coding, term = r$term,
                                                             stringsAsFactors = FALSE)))
cell_of <- function(rows) paste(meta$Diet[rows], meta$Radiation[rows])

# fit_name: a coding ("Group Control", "Control None", ...) fitted on every taxon, or a row
# label, fitted on that row's tested taxa only (ROW_FEATURES), so MaAsLin3's median, the
# value abundance is tested against, is taken over exactly the taxa the row tests.
fit <- function(fit_name, rows = seq_len(n), median_comparison = FALSE, abundance_only = FALSE) {
  set.seed(1)
  features <- colnames(counts)
  k <- match(fit_name, FITS)
  if (!is.na(k)) { features <- ROW_FEATURES[[k]]; fit_name <- ROWS[[k]]$coding }
  ref <- strsplit(fit_name, " ")[[1]]
  m <- meta[rows, , drop = FALSE]
  if (ref[1] == "Group") {
    m$Group <- relevel(factor(m$Group, levels = GROUPS), ref[2])
    formula <- GROUP_FORMULA
  } else {
    m$Diet <- relevel(factor(m$Diet, levels = DIETS), ref[1])
    m$Radiation <- relevel(factor(m$Radiation, levels = RADS), ref[2])
    formula <- FORMULA
  }
  # Shares of reads over every filtered taxon, computed before the row's subset is taken, so a
  # row fitted on fewer taxa keeps the same denominator (MaAsLin3's own TSS would use the subset).
  x <- counts[rows, , drop = FALSE]
  x <- x / rowSums(x)
  r <- maaslin3(input_data = x[, features, drop = FALSE], input_metadata = m, output = tempfile(),
                formula = formula, min_prevalence = 0, normalization = "NONE", transform = "LOG",
                evaluate_only = if (abundance_only) "abundance" else NULL,
                median_comparison_abundance = median_comparison, median_comparison_prevalence = FALSE,
                augment = TRUE, warn_prevalence = !abundance_only, cores = 1,
                plot_summary_plot = FALSE, plot_associations = FALSE, save_models = FALSE, verbosity = "ERROR")
  list(abundance = r$fit_data_abundance$results, prevalence = r$fit_data_prevalence$results)
}

# TRUE where `feature` is present in every cell row k compares, among `rows`.
# The abundance model is fitted on present samples only, so a feature absent
# from a whole cell makes it rank deficient: R drops an aliased column and the
# remaining coefficients silently change meaning.
# Since 2026-11-24 (user's choice): an abundance coefficient is tested only where at least
# MIN_CARRIERS mice of each group the row compares carry the feature, so no estimate rests on a
# single mouse. The four-group coding fits taxa present in just the two compared groups, which
# the factorial coding could not, some from one carrier (+16 log2 from one mouse).
MIN_CARRIERS <- 2L
identifiable <- function(feature, k, rows) {
  cl <- ROWS[[k]]$cells
  ok <- rep(TRUE, length(feature))
  for (j in seq_len(nrow(cl))) {
    s <- rows[cell_of(rows) == paste(cl$x[j], cl$y[j])]
    ok <- ok & colSums(counts[s, feature, drop = FALSE] > 0) >= MIN_CARRIERS
  }
  ok
}

# Each row's tested taxa, fixed once on the full data (leave-one-out refits keep the same set;
# a taxon that drops below MIN_CARRIERS in a refit is set to NA there by rows_table()).
ROW_FEATURES <- lapply(seq_along(ROWS), function(k) colnames(counts)[identifiable(colnames(counts), k, seq_len(n))])
