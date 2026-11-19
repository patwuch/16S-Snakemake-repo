#!/usr/bin/env Rscript
# Alpha and beta diversity against the tumour term (--tumour: TumourGroup, or
# log10_volume from the TumourVolume column) with Treatment as a covariate,
# shared by tisha260404 and tisha260707. Greengenes2 only: Silva138's
# phylogenetic metrics are not used; a metric whose artifact the pipeline did
# not write is skipped and named in the log.
#
# Cage is nested in Treatment (2 cages per arm), so no test can separate a
# treatment effect from a cage effect: Treatment is reported as R2 and F only.
# The tumour term varies within cages, so its PERMANOVA p-value comes from
# permutations restricted within cage. Spread: with --tumour log10_volume, each
# sample's distance from its fitted position under the PERMANOVA formula
# (residual_dispersion, tumour_common.R) is modelled like an alpha metric,
# lmer(distance ~ <terms> + (1|Cage)); with --tumour TumourGroup, PERMDISP
# (betadisper) on High vs Low. A factor constant in the samples analysed
# (Treatment under --subset-col) is left out of every model.
#
#   Rscript 2_diversity.R --study DIR --meta M --out DIR --treatment-ref LEVEL
#     [--tumour TumourGroup|log10_volume] [--subset-col COL --subset-val VAL] [--permutations 9999]
# Also writes the first two PCoA axes of each distance matrix (tumour_pcoa.tsv) and, for
# log10_volume, each sample's residual distance (tumour_dispersion_values.tsv).
# (in containers/qiime2-2025.10-amplicon-core.sif)

THIS_DIR <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))[1]))
LOG_PREFIX <- "[tumour-diversity]"
source(file.path(THIS_DIR, "tumour_common.R"))
suppressPackageStartupMessages({ library(vegan); library(permute) })
HAVE_LME4 <- requireNamespace("lmerTest", quietly = TRUE)
if (!HAVE_LME4) .say("lmerTest is not installed: alpha falls back to lm without the cage term")

args <- commandArgs(trailingOnly = TRUE)
CORE    <- file.path(arg_val(args, "--study"), "qiime2_artifacts", "core-metrics-results")
OUT_DIR <- arg_val(args, "--out")
TREAT_REF  <- arg_val(args, "--treatment-ref")
SUBSET_COL <- arg_val(args, "--subset-col", NA)
SUBSET_VAL <- arg_val(args, "--subset-val", NA)
NPERM <- as.integer(arg_val(args, "--permutations", "9999"))
TUMOUR <- arg_val(args, "--tumour", "TumourGroup")
stopifnot(TUMOUR %in% c("TumourGroup", "log10_volume"))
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
if (!is.na(SUBSET_COL)) meta <- meta[meta[[SUBSET_COL]] == SUBSET_VAL, , drop = FALSE]
if (nrow(meta) == 0) stop("no samples left after the subset")
lv <- unique(meta$Treatment)
meta$Treatment   <- factor(meta$Treatment, levels = c(intersect(TREAT_REF, lv), sort(setdiff(lv, TREAT_REF))))
meta$Cage        <- factor(meta$Cage)
stopifnot(!anyNA(meta$Treatment))
if (TUMOUR == "TumourGroup") {
  meta$TumourGroup <- factor(meta$TumourGroup, levels = c("Low", "High"))
  stopifnot(!anyNA(meta$TumourGroup))
}
if (TUMOUR == "log10_volume") {
  stopifnot(!anyNA(meta$TumourVolume), all(meta$TumourVolume > 0))
  meta$log10_volume <- log10(meta$TumourVolume)
}
FIXED <- c("Treatment", TUMOUR)[c(nlevels(meta$Treatment) > 1, length(unique(meta[[TUMOUR]])) > 1)]
.say(nrow(meta), " samples; model terms: ", paste(FIXED, collapse = " + "))
print(table(meta$Cage, meta$Treatment))

# value ~ FIXED + (1|Cage), the model for alpha metrics and residual distances.
fit_mixed <- function(d) {
  rhs <- paste(FIXED, collapse = " + ")
  if (HAVE_LME4) {
    model <- paste0("lmer(value ~ ", rhs, " + (1|Cage))")
    # Satterthwaite df: a term constant within cage (Treatment) gets about
    # n_cages - 2 df, a term that varies within cage close to n - n_cages.
    f <- lmerTest::lmer(as.formula(paste("value ~", rhs, "+ (1|Cage)")), data = d)
    co <- summary(f)$coefficients
    singular <- lme4::isSingular(f)
    cage_sd <- as.data.frame(lme4::VarCorr(f))$sdcor[1]
  } else {
    model <- paste0("lm(value ~ ", rhs, ")")
    co <- summary(lm(as.formula(paste("value ~", rhs)), data = d))$coefficients
    co <- cbind(co[, 1:2, drop = FALSE], df = NA_real_, co[, 3:4, drop = FALSE])
    singular <- NA; cage_sd <- NA_real_
  }
  co <- co[rownames(co) != "(Intercept)", , drop = FALSE]
  data.frame(model = model, n = nrow(d), term = rownames(co), coef = co[, 1], se = co[, 2], df = co[, 3],
             t = co[, 4], p = co[, 5], singular = singular, cage_sd = cage_sd, row.names = NULL)
}

check_n <- function(common, what)
  if (length(common) != nrow(meta)) stop(what, ": ", nrow(meta) - length(common), " sample(s) absent from the artifact")

# Fitted lines for the alpha figures: per arm, from the tested model (one shared slope)
# and from the model with a Treatment x volume interaction (a slope per arm), plus the
# interaction p. Slopes are per log10 unit of the tumour term.
arm_lines <- function(d, metric) {
  fit <- function(rhs) lmerTest::lmer(as.formula(paste("value ~", rhs, "+ (1|Cage)")), data = d)
  shared <- fit(paste("Treatment +", TUMOUR)); by_arm <- fit(paste("Treatment *", TUMOUR))
  b1 <- lme4::fixef(shared); b2 <- lme4::fixef(by_arm)
  co <- summary(by_arm)$coefficients; ix <- grep(":", rownames(co))
  arms <- levels(d$Treatment); trt <- paste0("Treatment", arms[2])
  do.call(rbind, lapply(arms, function(a) {
    other <- a != arms[1]
    data.frame(metric = metric, Treatment = a,
               model = c("shared slope", "slope per arm"),
               intercept = c(b1[1] + other * b1[trt], b2[1] + other * b2[trt]),
               slope = c(b1[TUMOUR], b2[TUMOUR] + other * b2[ix]),
               interaction_p = co[ix, "Pr(>|t|)"],
               singular = c(lme4::isSingular(shared), lme4::isSingular(by_arm)), row.names = NULL)
  }))
}

# ---------- alpha ----------
alpha <- list(); alpha_values <- list(); alpha_lines <- list()
alpha_metrics <- available(alpha_metrics)
for (i in seq_len(nrow(alpha_metrics))) {
  m <- alpha_metrics[i, ]
  tab <- read.delim(export_qza(file.path(CORE, m$file), "alpha-diversity.tsv"), row.names = 1, check.names = FALSE)
  common <- rownames(meta)[rownames(meta) %in% rownames(tab)]; check_n(common, m$metric)
  d <- meta[common, ]; d$value <- tab[common, 1]
  alpha_values[[i]] <- data.frame(sampleid = common, metric = m$metric, Treatment = d$Treatment,
                                  Cage = d$Cage,
                                  TumourVolume = if (is.null(d$TumourVolume)) NA_real_ else d$TumourVolume,
                                  value = d$value)
  alpha[[i]] <- cbind(metric = m$metric, fit_mixed(d))
  if (HAVE_LME4 && identical(FIXED, c("Treatment", TUMOUR))) alpha_lines[[i]] <- arm_lines(d, m$metric)
  .say(sprintf("[alpha] %-9s %s", m$metric, paste(sprintf("%s %.3g (SE %.3g)", alpha[[i]]$term, alpha[[i]]$coef,
       alpha[[i]]$se), collapse = "  ")), if (isTRUE(alpha[[i]]$singular[1])) "  singular" else "")
}

# ---------- beta ----------
TREAT_NOTE <- "cage nested in treatment: 2 cages per arm, no cage-level test"
beta <- list(); pcoa <- list(); disp_values <- list()
beta_metrics <- available(beta_metrics)
for (i in seq_len(nrow(beta_metrics))) {
  m <- beta_metrics[i, ]
  dm <- as.matrix(read.delim(export_qza(file.path(CORE, m$file), "distance-matrix.tsv"), row.names = 1, check.names = FALSE))
  common <- rownames(meta)[rownames(meta) %in% rownames(dm)]; check_n(common, m$metric)
  meta_d <- meta[common, ]
  dd <- as.dist(dm[common, common])
  within_cage <- how(blocks = meta_d$Cage, nperm = NPERM)
  set.seed(42)
  ad <- adonis2(as.formula(paste("dd ~", paste(FIXED, collapse = " + "))), data = meta_d,
                permutations = within_cage, by = "margin")
  for (term in FIXED) {
    tg <- term == TUMOUR
    beta[[length(beta) + 1L]] <- data.frame(metric = m$metric, analysis = "permanova", term = term, n = length(common),
      F = ad[term, "F"], R2 = ad[term, "R2"], p = if (tg) ad[term, "Pr(>F)"] else NA_real_,
      permutations = if (tg) "within cage" else NA_character_, note = if (tg) "" else TREAT_NOTE,
      coef = NA_real_, se = NA_real_, df = NA_real_)
  }
  if (TUMOUR == "log10_volume") {
    dv <- meta_d; dv$value <- residual_dispersion(dd, meta_d, paste(FIXED, collapse = " + "))
    disp_values[[i]] <- data.frame(sampleid = common, metric = m$metric, Treatment = dv$Treatment, Cage = dv$Cage,
                                   TumourVolume = dv$TumourVolume, distance = dv$value)
    fm <- fit_mixed(dv); fm <- fm[fm$term == TUMOUR, ]
    beta[[length(beta) + 1L]] <- data.frame(metric = m$metric, analysis = "dispersion", term = TUMOUR, n = length(common),
      F = NA_real_, R2 = NA_real_, p = fm$p, permutations = NA_character_,
      note = paste0(sub("value", "distance", fm$model), if (isTRUE(fm$singular)) "; singular" else ""),
      coef = fm$coef, se = fm$se, df = fm$df)
    disp_txt <- sprintf("dispersion coef=%.3g p=%.4f", fm$coef, fm$p)
  } else {
    # Free permutations: permutest permutes residuals, and within cage the cages
    # holding one group only leave a null with almost no spread (p at its floor
    # whatever the observed F).
    set.seed(42); pt <- permutest(betadisper(dd, meta_d$TumourGroup), permutations = NPERM)
    beta[[length(beta) + 1L]] <- data.frame(metric = m$metric, analysis = "permdisp", term = "TumourGroup", n = length(common),
      F = pt$tab[1, "F"], R2 = NA_real_, p = pt$tab[1, "Pr(>F)"], permutations = "free", note = "",
      coef = NA_real_, se = NA_real_, df = NA_real_)
    disp_txt <- sprintf("PERMDISP p=%.4f", pt$tab[1, "Pr(>F)"])
  }
  pc <- cmdscale(dd, k = 2, eig = TRUE)
  pcoa[[i]] <- data.frame(sampleid = common, metric = m$metric, PC1 = pc$points[, 1], PC2 = pc$points[, 2],
                          PC1_pct = 100 * pc$eig[1] / sum(pc$eig[pc$eig > 0]),
                          PC2_pct = 100 * pc$eig[2] / sum(pc$eig[pc$eig > 0]))
  .say(sprintf("[beta]  %-18s %s R2=%.3f p=%.4f  %s", m$metric, TUMOUR,
               ad[TUMOUR, "R2"], ad[TUMOUR, "Pr(>F)"], disp_txt))
}

out <- function(x, f) {
  write.table(do.call(rbind, x), file.path(OUT_DIR, f), sep = "\t", quote = FALSE, row.names = FALSE)
  .say("wrote ", file.path(OUT_DIR, f))
}
out(alpha, "tumour_alpha.tsv")
out(alpha_values, "tumour_alpha_values.tsv")
alpha_lines <- Filter(Negate(is.null), alpha_lines)
if (length(alpha_lines)) out(alpha_lines, "tumour_alpha_lines.tsv")
out(beta, "tumour_beta.tsv")
out(pcoa, "tumour_pcoa.tsv")
if (length(disp_values)) out(disp_values, "tumour_dispersion_values.tsv")
