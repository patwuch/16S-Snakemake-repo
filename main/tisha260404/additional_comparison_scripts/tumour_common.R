# Readers and the species collapse for the tumour-volume scripts, shared by
# tisha260404 and tisha260707. Copied from
# tisha251224/additional_comparison_scripts/ancombc2_common.R so neither study
# sources another study's files. Sourcing defines names and reads nothing;
# set `LOG_PREFIX` before sourcing to tag the messages.

if (!exists("LOG_PREFIX")) LOG_PREFIX <- "[tumour]"
.say <- function(...) message(LOG_PREFIX, " ", ...)

# Taxonomic resolution is a property of the database: the same policy
# run_lefse_huttenhower.py applies (Greengenes2 resolves species).
COLLAPSE_LEVEL <- 7   # species, where Greengenes2 resolves one

collapse_to_level <- function(counts, tax_map, level) {
  if (level <= 0) return(counts)
  paths <- vapply(rownames(counts), function(t) {
    s <- unname(tax_map[trimws(t)])
    if (length(s) == 0 || is.na(s)) return(NA_character_)
    parts <- trimws(strsplit(s, ";")[[1]])
    parts <- parts[nzchar(parts)]
    if (length(parts) == 0) return(NA_character_)
    paste(parts[seq_len(min(level, length(parts)))], collapse = ";")
  }, character(1))
  drop <- is.na(paths)
  if (any(drop)) .say(sum(drop), " feature(s) had no taxonomy and were dropped")
  rowsum(counts[!drop, , drop = FALSE], group = paths[!drop], reorder = FALSE)
}

read_taxonomy_map <- function(path) {
  tax_df <- read.delim(path, header = TRUE, row.names = 1, sep = "\t",
                       check.names = FALSE, stringsAsFactors = FALSE,
                       quote = "", comment.char = "")
  col <- intersect(c("Taxon", "taxonomy"), colnames(tax_df))[1]
  if (is.na(col)) return(setNames(character(0), character(0)))
  setNames(as.character(tax_df[[col]]), trimws(rownames(tax_df)))
}

# ---------- BIOM format helpers ----------
.is_hdf5_biom <- function(path) {
  magic <- tryCatch(readBin(path, raw(), n = 4), error = function(e) raw(0))
  length(magic) >= 4 && identical(magic[1:4], as.raw(c(0x89, 0x48, 0x44, 0x46)))
}

.read_hdf5_biom <- function(path) {
  if (!requireNamespace("rhdf5", quietly = TRUE))
    stop("Package 'rhdf5' is required for HDF5 BIOM files.")
  obs_ids  <- as.character(rhdf5::h5read(path, "observation/ids"))
  samp_ids <- as.character(rhdf5::h5read(path, "sample/ids"))
  data_v   <- rhdf5::h5read(path, "observation/matrix/data")
  indices  <- as.integer(rhdf5::h5read(path, "observation/matrix/indices")) + 1L
  indptr   <- as.integer(rhdf5::h5read(path, "observation/matrix/indptr"))  + 1L
  mat <- matrix(0L, nrow = length(obs_ids), ncol = length(samp_ids),
                dimnames = list(obs_ids, samp_ids))
  for (i in seq_along(obs_ids)) {
    col_idx <- indices[indptr[i]:(indptr[i + 1L] - 1L)]
    mat[i, col_idx] <- data_v[indptr[i]:(indptr[i + 1L] - 1L)]
  }
  mat
}

read_biom_auto <- function(path) {
  if (.is_hdf5_biom(path)) .read_hdf5_biom(path)
  else as.matrix(biomformat::biom_data(biomformat::read_biom(path)))
}

# --flag value pairs from commandArgs(trailingOnly = TRUE).
arg_val <- function(args, flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i)) {
    if (is.null(default)) stop("missing required argument ", flag)
    return(default)
  }
  args[i + 1L]
}

# ---------- dispersion around a model ----------
# Each sample's distance from its fitted position under ~ rhs, in the full
# principal-coordinate space of d: betadisper's distance to the group
# centroid, with the centroid replaced by the fitted value of a linear model
# (with group indicators only, it returns betadisper's distances). As there,
# axes with negative eigenvalues subtract. The distances are then modelled
# like any per-sample measure, so a continuous term can be tested for spread.
residual_dispersion <- function(d, data, rhs) {
  A <- -0.5 * as.matrix(d)^2
  G <- A - outer(rowMeans(A), colMeans(A), "+") + mean(A)
  e <- eigen(G, symmetric = TRUE)
  keep <- abs(e$values) > max(abs(e$values)) * 1e-10
  vec <- e$vectors[, keep, drop = FALSE] %*% diag(sqrt(abs(e$values[keep])), sum(keep))
  R <- qr.resid(qr(model.matrix(as.formula(paste("~", rhs)), data)), vec)
  pos <- e$values[keep] > 0
  setNames(sqrt(pmax(rowSums(R[, pos, drop = FALSE]^2) - rowSums(R[, !pos, drop = FALSE]^2), 0)),
           rownames(data))
}
