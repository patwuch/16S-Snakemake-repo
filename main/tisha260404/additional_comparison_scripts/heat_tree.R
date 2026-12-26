#!/usr/bin/env Rscript
# Heat tree (metacoder::heat_tree, drawn with ggplot2) of one MaAsLin3 abundance
# coefficient, for the grouped and tumour-volume reports of tisha260404 and tisha260707.
# Drawing code ported from reza250909's plot_heat_trees_factorial.R.
#
# The tree is the taxonomy of the taxa MaAsLin3 fitted (abundance model, p not NA),
# plus any structural zeros passed with --sz.
#  * Tested tips are coloured by the coefficient (log2 share of reads) on a ramp from
#    --neg-colour through white to --pos-colour; the ends hold everything beyond the
#    95th percentile of |coefficient|, rounded up to a whole log2.
#  * Structural zeros have no coefficient: drawn in the colour of the group that has
#    them, dashed ring, keyed with letters and their carrier counts.
#  * Tested taxa at q < 0.05 get a solid ring, those at raw p < 0.05 only a dotted ring;
#    both are numbered in the key list. A node legend beside the tree shows every kind.
#  * Internal nodes are pale and small: MaAsLin3 was fitted to the tips only.
#
#   Rscript heat_tree.R --rows ROWS.tsv [--term TERM] [--sz SZ.tsv] --pos NAME --neg NAME
#       --pos-colour HEX --neg-colour HEX --title TEXT --scale TEXT --out PATH_STEM
# ROWS.tsv: MaAsLin3 rows with model, coef, p, q, taxon (and term when --term is given).
# SZ.tsv: G05_structural_zeros.py's table (taxon, present_in, carriers, of,
# mean_share_pct_in_carriers). (in containers/metacoder-env.sif)

suppressPackageStartupMessages({
  library(metacoder)
  library(ggplot2)
})
if (packageVersion("metacoder") != "0.3.9")
  stop("metacoder ", packageVersion("metacoder"), " is installed; pinned to 0.3.9 (containers/metacoder-env.sif)")

args <- commandArgs(trailingOnly = TRUE)
arg <- function(flag, default = NULL) {
  i <- match(flag, args)
  if (is.na(i)) { if (is.null(default)) stop("missing ", flag); return(default) }
  args[i + 1]
}
ROWS <- arg("--rows"); TERM <- arg("--term", ""); SZ <- arg("--sz", "")
POS <- arg("--pos"); NEG <- arg("--neg"); POS_COL <- arg("--pos-colour"); NEG_COL <- arg("--neg-colour")
TITLE <- arg("--title"); SCALE <- arg("--scale"); OUT <- arg("--out")
ALPHA <- 0.05
INTERNAL_INK <- "#E6E3DC"
MID_INK      <- "#F4F4F2"
RANKS <- c("d", "p", "c", "o", "f", "g", "s")
RANK_WORD <- c(d = "domain", p = "phylum", c = "class", o = "order", f = "family", g = "genus", s = "species")

# Lineage tokens for one taxon, ending in a tip of its own (see reza's script):
# a feature not named to species gets a tip under its deepest named rank.
lineage_tokens <- function(taxon) {
  raw  <- trimws(strsplit(taxon, ";")[[1]])
  raw  <- raw[raw != ""]
  toks <- raw[!grepl("^.__$", raw)]
  last <- toks[length(toks)]
  rank <- substr(last, 1, 1)
  if (rank == "s") return(list(tokens = toks, label = last))
  if (length(raw) > length(toks)) {
    missing <- RANKS[seq(match(rank, RANKS) + 1, length(RANKS))]
    words <- RANK_WORD[missing]
    phrase <- if (length(words) == 1) words else paste(paste(words[-length(words)], collapse = ", "), "or", words[length(words)])
    label <- sprintf("%s (no %s call)", last, phrase)
  } else {
    label <- sprintf("%s (classifier stopped at %s)", last, RANK_WORD[[rank]])
  }
  next_rank <- RANKS[match(rank, RANKS) + 1]
  list(tokens = c(toks, paste0(next_rank, "__", sub("^.__", "", label))), label = label)
}

build_tree <- function(d) {
  lt <- lapply(d$taxon, lineage_tokens)
  d$lineage <- vapply(lt, function(x) paste(x$tokens, collapse = ";"), character(1))
  if (anyDuplicated(d$lineage)) stop("duplicate lineages")
  obj <- parse_tax_data(d, class_cols = "lineage", class_sep = ";",
                        class_regex = "^(.)__(.+)$", class_key = c(rank = "taxon_rank", name = "taxon_name"))
  ids <- taxon_ids(obj)
  tip_of <- obj$data$tax_data$taxon_id
  if (any(tip_of %in% unlist(supertaxa(obj)))) stop("a taxon is an internal node")
  list(obj = obj, ids = ids, row = match(ids, tip_of), label = vapply(lt, `[[`, character(1), "label"))
}

draw_tree <- function(tr, ht_colour, ramp, lim) {
  ht_size <- ifelse(is.na(tr$row), 0.45, 1)
  ht_label <- rep(NA_character_, length(tr$ids))
  set.seed(1)
  suppressWarnings(heat_tree(tr$obj,
                 node_label = ht_label, node_size = ht_size, node_color = ht_colour,
                 node_color_trans = "linear", node_color_interval = c(-lim, lim), node_color_range = ramp,
                 edge_color = ht_colour, edge_color_trans = "linear", edge_color_interval = c(-lim, lim),
                 edge_color_range = ramp,
                 node_size_range = c(0.006, 0.014), edge_size_range = c(0.0015, 0.004),
                 make_node_legend = FALSE, make_edge_legend = FALSE,
                 layout = "davidson-harel", initial_layout = "reingold-tilford",
                 overlap_avoidance = 2, margin_size = c(0.01, 0.01, 0.01, 0.01)))
}

node_geometry <- function(p, tids) {
  shapes <- p$layers[[1]]$data
  do.call(rbind, lapply(tids, function(tid) {
    pts <- shapes[shapes$group == paste0(tid, "_node"), ]
    data.frame(tid = tid, x = mean(range(pts$x)), y = mean(range(pts$y)), r = diff(range(pts$x)) / 2)
  }))
}

# Ring styles, shared by the tree and the node legend.
RING <- list(hit = list(lty = "solid", lwd = 0.7),
             raw = list(lty = "11", lwd = 0.55),
             sz  = list(lty = "42", lwd = 0.55))
RING_INK <- "#2b2b28"

add_rings <- function(p, rings) {
  for (name in names(rings)) {
    tids <- rings[[name]]
    if (!length(tids)) next
    g <- node_geometry(p, tids); a <- seq(0, 2 * pi, length.out = 61)
    df <- do.call(rbind, lapply(seq_len(nrow(g)), function(i)
      data.frame(x = g$x[i] + 1.45 * g$r[i] * cos(a), y = g$y[i] + 1.45 * g$r[i] * sin(a), group = g$tid[i])))
    p <- p + geom_path(data = df, aes(x = x, y = y, group = group), colour = RING_INK,
                       linetype = RING[[name]]$lty, linewidth = RING[[name]]$lwd, inherit.aes = FALSE)
  }
  p
}

# Legend of node types: one example node per row, drawn like the tree's.
# Every example tip shares one neutral grey, so the legend implies no direction or group.
EXAMPLE_FILL <- "#a3a29d"
node_legend <- function(with_sz) {
  items <- data.frame(
    ring = c(NA, NA, "hit", "raw", "sz"),
    fill = c(EXAMPLE_FILL, INTERNAL_INK, EXAMPLE_FILL, EXAMPLE_FILL, EXAMPLE_FILL),
    r    = c(1, 0.45, 1, 1, 1),
    text = c("Tested taxon (colour = coefficient)",
             "Rank above: no estimate of its own",
             sprintf("q < %.2f after correction (numbered)", ALPHA),
             sprintf("Raw p < %.2f only (numbered)", ALPHA),
             "Structural zero (lettered)"),
    stringsAsFactors = FALSE)
  if (!with_sz) items <- items[is.na(items$ring) | items$ring != "sz", ]
  items$y <- -4.2 * (seq_len(nrow(items)) - 1)
  a <- seq(0, 2 * pi, length.out = 61)
  disc <- do.call(rbind, lapply(seq_len(nrow(items)), function(i)
    data.frame(x = items$r[i] * cos(a), y = items$y[i] + items$r[i] * sin(a), g = i, fill = items$fill[i])))
  g <- ggplot() + geom_polygon(data = disc, aes(x = x, y = y, group = g, fill = I(fill)))
  for (i in which(!is.na(items$ring))) {
    st <- RING[[items$ring[i]]]
    g <- g + geom_path(data = data.frame(x = 1.45 * cos(a), y = items$y[i] + 1.45 * sin(a)), aes(x = x, y = y),
                       colour = RING_INK, linetype = st$lty, linewidth = st$lwd)
  }
  g + annotate("text", x = 3.2, y = items$y, label = items$text, hjust = 0, size = 3.1, colour = "#2b2b28") +
    annotate("text", x = -1.6, y = 3.6, label = "Nodes", hjust = 0, size = 3.1, fontface = "bold", colour = "#6b6b66") +
    coord_fixed(xlim = c(-1.6, 34), ylim = c(min(items$y) - 2.4, 4.6), expand = FALSE) + theme_void()
}

add_colourbar <- function(p, ramp, lim, name) {
  bb <- ggplot_build(p)$layout$panel_params[[1]]
  legend_df <- data.frame(x = rep(mean(bb$x.range), 2), y = rep(mean(bb$y.range), 2), v = c(-lim, lim))
  p + geom_point(data = legend_df, aes(x = x, y = y, colour = v), alpha = 0, inherit.aes = FALSE) +
    scale_colour_gradientn(colours = ramp, limits = c(-lim, lim), name = name,
                           guide = guide_colourbar(theme = theme(legend.title.position = "top",
                                                                 legend.title = element_text(hjust = 0.5),
                                                                 legend.key.width = unit(9, "cm"),
                                                                 legend.key.height = unit(0.35, "cm"))))
}

# Keys run clockwise from twelve o'clock within each section.
assign_keys <- function(p, sections) {
  shapes <- p$layers[[1]]$data
  cx0 <- mean(range(shapes$x)); cy0 <- mean(range(shapes$y))
  n_numbered <- 0   # numbers run on across sections, so q and raw-p keys never collide
  do.call(rbind, lapply(sections, function(sec) {
    if (!length(sec$tids)) return(NULL)
    g <- node_geometry(p, sec$tids)
    o <- order((atan2(g$x - cx0, g$y - cy0) + 2 * pi) %% (2 * pi))
    k <- if (sec$keys == "number") as.character(n_numbered + seq_along(o)) else LETTERS[seq_along(o)]
    if (sec$keys == "number") n_numbered <<- n_numbered + length(o)
    data.frame(key = k, section = sec$name, header = sec$header, text = sec$text[o], col = sec$col[o],
               x = g$x[o], y = g$y[o], r = g$r[o], stringsAsFactors = FALSE)
  }))
}

add_key_labels <- function(p, keys) {
  if (is.null(keys) || !nrow(keys)) return(p)
  lab <- data.frame(x = keys$x + keys$r * 1.55, y = keys$y + keys$r * 1.35, key = keys$key)
  xl <- p$coordinates$limits$x; yl <- p$coordinates$limits$y
  pad <- 0.05 * diff(xl); xl <- xl + c(-pad, pad); yl <- yl + c(-pad, pad)
  p <- suppressMessages(p + scale_x_continuous(expand = c(0, 0), limits = xl) +
                          scale_y_continuous(expand = c(0, 0), limits = yl) + coord_fixed(xlim = xl, ylim = yl))
  p + geom_label(data = lab, aes(x = x, y = y, label = key), inherit.aes = FALSE,
                 size = 2.5, fontface = "bold", colour = "#2b2b28", fill = "white",
                 label.padding = unit(0.06, "lines"), label.r = unit(0.05, "lines"),
                 border.colour = "#9a9a97", linewidth = 0.15, hjust = 0, vjust = 0)
}

KEY_ROWS <- 30
key_panel <- function(keys) {
  if (is.null(keys) || !nrow(keys)) return(ggplot() + theme_void())
  rows <- list()
  for (sec in unique(keys$section)) {
    k <- keys[keys$section == sec, ]
    rows[[length(rows) + 1]] <- data.frame(key = "", text = k$header[1], head = TRUE, col = "#6b6b66")
    rows[[length(rows) + 1]] <- data.frame(key = k$key, text = k$text, head = FALSE, col = k$col)
    rows[[length(rows) + 1]] <- data.frame(key = "", text = "", head = FALSE, col = "#2b2b28")
  }
  df <- do.call(rbind, rows); df <- df[-nrow(df), ]
  df$y <- -(seq_len(nrow(df)) - 1)
  ggplot(df) +
    geom_text(data = df[!df$head, ], aes(x = 0, y = y, label = key, colour = I(col)), hjust = 1, size = 3.1, fontface = "bold") +
    geom_text(data = df[!df$head, ], aes(x = 0.035, y = y, label = text, colour = I(col)), hjust = 0, size = 3.1) +
    geom_text(data = df[df$head, ], aes(x = -0.06, y = y, label = text), hjust = 0, size = 3.1, fontface = "bold", colour = "#6b6b66") +
    scale_x_continuous(limits = c(-0.08, 1), expand = c(0, 0)) +
    scale_y_continuous(limits = c(-KEY_ROWS - 0.5, 0.8), expand = c(0, 0)) +
    theme_void()
}

# ---------- data ----------
ma <- read.delim(ROWS, check.names = FALSE, quote = "", stringsAsFactors = FALSE)
if (nzchar(TERM)) ma <- ma[ma$term == TERM, ]
ma <- ma[ma$model == "abundance" & !is.na(ma$p) & !is.na(ma$coef), ]
if (!nrow(ma)) stop("no fitted abundance rows in ", ROWS)
d <- data.frame(taxon = ma$taxon, lfc = ma$coef, p = ma$p, q = ma$q, sz = FALSE, present_in = NA_character_,
                text = NA_character_, stringsAsFactors = FALSE)
if (nzchar(SZ)) {
  z <- read.delim(SZ, check.names = FALSE, quote = "", stringsAsFactors = FALSE)
  if (nrow(z)) {
    if (any(z$taxon %in% d$taxon)) stop("a structural zero is also a fitted taxon")
    d <- rbind(d, data.frame(taxon = z$taxon, lfc = NA_real_, p = NA_real_, q = NA_real_, sz = TRUE, present_in = z$present_in,
                             text = sprintf("%d/%d %s · %.2g%%", z$carriers, z$of, z$present_in, z$mean_share_pct_in_carriers),
                             stringsAsFactors = FALSE))
    if (!all(z$present_in %in% c(POS, NEG))) stop("structural zero groups are not ", POS, "/", NEG)
  }
}
lim <- ceiling(quantile(abs(d$lfc), 0.95, na.rm = TRUE, names = FALSE))
tr <- build_tree(d); row <- tr$row

colour_of <- c(POS_COL, NEG_COL); names(colour_of) <- c(POS, NEG)
ht_colour <- rep(INTERNAL_INK, length(tr$ids))
tested <- !is.na(row) & !d$sz[row]
sz <- !is.na(row) & d$sz[row]
ht_colour[tested] <- format(round(pmax(pmin(d$lfc[row[tested]], lim), -lim), 4), scientific = FALSE, trim = TRUE)
ht_colour[sz] <- colour_of[d$present_in[row[sz]]]
hit <- tested & !is.na(d$q[row]) & d$q[row] < ALPHA
raw <- tested & !hit & !is.na(d$p[row]) & d$p[row] < ALPHA

ramp <- c(NEG_COL, MID_INK, POS_COL)
p <- draw_tree(tr, ht_colour, ramp, lim)
p <- add_rings(p, list(hit = tr$ids[hit], raw = tr$ids[raw], sz = tr$ids[sz]))
p <- add_colourbar(p, ramp, lim, sprintf("%s, ends hold everything beyond ±%g   %s higher ←  → %s higher", SCALE, lim, NEG, POS))
# Two significant figures, or three when two would round a p below 0.05 up to 0.05.
fmt_p <- function(p) ifelse(signif(p, 2) >= ALPHA & p < ALPHA, sprintf("%.3g", p), sprintf("%.2g", p))
coef_text <- function(h) sprintf("%s   %s   p = %s, q = %.2g", tr$label[row[h]],
                                 sub("-", "−", sprintf("%+.2f", d$lfc[row[h]])), fmt_p(d$p[row[h]]), d$q[row[h]])
# Text colour of a named taxon: its own tip colour, with lightness capped so pale tips
# near zero stay readable (hue and chroma kept, so near-zero coefficients read greyish).
readable <- function(hex, max_L = 45) {
  luv <- grDevices::convertColor(t(grDevices::col2rgb(hex) / 255), from = "sRGB", to = "Luv")
  luv[, 1] <- pmin(luv[, 1], max_L)
  rgb <- pmin(pmax(grDevices::convertColor(luv, from = "Luv", to = "sRGB"), 0), 1)
  grDevices::rgb(rgb[, 1], rgb[, 2], rgb[, 3])
}
tip_hex <- function(h) {
  f <- grDevices::colorRamp(ramp)((pmax(pmin(d$lfc[row[h]], lim), -lim) + lim) / (2 * lim))
  readable(grDevices::rgb(f[, 1], f[, 2], f[, 3], maxColorValue = 255))
}
keys <- assign_keys(p, list(
  list(tids = tr$ids[hit], name = "hit", keys = "number", header = sprintf("q < %.2f (solid ring) · coefficient", ALPHA),
       text = coef_text(hit), col = tip_hex(hit)),
  list(tids = tr$ids[raw], name = "raw", keys = "number",
       header = sprintf("Raw p < %.2f only (dotted ring), not significant after correction · coefficient", ALPHA),
       text = coef_text(raw), col = tip_hex(raw)),
  list(tids = tr$ids[sz], name = "sz", keys = "letter", header = "Structural zeros (dashed ring) · carriers in the one group that has it · mean share of reads in them",
       text = sprintf("%s   %s", tr$label[row[sz]], d$text[row[sz]]),
       col = if (any(sz)) readable(unname(colour_of[d$present_in[row[sz]]])) else character(0))))

p <- add_key_labels(p, keys) +
  theme(legend.position = "bottom", legend.box = "vertical", legend.title = element_text(size = 9, colour = "#2b2b28"),
        legend.text = element_text(size = 8, colour = "#6b6b66"), plot.margin = margin(4, 4, 4, 4))
n_tips <- sum(!is.na(row))
subtitle <- sprintf("Greengenes2 · %d tips · %d taxa at q < %.2f, %d more at raw p < %.2f only, %d structural zeros",
                    n_tips, sum(hit), ALPHA, sum(raw), ALPHA, sum(sz))
# Side column: the node legend, then the key list.
side <- cowplot::plot_grid(node_legend(nzchar(SZ)), key_panel(keys), ncol = 1, rel_heights = c(0.27, 0.73))
body <- cowplot::plot_grid(p, side, nrow = 1, rel_widths = c(1, 0.75))
head <- cowplot::ggdraw() +
  cowplot::draw_label(TITLE, x = 0.5, y = 0.72, size = 13, colour = "#2b2b28") +
  cowplot::draw_label(subtitle, x = 0.5, y = 0.25, size = 7.5, colour = "#6b6b66")
fig <- cowplot::plot_grid(head, body, ncol = 1, rel_heights = c(0.07, 1))
width <- 15.7
dir.create(dirname(OUT), recursive = TRUE, showWarnings = FALSE)
ggsave(paste0(OUT, ".png"), fig, width = width, height = 9.6, dpi = 200, bg = "white")
ggsave(paste0(OUT, ".svg"), fig, width = width, height = 9.6, bg = "white")
write.table(data.frame(tips = n_tips, q_below = sum(hit), raw_p_only = sum(raw), structural_zeros = sum(sz), coef_limit = lim),
            paste0(OUT, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message(sprintf("[heattree] %s: %d tips, %d q < %.2f, %d raw p only, %d structural zeros, limit ±%g",
                basename(OUT), n_tips, sum(hit), ALPHA, sum(raw), sum(sz), lim))
