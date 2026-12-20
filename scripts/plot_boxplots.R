#!/usr/bin/env Rscript
# =============================================================================
# plot_boxplots.R - per-unit signal over CenSat units from multiBigwigSummary
#
# Each CenSat unit (chromosome x CenSat feature) gets one value per sample: the
# bp-weighted mean of the bigWig over its pieces. Replicates are averaged per
# condition for the boxplots, so every point is one unit.
#
# Writes, per antibody:
#   <out_prefix>_<ab>_by_class.{pdf,png}           boxplots per satellite class, x = condition
#   <out_prefix>_<ab>_hor_cdr_by_chrom.{pdf,png}   active HOR array and CDR of every chromosome
# and <out_prefix>_per_unit.tsv (unit x sample values) for all ChIPs.
#
# Arguments (key=value): summary (multiBigwigSummary --outRawCounts), pieces, units,
#   meta (qc/sample_meta.tsv), conditions, track, readset, out_prefix
# =============================================================================

suppressPackageStartupMessages(library(ggplot2))

opt <- list(summary = "", pieces = "", units = "", meta = "", conditions = "",
            track = "", readset = "", out_prefix = "boxplots")
for (a in commandArgs(trailingOnly = TRUE)) {
  key <- sub("=.*$", "", a)
  if (!key %in% names(opt)) stop("unknown argument: ", key)
  opt[[key]] <- sub("^[^=]*=", "", a)
}

# ---- read --------------------------------------------------------------------
header <- gsub("^#|'", "", strsplit(readLines(opt$summary, n = 1), "\t", fixed = TRUE)[[1]])
tab <- read.delim(opt$summary, header = FALSE, skip = 1, col.names = header,
                  na.strings = c("nan", "NaN", "NA"), check.names = FALSE)
pieces <- read.delim(opt$pieces, header = FALSE, col.names = c("chrom", "start", "end", "unit"),
                     stringsAsFactors = FALSE)
units <- read.delim(opt$units, stringsAsFactors = FALSE)
meta  <- read.delim(opt$meta, stringsAsFactors = FALSE, colClasses = "character")
samples <- setdiff(header, c("chr", "start", "end"))

conds <- if (nzchar(opt$conditions)) strsplit(opt$conditions, ",", fixed = TRUE)[[1]] else unique(meta$condition)
class_levels <- c("CDR", "active_hor", "hor", "dhor", "hsat1A", "hsat1B", "hsat2", "hsat3", "hsat4", "hsat5",
                  "bsat", "gsat", "censat", "mon", "rDNA")
chr_levels <- c(paste0("chr", 1:22), "chrX", "chrY", "chrM")

# ---- piece -> unit (bp-weighted mean, missing pieces ignored) ----------------
# merge, not match: region sets may share an identical interval (e.g. a CDR = its HOR)
key <- function(c, s, e) paste(c, s, e, sep = ":")
tab$key <- key(tab$chr, tab$start, tab$end)
pieces$key <- key(pieces$chrom, pieces$start, pieces$end)
tab <- merge(tab, unique(pieces[, c("key", "unit")]), by = "key")
w <- tab$end - tab$start
ulev <- intersect(units$unit, unique(tab$unit))
per_unit <- vapply(samples, function(s) {
  v <- tab[[s]]; ok <- !is.na(v)
  f <- factor(tab$unit[ok], levels = ulev)
  as.numeric(tapply(v[ok] * w[ok], f, sum) / tapply(w[ok], f, sum))
}, numeric(length(ulev)))
per_unit <- matrix(per_unit, nrow = length(ulev), dimnames = list(ulev, samples))
out_tab <- data.frame(unit = ulev, units[match(ulev, units$unit), c("chrom", "class", "bp")],
                      signif(per_unit, 5), check.names = FALSE)
write.table(out_tab, paste0(opt$out_prefix, "_per_unit.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- long format, transform -------------------------------------------------
is_ratio <- grepl("^log2ratio", opt$track)
pseudo <- 0.1
long <- do.call(rbind, lapply(samples, function(s) {
  m <- meta[meta$name == s, ]
  data.frame(unit = ulev, sample = s, antibody = m$antibody,
             condition = m$condition, replicate = m$replicate,
             value = per_unit[, s], stringsAsFactors = FALSE)
}))
if (!is_ratio) long$value <- log2(long$value + pseudo)
long <- long[is.finite(long$value), ]
u <- units[match(long$unit, units$unit), ]
long$chrom <- u$chrom
long$class <- factor(u$class, levels = c(intersect(class_levels, u$class), setdiff(unique(u$class), class_levels)))
long$shared <- grepl("C[0-9XYM]+/[0-9XYM/]*H", u$name)   # "/" in the chromosome list only
long$condition <- factor(long$condition, levels = intersect(c(conds, unique(long$condition)), unique(long$condition)))

ylab <- switch(sub("^log2ratio\\.", "", opt$track),
  spikein   = if (is_ratio) "log2(ChIP / input), spike-in scaled" else sprintf("log2(spike-in scaled coverage + %s)", pseudo),
  readCount = "log2(ChIP / input), depth scaled",
  centered  = "log2(ChIP / input), 0 = sample background",
  CPM       = sprintf("log2(CPM + %s)", pseudo),
  opt$track)

# ---- styling -----------------------------------------------------------------
palette8 <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100",
              "#e87ba4", "#008300", "#4a3aa7", "#e34948")
lv <- levels(long$condition)
cond_cols <- if (length(lv) <= 8) setNames(palette8[seq_along(lv)], lv) else NULL
theme_chart <- function() {
  theme_classic(base_size = 11) +
    theme(axis.text = element_text(colour = "#52514e"),
          axis.title = element_text(colour = "#52514e"),
          axis.line = element_line(colour = "#c3c2b7", linewidth = 0.3),
          axis.ticks = element_line(colour = "#c3c2b7", linewidth = 0.3),
          panel.grid.major.y = element_line(colour = "#e1e0d9", linewidth = 0.25),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold", colour = "#0b0b0b"),
          plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(colour = "#52514e"),
          plot.caption = element_text(colour = "#898781", hjust = 0))
}
save_plot <- function(p, prefix, width, height) {
  for (ext in c("pdf", "png")) ggsave(paste0(prefix, ".", ext), p, width = width, height = height, dpi = 300)
}
sub_txt <- paste0(opt$readset, " reads · track: ", opt$track)

# ---- per antibody ------------------------------------------------------------
for (ab in unique(long$antibody)) {
  d <- long[long$antibody == ab, ]
  tag <- gsub("[^A-Za-z0-9._-]", "_", ab)

  # 1. Boxplots per satellite class: one point per unit (replicate mean)
  um <- aggregate(value ~ unit + class + condition, data = d, FUN = mean)
  n_cls <- length(unique(um$class))
  p <- ggplot(um, aes(x = condition, y = value, fill = condition)) +
    { if (is_ratio) geom_hline(yintercept = 0, colour = "#c3c2b7", linewidth = 0.4) } +
    geom_boxplot(width = 0.6, outlier.shape = NA, colour = "#3d3d3a", linewidth = 0.35, alpha = 0.9) +
    geom_point(position = position_jitter(width = 0.12, height = 0, seed = 1),
               size = 1.1, alpha = 0.55, colour = "#3d3d3a", show.legend = FALSE) +
    facet_wrap(~class, ncol = min(6, n_cls)) +
    labs(x = NULL, y = ylab, fill = "Condition", title = paste0(ab, ": signal per CenSat unit"),
         subtitle = sub_txt, caption = "One point per unit (chromosome x CenSat feature), mean of replicates") +
    theme_chart() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top",
          legend.justification = "left")
  if (!is.null(cond_cols)) p <- p + scale_fill_manual(values = cond_cols)
  save_plot(p, paste0(opt$out_prefix, "_", tag, "_by_class"),
            width = 2 + min(6, n_cls) * (0.45 * length(lv) + 0.9),
            height = 2.2 + 2.6 * ceiling(n_cls / 6))

  # 2. Active HOR array and CDR per chromosome: replicates small, condition mean large
  a <- d[d$class %in% c("active_hor", "CDR"), ]
  if (nrow(a) == 0) next
  a$class <- factor(as.character(a$class), levels = intersect(c("active_hor", "CDR"), unique(as.character(a$class))))
  a$chrom_lbl <- ifelse(a$shared, paste0(a$chrom, "†"), a$chrom)
  lvl <- unique(a$chrom_lbl[order(match(a$chrom, chr_levels))])
  a$chrom_lbl <- factor(a$chrom_lbl, levels = lvl)
  am <- aggregate(value ~ chrom_lbl + class + condition, data = a, FUN = mean)
  n_rows <- length(levels(a$class))
  dodge <- position_dodge(width = 0.6)
  p <- ggplot(a, aes(x = chrom_lbl, y = value, colour = condition)) +
    { if (is_ratio) geom_hline(yintercept = 0, colour = "#c3c2b7", linewidth = 0.4) } +
    geom_point(position = dodge, size = 1.2, alpha = 0.5) +
    geom_point(data = am, position = dodge, size = 3, shape = 21, fill = NA, stroke = 1.1) +
    facet_wrap(~class, ncol = 1, labeller = as_labeller(c(active_hor = "Active HOR array", CDR = "CDR"))) +
    labs(x = NULL, y = ylab, colour = "Condition",
         title = paste0(ab, if (n_rows > 1) ": active HOR and CDR per chromosome" else ": active HOR per chromosome"),
         subtitle = sub_txt,
         caption = "Small points: replicates; rings: condition mean.  † active HOR shared with other chromosomes (1/5/19, 13/21, 14/22)") +
    theme_chart() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "top",
          legend.justification = "left")
  if (!is.null(cond_cols)) p <- p + scale_colour_manual(values = cond_cols)
  save_plot(p, paste0(opt$out_prefix, "_", tag, "_hor_cdr_by_chrom"),
            width = 3 + 0.38 * length(lvl) * max(1, length(lv) / 2), height = 1.8 + 2.7 * n_rows)
}
message("Done: ", opt$out_prefix)
