#!/usr/bin/env Rscript
# =============================================================================
# censat_diff.R
#
# Array-level differential ChIP analysis over CHM13 CenSat annotations.
# One unit = one chromosome x CenSat feature (pieces with the same name on the
# same chromosome are summed). Tested twice:
#   array level : chrom x full CenSat name, e.g. chr3 active_hor(S3C3H1L)
#   class level : chrom x satellite class, e.g. chr3 active_hor (for the heatmap)
#
# For every ChIP mark and every treatment vs the reference condition it writes
#   <out>/<mark>_<trt>_vs_<ref>_{array,class}.tsv
#   <out>/<mark>_<trt>_vs_<ref>_heatmap.{pdf,png}   class level, chrom x class
#   <out>/<mark>_<trt>_vs_<ref>_forest.{pdf,png}    active HOR array per chromosome, log2FC +- 95% CI
#   <out>/<mark>_<trt>_vs_<ref>_lfc_by_class.{pdf,png}
#        per satellite class: enrichment over input (top) and DESeq2 log2FC (bottom),
#        one point per unit, point size = read count - shows whether a large log2FC
#        sits on a well-covered, enriched unit or on a low-count one
#   <out>/<mark>_<trt>_vs_<ref>_MA.{pdf,png}         log2FC vs mean normalized count, by class
#   <out>/<mark>_<trt>_vs_<ref>_class_interaction.{tsv,pdf,png}
#        class x condition interaction: log2FC(A) - log2FC(B) for every pair of region
#        classes (quasibinomial GLM); independent of normalization, so it measures
#        redistribution between classes rather than global change
#
# Arguments are key=value pairs (run_chip_t2t.sh passes them all):
#   counts     unit x sample fragment counts (first column = unit)
#   units      unit, chrom, class, name, bp, n_pieces
#   meta       name, role, antibody, condition, replicate, input, assay (qc/sample_meta.tsv;
#              input "-" = none, e.g. CUT&RUN: no enrichment panel, spike-in not input-corrected)
#   factors    name, set, role, cpm_factor, spike_factor (qc/scale_factors.tsv)
#   outdir     output folder
#   readset    unique | all (selects the factors of that read set)
#   ref        reference condition, e.g. control
#   conditions comma-separated condition order (reference first)
#   norm       spikein (size factor = 1/spike_factor) | library (1/cpm_factor)
#   alpha      FDR threshold (default 0.05)
#   min_count  minimum mean normalized count to test a unit (default 10)
#   offsets    optional qc/background_offsets.tsv: per-sample background of the
#              log2(ChIP/input) ratio, subtracted so enrichment 0 = background
# =============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
})

# ---- arguments ---------------------------------------------------------------
opt <- list(counts = "", units = "", meta = "", factors = "", outdir = "", readset = "all",
            ref = "control", conditions = "", norm = "spikein", alpha = "0.05", min_count = "10",
            offsets = "")
for (a in commandArgs(trailingOnly = TRUE)) {
  key <- sub("=.*$", "", a)
  if (!key %in% names(opt)) stop("unknown argument: ", key)
  opt[[key]] <- sub("^[^=]*=", "", a)
}
alpha     <- as.numeric(opt$alpha)
min_count <- as.numeric(opt$min_count)
norm      <- match.arg(opt$norm, c("spikein", "library"))
dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)

counts <- as.matrix(read.delim(opt$counts, row.names = 1, check.names = FALSE))
units  <- read.delim(opt$units, stringsAsFactors = FALSE)
units  <- units[match(rownames(counts), units$unit), ]
meta   <- read.delim(opt$meta, stringsAsFactors = FALSE, na.strings = c("NA", ""),
                     colClasses = "character")
fac    <- read.delim(opt$factors, stringsAsFactors = FALSE, na.strings = c("NA", ""))
fac    <- fac[fac$set == opt$readset, ]
meta$sample       <- meta$name
meta$mark         <- meta$antibody
meta$control      <- meta$input
meta$cpm_factor   <- fac$cpm_factor[match(meta$name, fac$name)]
meta$spike_factor <- fac$spike_factor[match(meta$name, fac$name)]
# Background offset of each ChIP's log2(ChIP/input) (same as the centered bigWig), so
# that enrichment 0 = that sample's background; 0 if the table is not available
meta$bg_offset <- 0
if (nzchar(opt$offsets) && file.exists(opt$offsets)) {
  off <- read.delim(opt$offsets, stringsAsFactors = FALSE)
  off <- off[off$set == opt$readset, ]
  i <- match(meta$name, off$name)
  meta$bg_offset[!is.na(i)] <- off$offset_log2[i[!is.na(i)]]
}
enrich_centered <- any(meta$bg_offset != 0)
cond_order <-if (nzchar(opt$conditions)) strsplit(opt$conditions, ",", fixed = TRUE)[[1]] else character(0)

# Chromosomes in karyotype order, anything unexpected appended
chr_levels <- c(paste0("chr", 1:22), "chrX", "chrY", "chrM")
chr_levels <- c(intersect(chr_levels, units$chrom), sort(setdiff(units$chrom, chr_levels)))
class_levels <- c("CDR", "active_hor", "hor", "dhor", "hsat1A", "hsat1B", "hsat2", "hsat3", "hsat4", "hsat5",
                  "bsat", "gsat", "censat", "mon", "rDNA")
class_levels <- c(intersect(class_levels, units$class), sort(setdiff(units$class, class_levels)))
# HOR families present on several chromosomes (e.g. S1C1/5/19H1L, S2C13/21H1L):
# reads cannot be assigned reliably between those chromosomes.
# Only a "/" inside the chromosome list (C...H) counts: S01/1C3H1L is a chr3-only HOR.
units$shared <- grepl("C[0-9XYM]+/[0-9XYM/]*H", units$name)

# ---- class-level aggregation -------------------------------------------------
class_id <- paste(units$chrom, units$class, sep = "|")
counts_class <- rowsum(counts, class_id)
units_class <- unique(data.frame(unit = class_id, chrom = units$chrom, class = units$class,
                                 stringsAsFactors = FALSE))
units_class$bp       <- tapply(units$bp, class_id, sum)[units_class$unit]
units_class$n_pieces <- tapply(units$n_pieces, class_id, sum)[units_class$unit]
units_class$shared   <- tapply(units$shared, class_id, any)[units_class$unit]
units_class$name     <- units_class$class
units_class <- units_class[match(rownames(counts_class), units_class$unit), ]

# ---- size factors ------------------------------------------------------------
# The pipeline computes one scale factor per sample (qc/scale_factors.tsv) that
# multiplies counts into normalized units; DESeq2 divides by size factors, so
#   spikein: size factor ~ 1 / spike_factor  (input-corrected spike-in, keeps global changes)
#   library: size factor ~ 1 / cpm_factor    (human depth; hides global changes)
size_factors <- function(m) {
  f <- if (norm == "spikein") m$spike_factor else m$cpm_factor
  if (any(is.na(f) | f <= 0)) {
    stop(norm, " factor missing for ", paste(m$sample[is.na(f) | f <= 0], collapse = ", "),
         if (norm == "spikein") " - run with --spikeIN s2, kmetstat or kmetstat+s2, or use DIFF_NORM=library" else "")
  }
  sf <- 1 / f
  no_input <- all(is.na(m$control) | m$control == "-")
  how <- if (norm != "spikein") "human library size"
         else if (no_input) "spike-in (no input)" else "spike-in, input-corrected"
  list(sf = setNames(sf / exp(mean(log(sf))), m$sample), how = how)
}

# Input sanity check: log2(treatment / reference) of library-normalized input.
# Same cells in both conditions, so this should be ~0; a large value means a copy
# number or mapping difference, not a chromatin change.
input_lfc <- function(cnt, inputs, ref, trt) {
  im <- meta[meta$sample %in% inputs & meta$condition %in% c(ref, trt), ]
  if (!all(c(ref, trt) %in% im$condition)) return(rep(NA_real_, nrow(cnt)))
  n <- sweep(cnt[, im$sample, drop = FALSE], 2, im$cpm_factor, "*")
  log2((rowMeans(n[, im$condition == trt, drop = FALSE]) + 0.5) /
       (rowMeans(n[, im$condition == ref, drop = FALSE]) + 0.5))
}

# Enrichment over input per unit in one condition: mean over that condition's ChIPs of
# log2(ChIP CPM / paired input CPM) minus the ChIP's background offset. Uses the same
# counts DESeq2 sees, so it shows how much signal a unit has, next to its log2FC.
chip_enrichment <- function(cnt, m, cond) {
  mm <- m[m$condition == cond, ]
  inp <- meta[match(mm$control, meta$sample), ]
  ok <- !is.na(inp$sample) & inp$sample %in% colnames(cnt)
  if (!any(ok)) return(setNames(rep(NA_real_, nrow(cnt)), rownames(cnt)))
  mm <- mm[ok, ]; inp <- inp[ok, ]
  e <- vapply(seq_len(nrow(mm)), function(j)
    log2((cnt[, mm$sample[j]] * mm$cpm_factor[j] + 0.1) /
         (cnt[, inp$sample[j]] * inp$cpm_factor[j] + 0.1)) - mm$bg_offset[j],
    numeric(nrow(cnt)))
  setNames(rowMeans(matrix(e, nrow = nrow(cnt))), rownames(cnt))
}

run_de <- function(cnt, info, m, sf, ref, trt) {
  m   <- m[m$condition %in% c(ref, trt), ]
  sf  <- sf[m$sample]
  cnt <- cnt[, m$sample, drop = FALSE]
  cond <- factor(m$condition, levels = c(ref, trt))
  nrm  <- sweep(cnt, 2, sf, "/")

  out <- data.frame(info, row.names = NULL, stringsAsFactors = FALSE)
  out$mean_ref  <- rowMeans(nrm[, cond == ref, drop = FALSE])
  out$mean_trt  <- rowMeans(nrm[, cond == trt, drop = FALSE])
  out$baseMean  <- rowMeans(nrm)
  out$tested    <- out$baseMean >= min_count
  out$log2FC    <- log2((out$mean_trt + 0.5) / (out$mean_ref + 0.5))
  out$lfcSE     <- NA_real_
  out$pvalue    <- NA_real_
  out$padj      <- NA_real_

  reps <- table(cond)
  if (all(reps >= 2) && sum(out$tested) >= 2) {
    dds <- DESeqDataSetFromMatrix(cnt[out$tested, , drop = FALSE],
                                  data.frame(condition = cond, row.names = m$sample),
                                  ~condition)
    sizeFactors(dds) <- sf
    # Few units -> the parametric dispersion trend can fail; fall back to the mean.
    dds <- tryCatch(DESeq(dds, quiet = TRUE),
                    error = function(e) DESeq(dds, fitType = "mean", quiet = TRUE))
    r <- results(dds, contrast = c("condition", trt, ref), alpha = alpha)
    i <- which(out$tested)
    out$log2FC[i] <- r$log2FoldChange
    out$lfcSE[i]  <- r$lfcSE
    out$pvalue[i] <- r$pvalue
    out$padj[i]   <- r$padj
  } else {
    message("  ", trt, " vs ", ref, ": fewer than 2 replicates per condition - ",
            "log2FC is descriptive only, no statistics")
  }
  out$log2FC[!out$tested] <- NA_real_
  out$chrom <- factor(out$chrom, levels = chr_levels)
  out[order(out$chrom, match(out$class, class_levels), out$name), ]
}

# ---- plotting ----------------------------------------------------------------
ink <- list(primary = "#0b0b0b", secondary = "#52514e", muted = "#898781",
            grid = "#e1e0d9", axis = "#c3c2b7")
div_low <- "#2a78d6"; div_mid <- "#f0efec"; div_high <- "#e34948"

theme_chart <- function() {
  theme_classic(base_size = 11) +
    theme(axis.text  = element_text(colour = ink$secondary),
          axis.title = element_text(colour = ink$secondary),
          axis.line  = element_line(colour = ink$axis, linewidth = 0.3),
          axis.ticks = element_line(colour = ink$axis, linewidth = 0.3),
          plot.title = element_text(colour = ink$primary, face = "bold"),
          plot.subtitle = element_text(colour = ink$secondary),
          plot.caption  = element_text(colour = ink$muted, hjust = 0),
          legend.title  = element_text(colour = ink$secondary),
          legend.text   = element_text(colour = ink$secondary))
}

save_plot <- function(p, prefix, width, height) {
  for (ext in c("pdf", "png")) ggsave(paste0(prefix, ".", ext), p, width = width,
                                      height = height, dpi = 300, limitsize = FALSE)
}

plot_heatmap <- function(res, title, subtitle, prefix) {
  lim <- max(1, ceiling(quantile(abs(res$log2FC), 0.98, na.rm = TRUE)))
  res$label <- ifelse(!is.na(res$padj) & res$padj < alpha, "*", "")
  shared_chr <- tapply(res$shared, as.character(res$chrom), any)
  res$chrom_lbl <- ifelse(shared_chr[as.character(res$chrom)],
                          paste0(res$chrom, " †"), as.character(res$chrom))
  lvl <- unique(res$chrom_lbl[order(res$chrom)])
  res$chrom_lbl <- factor(res$chrom_lbl, levels = rev(lvl))
  res$class <- factor(res$class, levels = class_levels)
  p <- ggplot(res, aes(x = class, y = chrom_lbl, fill = pmax(pmin(log2FC, lim), -lim))) +
    geom_tile(colour = "#fcfcfb", linewidth = 0.6) +
    geom_text(aes(label = label), colour = ink$primary, size = 4, vjust = 0.75) +
    scale_fill_gradient2(low = div_low, mid = div_mid, high = div_high, midpoint = 0,
                         limits = c(-lim, lim), na.value = "#ffffff",
                         name = "log2FC") +
    scale_x_discrete(position = "top") +
    labs(x = NULL, y = NULL, title = title, subtitle = subtitle,
         caption = paste0("* FDR < ", alpha, "   blank = class absent or not tested (low counts)\n",
                          "† chromosome carries a HOR family shared with other chromosomes")) +
    theme_chart() +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 0, colour = ink$secondary))
  save_plot(p, prefix, width = 2.6 + 0.55 * length(unique(res$class)),
            height = 2.2 + 0.24 * length(lvl))
}

# Forest plot of the active HOR array of each chromosome (one row per chromosome,
# karyotype order); every other unit stays in the tables and the class heatmap.
plot_forest <- function(res, title, subtitle, prefix) {
  res <- res[res$tested & res$class == "active_hor", ]
  if (nrow(res) == 0) return(invisible(NULL))
  res <- res[order(res$chrom), ]
  res$label <- paste0(res$chrom, "  ", sub("^active_hor\\((.*)\\)$", "\\1", res$name),
                      ifelse(res$shared, " †", ""),
                      ifelse(!is.na(res$input_log2FC) & abs(res$input_log2FC) > 0.5, " ‡", ""))
  res$label <- factor(res$label, levels = rev(unique(res$label)))
  res$status <- ifelse(is.na(res$padj) | res$padj >= alpha, "not significant",
                       ifelse(res$log2FC > 0, "up", "down"))
  res$status <- factor(res$status, levels = c("up", "down", "not significant"))
  has_ci <- any(!is.na(res$lfcSE))
  p <- ggplot(res, aes(x = log2FC, y = label, colour = status)) +
    geom_vline(xintercept = 0, colour = ink$axis, linewidth = 0.4) +
    { if (has_ci) geom_errorbar(aes(xmin = log2FC - 1.96 * lfcSE, xmax = log2FC + 1.96 * lfcSE),
                                width = 0, linewidth = 0.5, orientation = "y", na.rm = TRUE) } +
    geom_point(size = 2.2, na.rm = TRUE) +
    scale_colour_manual(values = c(up = div_high, down = div_low, "not significant" = ink$muted),
                        drop = FALSE, name = NULL) +
    labs(x = if (has_ci) "log2 fold change (95% CI)" else "log2 fold change (no replicates)",
         y = NULL, title = title, subtitle = subtitle,
         caption = paste0("† HOR family shared with other chromosomes   ",
                          "‡ input differs between conditions (|log2FC| > 0.5)")) +
    theme_chart() +
    theme(panel.grid.major.y = element_line(colour = ink$grid, linewidth = 0.25),
          legend.position = "top", legend.justification = "left")
  save_plot(p, prefix, width = 7, height = 2.2 + 0.22 * nrow(res))
}

# Satellite classes grouped for colour (fixed order, never cycled)
class_group <- function(cls) {
  g <- ifelse(cls == "CDR", "CDR", ifelse(cls == "active_hor", "Active HOR",
       ifelse(cls %in% c("hor", "dhor"), "Inactive HOR", ifelse(grepl("^hsat", cls), "HSat", "Other satellite"))))
  factor(g, levels = c("Active HOR", "CDR", "Inactive HOR", "HSat", "Other satellite"))
}
group_cols <- c("Active HOR" = "#2a78d6", "CDR" = "#eb6834", "Inactive HOR" = "#1baf7a",
                "HSat" = "#eda100", "Other satellite" = "#e87ba4")
status_of <- function(res) factor(ifelse(is.na(res$padj) | res$padj >= alpha, "not significant",
                                         ifelse(res$log2FC > 0, "up", "down")),
                                  levels = c("up", "down", "not significant"))

# Two stacked panels per satellite class, one point per unit:
#   top    enrichment over input in the reference condition (is there signal here?)
#   bottom DESeq2 log2FC (did it change?)
# Point colour = DESeq2 call, point size = mean normalized count, so a large log2FC
# on a small, low-count unit is visibly different from one on a well-covered array.
plot_lfc_by_class <- function(res, title, subtitle, ref, trt, prefix) {
  d <- res[res$tested & !is.na(res$log2FC), ]
  if (nrow(d) == 0) return(invisible(NULL))
  d$class  <- factor(d$class, levels = intersect(class_levels, d$class))
  d$status <- status_of(d)
  lab_e <- paste0("Enrichment in ", ref, ": log2(ChIP / input)", if (enrich_centered) ", 0 = background" else "")
  lab_l <- paste0("DESeq2 log2 fold change, ", trt, " vs ", ref)
  has_enrich <- any(!is.na(d$log2_enrich_ref))   # no enrichment panel without inputs (CUT&RUN)
  long <- data.frame(d[, c("unit", "class", "status", "baseMean")], value = d$log2FC, panel = lab_l)
  if (has_enrich)
    long <- rbind(data.frame(d[, c("unit", "class", "status", "baseMean")], value = d$log2_enrich_ref, panel = lab_e),
                  long)
  long$panel <- factor(long$panel, levels = if (has_enrich) c(lab_e, lab_l) else lab_l)
  long <- long[order(long$status != "not significant"), ]   # significant points on top
  p <- ggplot(long, aes(x = class, y = value)) +
    geom_hline(yintercept = 0, colour = ink$axis, linewidth = 0.4) +
    geom_boxplot(outlier.shape = NA, width = 0.6, fill = "#f0efec", colour = "#52514e", linewidth = 0.35) +
    geom_point(aes(colour = status, size = baseMean),
               position = position_jitter(width = 0.15, height = 0, seed = 1), alpha = 0.75, na.rm = TRUE) +
    facet_wrap(~panel, ncol = 1, scales = "free_y") +
    scale_colour_manual(values = c(up = div_high, down = div_low, "not significant" = ink$muted),
                        drop = FALSE, name = paste0("DESeq2 (FDR < ", alpha, ")")) +
    scale_size_continuous(trans = "log10", range = c(0.6, 4), name = "mean normalized count") +
    labs(x = NULL, y = NULL, title = paste0(title, if (has_enrich) " · enrichment and change per satellite class" else " · change per satellite class"),
         subtitle = subtitle,
         caption = "One point per unit (chromosome x satellite feature). Small points = few reads: their log2FC is noisy.") +
    theme_chart() +
    theme(panel.grid.major.y = element_line(colour = ink$grid, linewidth = 0.25),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold", colour = ink$primary, hjust = 0),
          axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "right")
  save_plot(p, prefix, width = 2.8 + 0.6 * nlevels(d$class), height = if (has_enrich) 7 else 4.2)
}

# MA plot: log2FC against mean normalized count, coloured by satellite class group.
# The spread of log2FC widens at low counts; changes on well-covered units sit on the right.
plot_ma <- function(res, title, subtitle, prefix) {
  d <- res[res$tested & !is.na(res$log2FC), ]
  if (nrow(d) == 0) return(invisible(NULL))
  d$group  <- class_group(d$class)
  d$sig    <- !is.na(d$padj) & d$padj < alpha
  d <- d[order(d$group == "Active HOR", d$sig), ]                # HOR and significant on top
  p <- ggplot(d, aes(x = baseMean, y = log2FC, colour = group)) +
    geom_hline(yintercept = 0, colour = ink$axis, linewidth = 0.4) +
    geom_point(aes(shape = sig), size = 2.2, stroke = 0.9, alpha = 0.85) +
    scale_x_log10() +
    scale_colour_manual(values = group_cols, drop = TRUE, name = NULL) +
    scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 16), labels = c("not significant", paste0("FDR < ", alpha)),
                       name = NULL, drop = FALSE) +
    labs(x = "mean normalized count (log10)", y = "DESeq2 log2 fold change",
         title = paste0(title, " · MA plot"), subtitle = subtitle,
         caption = "One point per unit; filled = significant. log2FC spread is larger for low-count units.") +
    theme_chart() +
    theme(panel.grid.major.y = element_line(colour = ink$grid, linewidth = 0.25), legend.position = "right")
  save_plot(p, prefix, width = 7.5, height = 5)
}

# ---- class x condition interaction (ratio of ratios) ---------------------------
# Does the mark change more in one class of region than in another? For every pair
# of class groups A, B the per-sample split of fragments between A and B is modelled
# with a quasibinomial GLM, counts(A) out of counts(A) + counts(B) ~ condition. Its
# condition coefficient is log[(A/B in trt) / (A/B in ref)] = log2FC(A) - log2FC(B).
# Any per-sample scale factor cancels in A/B, so the result is the same with
# spike-in, library or no normalization: it reports redistribution, not global change.
# With a CDR set, the active HOR is split into CDR and "Active HOR (outside CDR)"
# (HOR counts minus CDR counts), so the groups don't overlap.
interaction_groups <- function(cnt, samples) {
  g <- as.character(class_group(units$class))
  mat <- rowsum(cnt[, samples, drop = FALSE], g)
  if (all(c("CDR", "Active HOR") %in% rownames(mat))) {
    outside <- pmax(mat["Active HOR", ] - mat["CDR", ], 0)
    mat <- rbind(mat[rownames(mat) != "Active HOR", , drop = FALSE], "Active HOR (outside CDR)" = outside)
  }
  lv <- c("Active HOR", "Active HOR (outside CDR)", "CDR", "Inactive HOR", "HSat", "Other satellite")
  mat[intersect(lv, rownames(mat)), , drop = FALSE]
}

class_interactions <- function(m, ref, trt) {
  m <- m[m$condition %in% c(ref, trt), ]
  mat <- interaction_groups(counts, m$sample)
  cond <- factor(m$condition, levels = c(ref, trt))
  if (nrow(mat) < 2) return(NULL)
  pairs <- utils::combn(rownames(mat), 2)
  out <- do.call(rbind, lapply(seq_len(ncol(pairs)), function(k) {
    a <- pairs[1, k]; b <- pairs[2, k]
    ya <- mat[a, ]; yb <- mat[b, ]
    fit <- suppressWarnings(glm(cbind(ya, yb) ~ cond, family = quasibinomial()))
    cf  <- coef(summary(fit))
    est <- cf[2, 1] / log(2)
    se  <- if (fit$df.residual > 0) cf[2, 2] / log(2) else NA_real_
    p   <- if (fit$df.residual > 0) cf[2, 4] else NA_real_
    data.frame(group_A = a, group_B = b,
               log2_ratio_of_ratios = est, se = se,
               ci_low = est - qt(0.975, max(fit$df.residual, 1)) * se,
               ci_high = est + qt(0.975, max(fit$df.residual, 1)) * se,
               pvalue = p, fragments_A = sum(ya), fragments_B = sum(yb),
               n_ref = sum(cond == ref), n_trt = sum(cond == trt), stringsAsFactors = FALSE)
  }))
  out$padj <- p.adjust(out$pvalue, method = "BH")
  out
}

plot_interactions <- function(it, title, subtitle, ref, trt, prefix) {
  if (is.null(it) || nrow(it) == 0) return(invisible(NULL))
  it$label  <- factor(paste(it$group_A, "vs", it$group_B), levels = rev(paste(it$group_A, "vs", it$group_B)))
  it$status <- factor(ifelse(is.na(it$padj) | it$padj >= alpha, "not significant",
                             ifelse(it$log2_ratio_of_ratios > 0, "A gains vs B", "A loses vs B")),
                      levels = c("A gains vs B", "A loses vs B", "not significant"))
  has_ci <- any(!is.na(it$se))
  p <- ggplot(it, aes(x = log2_ratio_of_ratios, y = label, colour = status)) +
    geom_vline(xintercept = 0, colour = ink$axis, linewidth = 0.4) +
    { if (has_ci) geom_errorbar(aes(xmin = ci_low, xmax = ci_high), width = 0, linewidth = 0.6,
                                orientation = "y", na.rm = TRUE) } +
    geom_point(size = 2.6, na.rm = TRUE) +
    scale_colour_manual(values = c("A gains vs B" = div_high, "A loses vs B" = div_low,
                                   "not significant" = ink$muted), drop = FALSE, name = NULL) +
    labs(x = paste0("log2 ratio of ratios: log2FC(A) - log2FC(B), ", trt, " vs ", ref,
                    if (has_ci) " (95% CI)" else " (no replicates)"),
         y = NULL, title = paste0(title, " · change between region classes"),
         subtitle = paste0(opt$readset, " reads · independent of normalization (scale factors cancel)"),
         caption = paste0("> 0: the mark changes more positively (or drops less) in A than in B.\n",
                          "Quasibinomial GLM per pair, BH-adjusted (FDR < ", alpha, ").")) +
    theme_chart() +
    theme(panel.grid.major.y = element_line(colour = ink$grid, linewidth = 0.25),
          legend.position = "top", legend.justification = "left")
  save_plot(p, prefix, width = 8, height = 2.2 + 0.32 * nrow(it))
}

# ---- run per mark x contrast -------------------------------------------------
chips <- meta[meta$role == "chip" & !is.na(meta$mark) & !is.na(meta$condition), ]
if (nrow(chips) == 0) stop("no ChIP samples with mark and condition in ", opt$meta)

summary_rows <- list()
for (mk in unique(chips$mark)) {
  m <- chips[chips$mark == mk, ]
  if (!opt$ref %in% m$condition) {
    message("Skipping ", mk, ": no samples in reference condition '", opt$ref, "'")
    next
  }
  if (norm == "spikein" && all(is.na(m$spike_factor))) {
    message("Skipping ", mk, ": no spike-in for this antibody (spikein none) - see the library normalization")
    next
  }
  s <- size_factors(m)
  inputs <- unique(m$control)
  trts <- setdiff(c(intersect(cond_order, m$condition), unique(m$condition)), opt$ref)
  for (trt in trts) {
    tag <- paste0(gsub("[^A-Za-z0-9._-]", "_", mk), "_", trt, "_vs_", opt$ref)
    message(mk, ": ", trt, " vs ", opt$ref, " (", opt$readset, " reads, ", s$how, ")")
    title    <- paste0(mk, ": ", trt, " vs ", opt$ref)
    subtitle <- paste0(opt$readset, " reads · normalization: ", s$how)

    for (lvl in c("array", "class")) {
      cnt  <- if (lvl == "array") counts else counts_class
      info <- if (lvl == "array") units else units_class
      res  <- run_de(cnt, info[, c("unit", "chrom", "class", "name", "bp", "n_pieces", "shared")],
                     m, s$sf, opt$ref, trt)
      res$input_log2FC <- input_lfc(cnt, inputs, opt$ref, trt)[res$unit]
      res$log2_enrich_ref <- chip_enrichment(cnt, m, opt$ref)[res$unit]
      res$log2_enrich_trt <- chip_enrichment(cnt, m, trt)[res$unit]
      out <- res
      num <- vapply(out, is.double, logical(1))
      out[num] <- lapply(out[num], signif, digits = 5)
      write.table(out, file.path(opt$outdir, paste0(tag, "_", lvl, ".tsv")),
                  sep = "\t", quote = FALSE, row.names = FALSE)
      if (lvl == "class") plot_heatmap(res, title, subtitle, file.path(opt$outdir, paste0(tag, "_heatmap")))
      if (lvl == "array") {
        plot_forest(res, paste0(title, " · active HOR arrays"), subtitle,
                    file.path(opt$outdir, paste0(tag, "_forest")))
        plot_lfc_by_class(res, title, subtitle, opt$ref, trt, file.path(opt$outdir, paste0(tag, "_lfc_by_class")))
        plot_ma(res, title, subtitle, file.path(opt$outdir, paste0(tag, "_MA")))
        summary_rows[[tag]] <- data.frame(
          mark = mk, contrast = paste(trt, "vs", opt$ref), readset = opt$readset,
          normalization = s$how, arrays_tested = sum(res$tested),
          up = sum(res$padj < alpha & res$log2FC > 0, na.rm = TRUE),
          down = sum(res$padj < alpha & res$log2FC < 0, na.rm = TRUE))
      }
    }
    # Class x condition interaction: the same in every normalization folder by design
    it <- class_interactions(m, opt$ref, trt)
    if (!is.null(it)) {
      it_out <- it
      num <- vapply(it_out, is.double, logical(1))
      it_out[num] <- lapply(it_out[num], signif, digits = 5)
      write.table(it_out, file.path(opt$outdir, paste0(tag, "_class_interaction.tsv")),
                  sep = "\t", quote = FALSE, row.names = FALSE)
      plot_interactions(it, title, subtitle, opt$ref, trt, file.path(opt$outdir, paste0(tag, "_class_interaction")))
    }
    sf_tab <- data.frame(sample = names(s$sf), condition = m$condition[match(names(s$sf), m$sample)],
                         size_factor = signif(s$sf, 5))
    write.table(sf_tab, file.path(opt$outdir, paste0(tag, "_size_factors.tsv")),
                sep = "\t", quote = FALSE, row.names = FALSE)
  }
}
if (length(summary_rows)) {
  write.table(do.call(rbind, summary_rows), file.path(opt$outdir, "summary.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
}
message("Done: ", opt$outdir)
