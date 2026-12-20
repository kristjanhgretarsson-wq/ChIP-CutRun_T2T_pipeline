#!/usr/bin/env Rscript
# =============================================================================
# plot_qc.R - one overview figure of qc/qc_summary.tsv
#   panels: % pairs kept, % aligned, % duplicate, % S2 spike-in, % K-MetStat, fragments (M), % unique
#   one bar per sample, coloured by condition, inputs drawn lighter
#
# Arguments (key=value): qc, out_prefix, conditions (comma-separated, reference first)
# =============================================================================

suppressPackageStartupMessages(library(ggplot2))

opt <- list(qc = "", out_prefix = "qc_overview", conditions = "")
for (a in commandArgs(trailingOnly = TRUE)) {
  key <- sub("=.*$", "", a)
  if (!key %in% names(opt)) stop("unknown argument: ", key)
  opt[[key]] <- sub("^[^=]*=", "", a)
}

qc <- read.delim(opt$qc, stringsAsFactors = FALSE, na.strings = c("NA", ""))
conds <- if (nzchar(opt$conditions)) strsplit(opt$conditions, ",", fixed = TRUE)[[1]] else unique(qc$condition)
conds <- c(conds, setdiff(unique(qc$condition), conds))

# Sample order: antibodies (inputs last), condition, replicate
qc$is_input <- tolower(qc$antibody) == "input"
qc <- qc[order(qc$is_input, match(qc$antibody, unique(qc$antibody)),
               match(qc$condition, conds), qc$replicate), ]
qc$name <- factor(qc$name, levels = rev(qc$name))
qc$condition <- factor(qc$condition, levels = conds)

metrics <- list(
  pct_pairs_kept   = "Pairs kept after trimming (%)",
  pct_aligned      = "Aligned (%)",
  pct_duplicate    = "Duplicates (%)",
  pct_spikein      = "S2 spike-in fragments (%)",
  pct_kmetstat     = "K-MetStat barcode reads (% of reads)",
  fragments_all    = "Human fragments, all (M)",
  fragments_unique = "Human fragments, MAPQ filtered (M)",
  pct_unique       = "Unique among all (%)",
  fragments_kmer   = "Human fragments, single-copy k-mer (M)",
  pct_kmer         = "Single-copy k-mer among all (%)"
)
long <- do.call(rbind, lapply(names(metrics), function(m) {
  if (!m %in% names(qc) || all(is.na(qc[[m]]))) return(NULL)
  v <- qc[[m]]
  if (grepl("^fragments", m)) v <- v / 1e6
  data.frame(name = qc$name, condition = qc$condition, is_input = qc$is_input,
             metric = metrics[[m]], value = v, stringsAsFactors = FALSE)
}))
long$metric <- factor(long$metric, levels = unlist(metrics))
long$label <- ifelse(is.na(long$value), "",
                     ifelse(long$value >= 100, sprintf("%.0f", long$value), sprintf("%.1f", long$value)))

palette8 <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100",
              "#e87ba4", "#008300", "#4a3aa7", "#e34948")
fill_values <- if (length(conds) <= 8) setNames(palette8[seq_along(conds)], conds) else NULL

p <- ggplot(long, aes(x = value, y = name)) +
  geom_col(aes(fill = condition, alpha = is_input), width = 0.7, na.rm = TRUE) +
  geom_text(aes(label = label), hjust = -0.15, size = 2.8, colour = "#52514e", na.rm = TRUE,
            show.legend = FALSE) +
  facet_wrap(~metric, scales = "free_x", ncol = 4) +
  scale_alpha_manual(values = c(`FALSE` = 1, `TRUE` = 0.45), labels = c("ChIP", "input"), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(x = NULL, y = NULL, fill = "Condition", title = "Sequencing, alignment and spike-in QC") +
  theme_classic(base_size = 10) +
  theme(axis.text = element_text(colour = "#52514e"),
        axis.line = element_line(colour = "#c3c2b7", linewidth = 0.3),
        axis.ticks = element_line(colour = "#c3c2b7", linewidth = 0.3),
        panel.grid.major.x = element_line(colour = "#e1e0d9", linewidth = 0.25),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold", colour = "#0b0b0b"),
        plot.title = element_text(face = "bold"),
        legend.position = "top", legend.justification = "left")
if (!is.null(fill_values)) p <- p + scale_fill_manual(values = fill_values)

n_panels <- length(unique(long$metric))
w <- 3 + 2.6 * min(4, n_panels)
h <- 1.6 + ceiling(n_panels / 4) * (0.6 + 0.18 * nrow(qc))
for (ext in c("pdf", "png")) ggsave(paste0(opt$out_prefix, ".", ext), p, width = w, height = h, dpi = 300)
message("Wrote ", opt$out_prefix, ".{pdf,png}")
