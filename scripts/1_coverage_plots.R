# ========================
# GRAY COVERAGE QC BY BATCH (ported from 00-pmbb/somatic/scripts/0c_coverage_plots.R)
# Input: scripts/1_coverage_summary.sh output (copy qc/coverage/ down from LPC)
#   1. per sample : % target >= Nx, by batch + mean depth histogram w/ MAD cutoff
#   2. per gene   : mean depth per sample, by batch (genes ordered by overall median)
#   3. per gene   : same, normalized to each sample's mean depth -> gene-specific (capture/GC) batch differences
#   4. per gene   : log2(batch median / all-sample median) of normalized depth, outliers labelled
# ========================
library(here)
library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)

qc_dir   <- here("qc", "coverage")
plot_dir <- here("figures", "coverage")
dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)
date_tag <- format(Sys.Date(), "%Y%m%d")

LOG2_FLAG <- 0.5   # label genes whose batch median is >= ~1.4x off the all-sample median

# ---- data ----
smry <- fread(file.path(qc_dir, "all_samples.summary.tsv"), colClasses = list(character = c("sample", "batch")))
gene <- fread(file.path(qc_dir, "all_samples.per_gene.tsv"), colClasses = list(character = c("sample", "batch"))) |>
  left_join(select(smry, sample, sample_mean_depth = mean_depth), by = "sample") |>
  mutate(norm_depth = mean_depth / sample_mean_depth)

table(smry$batch, useNA = "ifany")
cat("samples w/ per-gene output:", n_distinct(gene$sample), " genes:", n_distinct(gene$gene), "\n")
summary(smry$mean_depth)

pct_cols <- grep("^pct_ge_", names(smry), value = TRUE)

# genes ordered by overall median depth (lowest at the bottom)
gene_order <- gene |> group_by(gene) |> summarise(m = median(mean_depth)) |> arrange(m) |> pull(gene)
gene <- gene |> mutate(gene = factor(gene, levels = gene_order))
tall <- max(8, length(gene_order) * 0.03 * (n_distinct(gene$batch) + 1))   # inches; one row per gene

# ---- 1. per sample ----
smry_long <- smry |>
  select(sample, batch, all_of(pct_cols)) |>
  pivot_longer(-c(sample, batch), names_to = "metric") |>
  mutate(metric = factor(metric, levels = pct_cols))

p1 <- ggplot(smry_long, aes(batch, value, colour = batch)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 1, alpha = 0.6) +
  facet_wrap(~metric, nrow = 1) +
  labs(x = NULL, y = "% target bp", title = "Per-sample coverage over targets, by batch") +
  theme_bw() + theme(legend.position = "none")
ggsave(file.path(plot_dir, paste0(date_tag, "_sample_coverage_by_batch.pdf")), p1, width = 1.5 * (length(pct_cols) + 1), height = 4)

# mean depth histogram with MAD-based low outlier cutoff
mad_cutoff <- median(smry$mean_depth) - 3 * mad(smry$mean_depth)
p_hist <- ggplot(smry, aes(mean_depth, fill = batch)) +
  geom_histogram(bins = 30, alpha = 0.6, position = "identity") +
  geom_vline(xintercept = mad_cutoff, linetype = 2, colour = "red") +
  labs(x = "mean depth", y = "samples", fill = NULL,
       title = paste0("Mean depth (MAD outlier cutoff = ", round(mad_cutoff), ")")) +
  theme_bw()
ggsave(file.path(plot_dir, paste0(date_tag, "_mean_depth_histogram.pdf")), p_hist, width = 6, height = 4)
smry |> filter(mean_depth < mad_cutoff) |> select(sample, batch, mean_depth)

# ---- 2/3. per gene, raw and normalized ----
gene_box <- function(y, xlab, title, ref = NULL) {
  ggplot(gene, aes(x = .data[[y]], y = gene, fill = batch)) +
    { if (!is.null(ref)) geom_vline(xintercept = ref, linetype = 2, colour = "grey50") } +
    geom_boxplot(outlier.size = 0.3, linewidth = 0.2, position = position_dodge(preserve = "single")) +
    labs(x = xlab, y = NULL, title = title) +
    theme_bw() + theme(axis.text.y = element_text(size = 5), legend.position = "top")
}
ggsave(file.path(plot_dir, paste0(date_tag, "_gene_depth_by_batch.pdf")),
       gene_box("mean_depth", "mean depth", "Per-gene mean depth per sample, by batch"),
       width = 8, height = tall, limitsize = FALSE)
ggsave(file.path(plot_dir, paste0(date_tag, "_gene_norm_depth_by_batch.pdf")),
       gene_box("norm_depth", "gene mean depth / sample mean depth",
                "Per-gene depth relative to the sample's overall depth, by batch", ref = 1),
       width = 8, height = tall, limitsize = FALSE)

# ---- 4. gene-specific batch shift ----
shift <- gene |>
  group_by(gene) |> mutate(all_med = median(norm_depth, na.rm = TRUE)) |>
  group_by(gene, batch, all_med) |>
  summarise(n = n(), batch_med = median(norm_depth, na.rm = TRUE), .groups = "drop") |>
  mutate(log2_shift = log2(batch_med / all_med))

p4 <- ggplot(shift, aes(gene, log2_shift, colour = batch)) +
  geom_hline(yintercept = c(-LOG2_FLAG, 0, LOG2_FLAG), linetype = c(2, 1, 2), colour = "grey60") +
  geom_point(size = 1, position = position_dodge(width = 0.6)) +
  geom_text_repel(data = filter(shift, abs(log2_shift) >= LOG2_FLAG), aes(label = gene),
                  size = 2.5, max.overlaps = 30, show.legend = FALSE) +
  labs(x = "gene (ordered by overall median depth)", y = "log2(batch median / all-sample median)",
       title = "Gene-specific depth shift by batch (normalized depth)") +
  theme_bw() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "top")
ggsave(file.path(plot_dir, paste0(date_tag, "_gene_shift_by_batch.pdf")), p4, width = 11, height = 5)

fwrite(shift, file.path(plot_dir, paste0(date_tag, "_gene_shift_by_batch.tsv")), sep = "\t")
shift |> filter(abs(log2_shift) >= LOG2_FLAG) |> arrange(desc(abs(log2_shift)))
