#!/usr/bin/env Rscript
# =============================================================================
# Step 4: Nanopore Analysis Summary & Visualization
# =============================================================================
# Purpose: Parse read statistics from the simulated Nanopore data and
#          generate publication-ready summary plots in R.
#
# Input:   data/read_stats.csv
# Output:  results/read_length_dist.pdf, results/quality_dist.pdf,
#          results/length_vs_quality.pdf
# =============================================================================

library(ggplot2)
library(dplyr)
library(viridis)

cat("═══════════════════════════════════════════════════════\n")
cat("  Step 4: Nanopore Analysis Summary\n")
cat("═══════════════════════════════════════════════════════\n\n")

# ---------------------------------------------------------------------------
# 1. Load read statistics
# ---------------------------------------------------------------------------
stats <- read.csv("data/read_stats.csv", stringsAsFactors = FALSE)

cat(sprintf("Total reads: %d\n", nrow(stats)))
cat(sprintf(
    "Total bases: %s bp (%.1f Mb)\n",
    format(sum(stats$length), big.mark = ","),
    sum(stats$length) / 1e6
))
cat(sprintf(
    "Mean read length: %s bp\n",
    format(round(mean(stats$length)), big.mark = ",")
))
cat(sprintf(
    "Median read length: %s bp\n",
    format(round(median(stats$length)), big.mark = ",")
))
cat(sprintf("N50: %s bp\n", format(round({
    sorted_lens <- sort(stats$length, decreasing = TRUE)
    cumsum_lens <- cumsum(sorted_lens)
    sorted_lens[which(cumsum_lens >= sum(sorted_lens) / 2)[1]]
}), big.mark = ",")))
cat(sprintf("Mean quality: Q%.1f\n", mean(stats$mean_quality)))

dir.create("results", showWarnings = FALSE)

# ---------------------------------------------------------------------------
# 2. Read Length Distribution
# ---------------------------------------------------------------------------
p_length <- ggplot(stats, aes(x = length / 1000)) +
    geom_histogram(
        bins = 50,
        fill = "#264653",
        color = "white",
        alpha = 0.9
    ) +
    geom_vline(
        xintercept = median(stats$length) / 1000,
        linetype = "dashed", color = "#E76F51", size = 1
    ) +
    annotate("text",
        x = median(stats$length) / 1000 + 2,
        y = max(hist(stats$length / 1000, breaks = 50, plot = FALSE)$counts) * 0.9,
        label = sprintf("Median: %s bp", format(round(median(stats$length)), big.mark = ",")),
        color = "#E76F51", fontface = "bold", hjust = 0
    ) +
    labs(
        title = "Nanopore Read Length Distribution — Sarcoma Sequencing",
        x = "Read Length (kb)",
        y = "Number of Reads"
    ) +
    theme_minimal() +
    theme(
        plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
        panel.grid.minor = element_blank()
    )

pdf("results/read_length_dist.pdf", width = 8, height = 5)
print(p_length)
dev.off()
cat("\nSaved: results/read_length_dist.pdf\n")

# ---------------------------------------------------------------------------
# 3. Quality Score Distribution
# ---------------------------------------------------------------------------
p_qual <- ggplot(stats, aes(x = mean_quality)) +
    geom_histogram(
        bins = 40,
        fill = "#2A9D8F",
        color = "white",
        alpha = 0.9
    ) +
    geom_vline(
        xintercept = mean(stats$mean_quality),
        linetype = "dashed", color = "#E63946", size = 1
    ) +
    labs(
        title = "Nanopore Read Quality Distribution",
        x = "Mean Phred Quality Score",
        y = "Number of Reads"
    ) +
    theme_minimal() +
    theme(
        plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
        panel.grid.minor = element_blank()
    )

pdf("results/quality_dist.pdf", width = 8, height = 5)
print(p_qual)
dev.off()
cat("Saved: results/quality_dist.pdf\n")

# ---------------------------------------------------------------------------
# 4. Read Length vs. Quality (scatter)
# ---------------------------------------------------------------------------
p_scatter <- ggplot(stats, aes(x = length / 1000, y = mean_quality)) +
    geom_point(alpha = 0.3, size = 1, color = "#264653") +
    geom_smooth(method = "loess", color = "#E76F51", se = TRUE, alpha = 0.2) +
    labs(
        title = "Read Length vs. Quality Score",
        x = "Read Length (kb)",
        y = "Mean Quality (Phred)"
    ) +
    theme_minimal() +
    theme(
        plot.title = element_text(face = "bold", hjust = 0.5, size = 14)
    )

pdf("results/length_vs_quality.pdf", width = 8, height = 5)
print(p_scatter)
dev.off()
cat("Saved: results/length_vs_quality.pdf\n")

# ---------------------------------------------------------------------------
# 5. Cumulative yield plot
# ---------------------------------------------------------------------------
stats_sorted <- stats %>% arrange(desc(length))
stats_sorted$cumulative_bases <- cumsum(stats_sorted$length)

p_yield <- ggplot(stats_sorted, aes(
    x = seq_len(nrow(stats_sorted)),
    y = cumulative_bases / 1e6
)) +
    geom_line(color = "#457B9D", size = 1) +
    labs(
        title = "Cumulative Sequencing Yield",
        x = "Number of Reads (sorted by length)",
        y = "Cumulative Yield (Mb)"
    ) +
    theme_minimal() +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 14))

pdf("results/cumulative_yield.pdf", width = 8, height = 5)
print(p_yield)
dev.off()
cat("Saved: results/cumulative_yield.pdf\n")

cat("\nNanopore analysis summary complete\n")
