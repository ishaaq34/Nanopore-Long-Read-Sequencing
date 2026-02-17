# Module 3: Nanopore Long-Read Sequencing Analysis

## Overview

This module demonstrates an **Oxford Nanopore Technology (ONT) long-read sequencing** analysis pipeline — from read QC through alignment to structural variant detection, applied to sarcoma genomic data.

## Workflow

```
generate_sim_reads.py → 01_qc_nanoplot.sh → 02_alignment_minimap2.sh → 03_variant_calling.sh → 04_analysis_summary.R
```

| Step | Script | Description |
|------|--------|-------------|
| 0 | `generate_sim_reads.py` | Generate synthetic Nanopore-like FASTQ reads |
| 1 | `01_qc_nanoplot.sh` | Read QC with NanoPlot (length, quality distributions) |
| 2 | `02_alignment_minimap2.sh` | Align to reference with minimap2 + samtools |
| 3 | `03_variant_calling.sh` | SV/SNV calling with Medaka & Sniffles |
| 4 | `04_analysis_summary.R` | Parse stats and generate summary visualizations in R |

## Key Concepts

- **Long-read advantages**: Detection of structural variants, fusion genes, and complex rearrangements common in sarcomas
- **Error profiles**: ONT reads have ~5–10% raw error rate, requiring specialized alignment (minimap2) and variant callers
- **Basecalling**: Covered conceptually (Guppy/Dorado); simulated FASTQ bypasses this step

## How to Run

```bash
# Generate synthetic reads
python generate_sim_reads.py

# QC (requires NanoPlot)
bash 01_qc_nanoplot.sh

# Alignment (requires minimap2, samtools)
bash 02_alignment_minimap2.sh

# Variant calling (requires medaka/sniffles)
bash 03_variant_calling.sh

# Summary plots (requires R)
Rscript 04_analysis_summary.R
```

> **Note**: Steps 1–3 require Nanopore-specific tools installed. The scripts are fully documented for reference even without installation.

## Expected Outputs

- `results/nanoplot_summary/` — QC report with read length histograms
- `results/aligned.sorted.bam` — Sorted alignment
- `results/variants.vcf` — Called variants
- `results/read_length_dist.pdf` — Read length distribution plot

## Key Tools

`NanoPlot`, `minimap2`, `samtools`, `Medaka`, `Sniffles`, `R/ggplot2`
