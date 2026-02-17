#!/usr/bin/env bash
# =============================================================================
# Step 1: Read QC with NanoPlot
# =============================================================================
# Purpose: Quality assessment of Nanopore long reads.
#          NanoPlot generates comprehensive QC reports including:
#            - Read length distribution
#            - Quality score distribution
#            - Read length vs quality scatter
#            - Yield over time
#
# Prerequisites: NanoPlot (pip install NanoPlot)
# Input:   data/sim_nanopore_reads.fastq
# Output:  results/nanoplot_summary/
# =============================================================================

set -euo pipefail

INPUT_FASTQ="data/sim_nanopore_reads.fastq"
OUTPUT_DIR="results/nanoplot_summary"

echo "═══════════════════════════════════════════════════════"
echo "  Step 1: Nanopore Read QC with NanoPlot"
echo "═══════════════════════════════════════════════════════"
echo ""

# ---------------------------------------------------------------------------
# 1. Check input exists
# ---------------------------------------------------------------------------
if [ ! -f "${INPUT_FASTQ}" ]; then
    echo "Error: ${INPUT_FASTQ} not found."
    echo "   Run 'python generate_sim_reads.py' first."
    exit 1
fi

READ_COUNT=$(grep -c "^@sarcoma" "${INPUT_FASTQ}" || echo "0")
echo "Input: ${INPUT_FASTQ} (${READ_COUNT} reads)"

# ---------------------------------------------------------------------------
# 2. Run NanoPlot
# ---------------------------------------------------------------------------
echo ""
echo "Running NanoPlot..."

mkdir -p "${OUTPUT_DIR}"

# NanoPlot command with recommended settings for ONT data
# --fastq          : Input format
# --loglength      : Log-scale for read length (better for ONT)
# --plots          : Generate all available plot types
# --N50            : Report N50 statistic
# --title          : Title for the report
# --color          : Color scheme
NanoPlot \
    --fastq "${INPUT_FASTQ}" \
    --outdir "${OUTPUT_DIR}" \
    --loglength \
    --plots hex dot \
    --N50 \
    --title "Sarcoma Nanopore Sequencing QC" \
    --color "#E63946" \
    --threads 4

echo ""
echo "NanoPlot QC complete"
echo "Report: ${OUTPUT_DIR}/NanoPlot-report.html"
echo ""

# ---------------------------------------------------------------------------
# 3. Quick summary from NanoPlot stats
# ---------------------------------------------------------------------------
if [ -f "${OUTPUT_DIR}/NanoStats.txt" ]; then
    echo "── Quick Summary ──────────────────────────────"
    cat "${OUTPUT_DIR}/NanoStats.txt"
    echo "──────────────────────────────────────────────"
fi
