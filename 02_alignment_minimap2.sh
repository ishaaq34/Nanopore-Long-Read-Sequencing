#!/usr/bin/env bash
# =============================================================================
# Step 2: Alignment with minimap2
# =============================================================================
# Purpose: Align Nanopore long reads to a reference genome using minimap2,
#          the standard aligner for ONT data.
#
# Why minimap2?
#   - Designed for noisy long reads (ONT error rate ~5-10%)
#   - Supports splice-aware alignment (-ax splice for RNA)
#   - Much faster than BWA-MEM for long reads
#   - Handles structural variant signatures
#
# Prerequisites: minimap2, samtools
# Input:   data/sim_nanopore_reads.fastq, reference genome (FASTA)
# Output:  results/aligned.sorted.bam, results/aligned.sorted.bam.bai
#          results/alignment_stats.txt
# =============================================================================

set -euo pipefail

INPUT_FASTQ="data/sim_nanopore_reads.fastq"
REFERENCE="data/reference.fa"          # User should provide or download
OUTPUT_DIR="results"
THREADS=4

echo "═══════════════════════════════════════════════════════"
echo "  Step 2: Alignment with minimap2"
echo "═══════════════════════════════════════════════════════"
echo ""

mkdir -p "${OUTPUT_DIR}"

# ---------------------------------------------------------------------------
# 1. Check prerequisites
# ---------------------------------------------------------------------------
for tool in minimap2 samtools; do
    if ! command -v ${tool} &> /dev/null; then
        echo "${tool} not found. Install with:"
        echo "   conda install -c bioconda ${tool}"
        exit 1
    fi
done

echo "minimap2 version: $(minimap2 --version)"
echo "samtools version: $(samtools --version | head -1)"
echo ""

# ---------------------------------------------------------------------------
# 2. Align with minimap2
# ---------------------------------------------------------------------------
# Preset explanations:
#   -ax map-ont : ONT genomic reads (handles ~10% error rate)
#   -ax splice  : ONT direct RNA-seq (use for transcriptomic long reads)
#   -ax map-hifi: PacBio HiFi reads
#
# Additional flags:
#   --MD         : Include MD tag for SNP/indel calling
#   --cs=long    : Difference string for variant analysis
#   -Y           : Use soft clipping for supplementary alignments

echo "Aligning reads to reference..."
echo "  Preset: map-ont (Oxford Nanopore genomic)"
echo "  Threads: ${THREADS}"

minimap2 \
    -ax map-ont \
    --MD \
    --cs=long \
    -Y \
    -t ${THREADS} \
    "${REFERENCE}" \
    "${INPUT_FASTQ}" \
    2> "${OUTPUT_DIR}/minimap2.log" \
| samtools sort \
    -@ ${THREADS} \
    -o "${OUTPUT_DIR}/aligned.sorted.bam"

echo "Alignment complete"

# ---------------------------------------------------------------------------
# 3. Index the BAM file
# ---------------------------------------------------------------------------
echo "Indexing BAM file..."
samtools index "${OUTPUT_DIR}/aligned.sorted.bam"
echo "BAM index created"

# ---------------------------------------------------------------------------
# 4. Generate alignment statistics
# ---------------------------------------------------------------------------
echo ""
echo "Generating alignment statistics..."

# Flagstat: mapping rate overview
samtools flagstat "${OUTPUT_DIR}/aligned.sorted.bam" \
    > "${OUTPUT_DIR}/alignment_stats.txt"

# Idxstats: per-chromosome read counts
samtools idxstats "${OUTPUT_DIR}/aligned.sorted.bam" \
    > "${OUTPUT_DIR}/idxstats.txt"

# Coverage depth statistics
samtools coverage "${OUTPUT_DIR}/aligned.sorted.bam" \
    > "${OUTPUT_DIR}/coverage.txt" 2>/dev/null || true

echo ""
echo "── Alignment Summary ─────────────────────────────"
cat "${OUTPUT_DIR}/alignment_stats.txt"
echo "─────────────────────────────────────────────────"

echo ""
echo "Output files:"
echo "   ${OUTPUT_DIR}/aligned.sorted.bam"
echo "   ${OUTPUT_DIR}/aligned.sorted.bam.bai"
echo "   ${OUTPUT_DIR}/alignment_stats.txt"
echo "   ${OUTPUT_DIR}/idxstats.txt"
