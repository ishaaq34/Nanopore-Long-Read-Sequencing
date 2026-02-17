#!/usr/bin/env bash
# =============================================================================
# Step 3: Variant Calling from Nanopore Data
# =============================================================================
# Purpose: Call SNVs and structural variants (SVs) from ONT long-read
#          alignments — critical for detecting sarcoma-associated genomic
#          alterations (translocations, large deletions, amplifications).
#
# Tools:
#   - Medaka:   SNV/small indel calling (ONT-optimized, neural network-based)
#   - Sniffles: Structural variant calling from long reads
#   - cuteSV:   Alternative SV caller (included as reference)
#
# Prerequisites: medaka, sniffles2, bcftools
# Input:   results/aligned.sorted.bam, reference.fa
# Output:  results/medaka_variants.vcf, results/structural_variants.vcf
# =============================================================================

set -euo pipefail

BAM_FILE="results/aligned.sorted.bam"
REFERENCE="data/reference.fa"
OUTPUT_DIR="results"
THREADS=4

echo "═══════════════════════════════════════════════════════"
echo "  Step 3: Variant Calling (SNV + SV)"
echo "═══════════════════════════════════════════════════════"
echo ""

mkdir -p "${OUTPUT_DIR}"

# ---------------------------------------------------------------------------
# A. SNV / Small Indel Calling with Medaka
# ---------------------------------------------------------------------------
# Medaka uses neural networks trained on ONT data to achieve high accuracy.
#
# Key parameters:
#   -m r1041_e82_400bps_sup_v5.0.0  : Model matching the basecaller version
#     (adjust based on your flowcell + basecaller configuration)
#   -b 100                          : Batch size for inference
#
# For sarcoma: SNVs in TP53, MDM2, RB1, ATRX are clinically relevant.

echo "── A. SNV Calling with Medaka ──"
echo ""

if command -v medaka &> /dev/null; then
    medaka_variant \
        --bam "${BAM_FILE}" \
        --ref "${REFERENCE}" \
        --out_dir "${OUTPUT_DIR}/medaka_output" \
        --model r1041_e82_400bps_sup_v5.0.0 \
        --batch_size 100 \
        --threads ${THREADS}

    # Filter for high-quality variants
    if [ -f "${OUTPUT_DIR}/medaka_output/medaka.vcf" ]; then
        bcftools filter \
            -i 'QUAL>=20' \
            "${OUTPUT_DIR}/medaka_output/medaka.vcf" \
            > "${OUTPUT_DIR}/medaka_variants_filtered.vcf"

        N_SNVS=$(grep -cv "^#" "${OUTPUT_DIR}/medaka_variants_filtered.vcf" || echo 0)
        echo "Medaka: ${N_SNVS} high-quality variants called"
    fi
else
    echo "Medaka not installed. Install with: pip install medaka"
    echo "   Skipping SNV calling..."
    echo ""
    echo "   Example command (for reference):"
    echo "   medaka_variant --bam aligned.sorted.bam --ref reference.fa \\"
    echo "     --model r1041_e82_400bps_sup_v5.0.0 --out_dir medaka_output"
fi

# ---------------------------------------------------------------------------
# B. Structural Variant Calling with Sniffles2
# ---------------------------------------------------------------------------
# Sniffles2 is the gold standard for SV calling from long reads.
# It detects: deletions, insertions, duplications, inversions, translocations
#
# Sarcoma relevance:
#   - Ewing sarcoma: t(11;22) EWSR1-FLI1 translocation
#   - Synovial sarcoma: t(X;18) SS18-SSX fusion
#   - Myxoid liposarcoma: t(12;16) FUS-DDIT3 fusion
#   - UPS: Complex karyotype with many SVs

echo ""
echo "── B. Structural Variant Calling with Sniffles2 ──"
echo ""

if command -v sniffles &> /dev/null; then
    sniffles \
        --input "${BAM_FILE}" \
        --reference "${REFERENCE}" \
        --vcf "${OUTPUT_DIR}/structural_variants.vcf" \
        --threads ${THREADS} \
        --minsvlen 50 \
        --minsupport 3

    N_SVS=$(grep -cv "^#" "${OUTPUT_DIR}/structural_variants.vcf" || echo 0)
    echo "Sniffles2: ${N_SVS} structural variants called"

    # Summarize SV types
    echo ""
    echo "SV Type Summary:"
    grep -v "^#" "${OUTPUT_DIR}/structural_variants.vcf" \
        | grep -oP 'SVTYPE=\K[^;]+' \
        | sort | uniq -c | sort -rn || true
else
    echo "Sniffles not installed. Install with: conda install -c bioconda sniffles"
    echo "   Skipping SV calling..."
    echo ""
    echo "   Example command (for reference):"
    echo "   sniffles --input aligned.sorted.bam --vcf structural_variants.vcf \\"
    echo "     --minsvlen 50 --minsupport 3"
fi

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
echo ""
echo "═══════════════════════════════════════════════════════"
echo "  Variant Calling Complete"
echo "═══════════════════════════════════════════════════════"
echo "  Outputs in: ${OUTPUT_DIR}/"
echo ""
echo "  Next step: Rscript 04_analysis_summary.R"
echo "═══════════════════════════════════════════════════════"
