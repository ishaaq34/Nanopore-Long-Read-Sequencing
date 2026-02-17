#!/usr/bin/env python3
"""
Generate Simulated Nanopore Long-Read FASTQ Data
=================================================
Purpose: Create a lightweight synthetic FASTQ file that mimics Oxford Nanopore
         Technology read characteristics (variable length, Q-score distribution).

Output:  data/sim_nanopore_reads.fastq
         data/read_stats.csv

The simulated reads represent a small region of a sarcoma tumor genome with:
  - Variable read lengths (500 bp – 50,000 bp, log-normal distribution)
  - Nanopore-like quality scores (mean ~Q10–Q15)
  - 1000 reads total (kept small for portability)
"""

import os
import random
import csv

random.seed(42)

# ---- Parameters ----
N_READS = 1000
MIN_LEN = 500
MEAN_LEN = 5000
MAX_LEN = 50000
MEAN_QUAL = 12  # Mean Phred quality score
BASES = "ACGT"

# ---- Helper Functions ----

def generate_read_length():
    """Sample read length from a log-normal distribution (typical of Nanopore)."""
    length = int(random.lognormvariate(mu=8.5, sigma=0.8))
    return max(MIN_LEN, min(MAX_LEN, length))


def generate_sequence(length):
    """Generate a random DNA sequence."""
    return ''.join(random.choices(BASES, k=length))


def generate_quality_string(length, mean_q=MEAN_QUAL):
    """
    Generate Phred+33 quality scores.
    Nanopore reads typically have Q7–Q20 with a mean around Q10–Q15.
    """
    quals = []
    for _ in range(length):
        q = int(random.gauss(mean_q, 3))
        q = max(2, min(30, q))  # Clamp to reasonable range
        quals.append(chr(q + 33))  # Phred+33 encoding
    return ''.join(quals)


# ---- Main ----

os.makedirs("data", exist_ok=True)

print(f"Generating {N_READS} simulated Nanopore reads...")

read_stats = []

with open("data/sim_nanopore_reads.fastq", "w") as fq:
    for i in range(1, N_READS + 1):
        read_len = generate_read_length()
        seq      = generate_sequence(read_len)
        qual     = generate_quality_string(read_len)

        # FASTQ format: 4 lines per read
        read_id = f"@sarcoma_read_{i:05d} length={read_len} ch=42 start_time=2026-01-15T10:{i%60:02d}:00Z"
        fq.write(f"{read_id}\n{seq}\n+\n{qual}\n")

        read_stats.append({
            "read_id": f"sarcoma_read_{i:05d}",
            "length": read_len,
            "mean_quality": round(sum(ord(c) - 33 for c in qual) / read_len, 2)
        })

# Save read statistics
with open("data/read_stats.csv", "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=["read_id", "length", "mean_quality"])
    writer.writeheader()
    writer.writerows(read_stats)

# Summary
lengths = [r["length"] for r in read_stats]
quals   = [r["mean_quality"] for r in read_stats]

print(f"Saved: data/sim_nanopore_reads.fastq")
print(f"Saved: data/read_stats.csv")
print(f"   Reads:       {N_READS}")
print(f"   Length range: {min(lengths):,} – {max(lengths):,} bp")
print(f"   Mean length:  {sum(lengths)//N_READS:,} bp")
print(f"   Mean quality: Q{sum(quals)/N_READS:.1f}")
print(f"   Total bases:  {sum(lengths):,} bp ({sum(lengths)/1e6:.1f} Mb)")
