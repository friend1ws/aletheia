"""
Generate simulated tumor/normal FASTQ test data for mutation calling benchmarks.

Uses wgsim for base read generation, then applies realistic Illumina error
profiles as post-processing:
  - R2 has higher overall error rate than R1
  - Error rate increases toward the 3' end of each read
  - Quality scores reflect the position-dependent error rate

Produces:
  test_data/reference.fa            - Random reference genome (1 Mb)
  test_data/true_mutations.vcf      - Ground truth somatic mutations (50 SNVs)
  test_data/tumor_test_1.fastq      - Simulated tumor reads R1 (~30x)
  test_data/tumor_test_2.fastq      - Simulated tumor reads R2 (~30x)
  test_data/normal_test_1.fastq     - Simulated normal reads R1 (~30x)
  test_data/normal_test_2.fastq     - Simulated normal reads R2 (~30x)

Usage:
    python generate_test_data.py
"""

import math
import os
import random
import subprocess

# ---------------------------------------------------------------------------
# Parameters
# ---------------------------------------------------------------------------

SEED = 42
GENOME_LEN = 1_000_000
NUM_MUTATIONS = 50
READ_LEN = 150
FRAGMENT_SIZE = 300
FRAGMENT_SD = 50
COVERAGE = 30
TUMOR_VAF = 0.5
CHROM = "chr_sim"
OUTPUT_DIR = os.path.dirname(os.path.abspath(__file__))

BASES = "ACGT"

# wgsim base error rate (kept low; realistic errors added in post-processing)
WGSIM_ERROR_RATE = 0.001

# Illumina-like error profile parameters
R1_BASE_ERROR = 0.002      # R1 base error rate at position 0
R2_BASE_ERROR = 0.005      # R2 base error rate at position 0
END_ERROR_MULTIPLIER = 5.0  # error rate multiplier at the last position


def run(cmd):
    print(f"  $ {cmd}")
    subprocess.run(cmd, shell=True, check=True)


# ---------------------------------------------------------------------------
# Post-processing: apply strand-specific, position-dependent errors
# ---------------------------------------------------------------------------

def position_error_rate(pos, read_len, base_rate, end_multiplier):
    """Error rate that increases linearly from base_rate to base_rate * end_multiplier."""
    frac = pos / max(read_len - 1, 1)
    return base_rate * (1.0 + frac * (end_multiplier - 1.0))


def error_rate_to_phred(err):
    """Convert error probability to Phred quality score (capped at 2..40)."""
    if err <= 0:
        return 40
    q = -10 * math.log10(err)
    return max(2, min(40, int(q + 0.5)))


def apply_error_profile(input_fastq, output_fastq, base_error, end_multiplier, rng):
    """
    Re-process a FASTQ file:
      - Add position-dependent substitution errors
      - Rewrite quality scores to reflect the actual error rate at each position
    """
    with open(input_fastq) as fin, open(output_fastq, "w") as fout:
        while True:
            header = fin.readline()
            if not header:
                break
            seq = fin.readline().rstrip("\n")
            plus = fin.readline()
            fin.readline()  # skip original quality line

            new_seq = list(seq)
            new_qual = []
            for i, base in enumerate(new_seq):
                err = position_error_rate(i, len(seq), base_error, end_multiplier)
                if base in BASES and rng.random() < err:
                    new_seq[i] = rng.choice([b for b in BASES if b != base])
                phred = error_rate_to_phred(err)
                new_qual.append(chr(phred + 33))

            fout.write(header)
            fout.write("".join(new_seq) + "\n")
            fout.write(plus)
            fout.write("".join(new_qual) + "\n")


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    random.seed(SEED)
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    ref_path = os.path.join(OUTPUT_DIR, "reference.fa")
    tumor_ref_path = os.path.join(OUTPUT_DIR, "tumor_reference.fa")
    vcf_path = os.path.join(OUTPUT_DIR, "true_mutations.vcf")

    # ----- 1. Generate random reference genome -----
    print("Generating reference genome...")
    ref_seq = "".join(random.choice(BASES) for _ in range(GENOME_LEN))
    with open(ref_path, "w") as f:
        f.write(f">{CHROM}\n")
        for i in range(0, len(ref_seq), 80):
            f.write(ref_seq[i:i+80] + "\n")

    # ----- 2. Introduce somatic mutations -----
    print(f"Introducing {NUM_MUTATIONS} somatic SNVs...")
    margin = READ_LEN + FRAGMENT_SIZE
    positions = sorted(random.sample(range(margin, GENOME_LEN - margin), NUM_MUTATIONS))
    mutations = []
    tumor_seq = list(ref_seq)
    for pos in positions:
        ref_base = ref_seq[pos]
        alt_base = random.choice([b for b in BASES if b != ref_base])
        tumor_seq[pos] = alt_base
        mutations.append((pos, ref_base, alt_base))
    tumor_seq = "".join(tumor_seq)

    with open(tumor_ref_path, "w") as f:
        f.write(f">{CHROM}\n")
        for i in range(0, len(tumor_seq), 80):
            f.write(tumor_seq[i:i+80] + "\n")

    with open(vcf_path, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write(f"##reference=reference.fa\n")
        f.write('##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description="Somatic mutation">\n')
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for pos, ref_base, alt_base in mutations:
            f.write(f"{CHROM}\t{pos + 1}\t.\t{ref_base}\t{alt_base}\t.\tPASS\tSOMATIC\n")
    print(f"  Written {len(mutations)} mutations to {vcf_path}")

    # ----- 3. Index references -----
    run(f"samtools faidx {ref_path}")
    run(f"samtools faidx {tumor_ref_path}")

    # ----- 4. Generate reads with wgsim (low base error) -----
    num_read_pairs = int(GENOME_LEN * COVERAGE / (2 * READ_LEN))
    half_pairs = num_read_pairs // 2

    # Normal
    raw_normal_r1 = os.path.join(OUTPUT_DIR, "raw_normal_1.fastq")
    raw_normal_r2 = os.path.join(OUTPUT_DIR, "raw_normal_2.fastq")
    print(f"Generating normal reads ({num_read_pairs} pairs, ~{COVERAGE}x)...")
    run(
        f"wgsim -S {SEED} -N {num_read_pairs} "
        f"-1 {READ_LEN} -2 {READ_LEN} "
        f"-d {FRAGMENT_SIZE} -s {FRAGMENT_SD} "
        f"-e {WGSIM_ERROR_RATE} -r 0 -R 0 "
        f"{ref_path} {raw_normal_r1} {raw_normal_r2}"
    )

    # Tumor (mutant haplotype)
    raw_tumor_mut_r1 = os.path.join(OUTPUT_DIR, "raw_tumor_mut_1.fastq")
    raw_tumor_mut_r2 = os.path.join(OUTPUT_DIR, "raw_tumor_mut_2.fastq")
    print(f"Generating tumor reads (mutant haplotype, {half_pairs} pairs)...")
    run(
        f"wgsim -S {SEED + 1} -N {half_pairs} "
        f"-1 {READ_LEN} -2 {READ_LEN} "
        f"-d {FRAGMENT_SIZE} -s {FRAGMENT_SD} "
        f"-e {WGSIM_ERROR_RATE} -r 0 -R 0 "
        f"{tumor_ref_path} {raw_tumor_mut_r1} {raw_tumor_mut_r2}"
    )

    # Tumor (reference haplotype)
    raw_tumor_ref_r1 = os.path.join(OUTPUT_DIR, "raw_tumor_ref_1.fastq")
    raw_tumor_ref_r2 = os.path.join(OUTPUT_DIR, "raw_tumor_ref_2.fastq")
    print(f"Generating tumor reads (reference haplotype, {half_pairs} pairs)...")
    run(
        f"wgsim -S {SEED + 2} -N {half_pairs} "
        f"-1 {READ_LEN} -2 {READ_LEN} "
        f"-d {FRAGMENT_SIZE} -s {FRAGMENT_SD} "
        f"-e {WGSIM_ERROR_RATE} -r 0 -R 0 "
        f"{ref_path} {raw_tumor_ref_r1} {raw_tumor_ref_r2}"
    )

    # Merge raw tumor FASTQs
    raw_tumor_r1 = os.path.join(OUTPUT_DIR, "raw_tumor_1.fastq")
    raw_tumor_r2 = os.path.join(OUTPUT_DIR, "raw_tumor_2.fastq")
    for out_fq, fq_a, fq_b in [(raw_tumor_r1, raw_tumor_mut_r1, raw_tumor_ref_r1),
                                 (raw_tumor_r2, raw_tumor_mut_r2, raw_tumor_ref_r2)]:
        with open(out_fq, "w") as out:
            for fq in [fq_a, fq_b]:
                with open(fq) as inp:
                    out.write(inp.read())

    # ----- 5. Apply strand-specific error profile -----
    normal_r1 = os.path.join(OUTPUT_DIR, "normal_test_1.fastq")
    normal_r2 = os.path.join(OUTPUT_DIR, "normal_test_2.fastq")
    tumor_r1 = os.path.join(OUTPUT_DIR, "tumor_test_1.fastq")
    tumor_r2 = os.path.join(OUTPUT_DIR, "tumor_test_2.fastq")

    print("Applying error profile to normal R1...")
    apply_error_profile(raw_normal_r1, normal_r1, R1_BASE_ERROR, END_ERROR_MULTIPLIER, random.Random(SEED + 10))
    print("Applying error profile to normal R2...")
    apply_error_profile(raw_normal_r2, normal_r2, R2_BASE_ERROR, END_ERROR_MULTIPLIER, random.Random(SEED + 11))
    print("Applying error profile to tumor R1...")
    apply_error_profile(raw_tumor_r1, tumor_r1, R1_BASE_ERROR, END_ERROR_MULTIPLIER, random.Random(SEED + 12))
    print("Applying error profile to tumor R2...")
    apply_error_profile(raw_tumor_r2, tumor_r2, R2_BASE_ERROR, END_ERROR_MULTIPLIER, random.Random(SEED + 13))

    # ----- 6. Cleanup intermediate files -----
    for f in [raw_normal_r1, raw_normal_r2, raw_tumor_r1, raw_tumor_r2,
              raw_tumor_mut_r1, raw_tumor_mut_r2, raw_tumor_ref_r1, raw_tumor_ref_r2,
              tumor_ref_path, tumor_ref_path + ".fai"]:
        os.remove(f)

    # ----- Summary -----
    print()
    print(f"Output directory: {OUTPUT_DIR}")
    print(f"  reference.fa           : {GENOME_LEN:,} bp")
    print(f"  true_mutations.vcf     : {len(mutations)} somatic SNVs")
    print(f"  normal_test_{{1,2}}.fastq : {num_read_pairs:,} read pairs ({COVERAGE}x)")
    print(f"  tumor_test_{{1,2}}.fastq  : {half_pairs * 2:,} read pairs ({COVERAGE}x, VAF~{TUMOR_VAF})")
    print(f"  Error profile: R1 base={R1_BASE_ERROR}, R2 base={R2_BASE_ERROR}, "
          f"end multiplier={END_ERROR_MULTIPLIER}x")
    print("Done.")


if __name__ == "__main__":
    main()
