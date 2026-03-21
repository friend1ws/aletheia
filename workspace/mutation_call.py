"""
Simple somatic SNV caller.

Algorithm:
  Pileup each position. Call if:
    - Tumor has >= 5 mismatch reads
    - Normal has 0 mismatch reads

Usage:
    python mutation_call.py \\
        --tumor test_data/tumor_test.bam \\
        --normal test_data/normal_test.bam \\
        --ref test_data/reference.fa \\
        --output test_data/called_mutations.vcf
"""

import argparse
import pysam


def call_mutations(tumor_bam_path, normal_bam_path, ref_path):
    """
    Scan every position. Call somatic SNV if tumor mismatch >= 5 and normal mismatch == 0.
    Returns list of (chrom, pos_1based, ref_base, alt_base).
    """
    tumor_bam = pysam.AlignmentFile(tumor_bam_path, "rb")
    normal_bam = pysam.AlignmentFile(normal_bam_path, "rb")
    ref = pysam.FastaFile(ref_path)

    calls = []

    for chrom in ref.references:
        chrom_len = ref.get_reference_length(chrom)

        for pcol_t in tumor_bam.pileup(chrom, 0, chrom_len, truncate=True):
            pos = pcol_t.reference_pos
            ref_base = ref.fetch(chrom, pos, pos + 1).upper()
            if ref_base not in "ACGT":
                continue

            # Count tumor mismatches per alt allele
            tumor_alt_counts = {}
            for read in pcol_t.pileups:
                if read.is_del or read.is_refskip:
                    continue
                base = read.alignment.query_sequence[read.query_position].upper()
                if base != ref_base and base in "ACGT":
                    tumor_alt_counts[base] = tumor_alt_counts.get(base, 0) + 1

            for alt_base, alt_count in tumor_alt_counts.items():
                if alt_count < 5:
                    continue

                # Check normal: require 0 mismatch reads for this alt
                normal_alt = 0
                for pcol_n in normal_bam.pileup(chrom, pos, pos + 1, truncate=True):
                    if pcol_n.reference_pos != pos:
                        continue
                    for read in pcol_n.pileups:
                        if read.is_del or read.is_refskip:
                            continue
                        base = read.alignment.query_sequence[read.query_position].upper()
                        if base == alt_base:
                            normal_alt += 1

                if normal_alt == 0:
                    calls.append((chrom, pos + 1, ref_base, alt_base))

    tumor_bam.close()
    normal_bam.close()
    ref.close()

    return calls


def write_vcf(calls, output_path):
    with open(output_path, "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for chrom, pos, ref_base, alt_base in calls:
            f.write(f"{chrom}\t{pos}\t.\t{ref_base}\t{alt_base}\t.\tPASS\t.\n")


def main():
    parser = argparse.ArgumentParser(description="Simple somatic SNV caller")
    parser.add_argument("--tumor", required=True)
    parser.add_argument("--normal", required=True)
    parser.add_argument("--ref", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    print("Calling somatic mutations...")
    calls = call_mutations(args.tumor, args.normal, args.ref)
    print(f"Found {len(calls)} somatic SNV candidates")

    write_vcf(calls, args.output)
    print(f"Written to {args.output}")


if __name__ == "__main__":
    main()
