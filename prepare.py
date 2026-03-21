"""
Fixed evaluation harness for mutation calling autoresearch.

Provides:
  - Constants (paths, time budget)
  - evaluate_f1(): run workspace/mutation_call.py and score against ground truth

Test data (BAM, reference, truth VCF) is assumed to already exist in test_data/.
The agent works in workspace/ (mutation_call.py, venv, tools, etc.).
Do not modify this file.
"""

import os
import subprocess

# ---------------------------------------------------------------------------
# Constants (fixed, do not modify)
# ---------------------------------------------------------------------------

TIME_BUDGET = 300  # time budget for mutation calling in seconds (5 minutes)

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
TEST_DATA_DIR = os.path.join(BASE_DIR, "test_data")

TUMOR_BAM = os.path.join(TEST_DATA_DIR, "tumor_test.bam")
NORMAL_BAM = os.path.join(TEST_DATA_DIR, "normal_test.bam")
REFERENCE = os.path.join(TEST_DATA_DIR, "reference.fa")
TRUTH_VCF = os.path.join(TEST_DATA_DIR, "true_mutations.vcf")

WORKSPACE_DIR = os.path.join(BASE_DIR, "workspace")
CALLED_VCF = os.path.join(WORKSPACE_DIR, "called_mutations.vcf")

# ---------------------------------------------------------------------------
# VCF loading
# ---------------------------------------------------------------------------

def load_vcf(path):
    """Load VCF and return set of (chrom, pos, ref, alt) tuples."""
    variants = set()
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.strip().split("\t")
            chrom, pos, ref_base, alt_base = fields[0], int(fields[1]), fields[3], fields[4]
            variants.add((chrom, pos, ref_base, alt_base))
    return variants

# ---------------------------------------------------------------------------
# Evaluation (DO NOT CHANGE -- this is the fixed metric)
# ---------------------------------------------------------------------------

def evaluate_f1():
    """
    Run mutation_call.py on test data and compute F1 score against ground truth.
    Returns F1 score (float, 0.0 to 1.0). Higher is better.
    """
    mutation_call_script = os.path.join(WORKSPACE_DIR, "mutation_call.py")

    # Use workspace venv python if it exists, otherwise system python
    venv_python = os.path.join(WORKSPACE_DIR, "venv", "bin", "python")
    python = venv_python if os.path.exists(venv_python) else "python"

    # Run mutation caller
    result = subprocess.run(
        [python, mutation_call_script,
         "--tumor", TUMOR_BAM,
         "--normal", NORMAL_BAM,
         "--ref", REFERENCE,
         "--output", CALLED_VCF],
        capture_output=True, text=True,
        timeout=TIME_BUDGET,
    )

    if result.returncode != 0:
        print(f"mutation_call.py failed:\n{result.stderr}")
        return 0.0

    # Compare against truth
    called = load_vcf(CALLED_VCF)
    truth = load_vcf(TRUTH_VCF)

    tp = len(called & truth)
    fp = len(called - truth)
    fn = len(truth - called)

    precision = tp / (tp + fp) if (tp + fp) > 0 else 0
    recall = tp / (tp + fn) if (tp + fn) > 0 else 0
    f1 = 2 * precision * recall / (precision + recall) if (precision + recall) > 0 else 0

    return f1
