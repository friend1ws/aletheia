#!/bin/bash
set -euo pipefail

DIR="$(dirname "$0")"

echo "=== Step 1: Generate test data (reference, mutations, FASTQs) ==="
python "$DIR/generate_test_data.py"

echo ""
echo "=== Step 2: Align reads (BWA MEM → BAM) ==="
bash "$DIR/align_reads.sh"

echo ""
echo "=== All test data ready ==="
