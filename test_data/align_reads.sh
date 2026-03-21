#!/bin/bash
set -euo pipefail

DIR="$(dirname "$0")"
REF="$DIR/reference.fa"
THREADS=4

echo "=== Building BWA index ==="
bwa index "$REF"

echo "=== Aligning normal reads ==="
bwa mem -t "$THREADS" -R '@RG\tID:normal\tSM:normal\tPL:ILLUMINA' \
    "$REF" "$DIR/normal_test_1.fastq" "$DIR/normal_test_2.fastq" \
    | samtools sort -@ "$THREADS" -o "$DIR/normal_test.bam"
samtools index "$DIR/normal_test.bam"

echo "=== Aligning tumor reads ==="
bwa mem -t "$THREADS" -R '@RG\tID:tumor\tSM:tumor\tPL:ILLUMINA' \
    "$REF" "$DIR/tumor_test_1.fastq" "$DIR/tumor_test_2.fastq" \
    | samtools sort -@ "$THREADS" -o "$DIR/tumor_test.bam"
samtools index "$DIR/tumor_test.bam"

echo "=== Done ==="
ls -lh "$DIR"/*.bam "$DIR"/*.bai
