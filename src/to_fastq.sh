#!/bin/bash
set -euo pipefail
# to_fastq.sh
#
# This script produces FASTQ files from the reads of a BAM file. 

input=""
umi_tag=""
while getopts "i:t:" opt; do
  case $opt in
    i) input="$OPTARG" ;;
    t) umi_tag="$OPTARG" ;;
    *) echo "Invalid option -$OPTARG" >&2; exit 1 ;;
  esac
done

if [ -z "$input" ]; then
  echo "Usage: to_fastq.sh -i <input.bam> [-t <umi_tag>]"
  exit 1
fi

# Strip only the BAM suffix (not dots in parent directories)
path="${input%.sorted.bam}"
path="${path%.bam}"

# Obtaining the FASTQ files from the BAM file
samtools sort -n "${input}" -o "${path}.nsorted.bam"

fastq_args=()
if [ -n "$umi_tag" ]; then
  fastq_args=(-T "${umi_tag}")
fi

samtools fastq "${path}.nsorted.bam" \
  "${fastq_args[@]}" \
  -1 "${path}_R1.fastq" -2 "${path}_R2.fastq" -n \
  -0 /dev/null -s /dev/null  # Discard unpaired reads 

rm -f "${path}.nsorted.bam"