<div align="center">

<img src="https://github.com/dgcamblor/UMIvar/assets/74027422/53e0c724-3678-4710-9056-060dc37b056b" alt="UMIvar logo" width="380">

### UMI-aware variant simulation in BAM files

[![Version](https://img.shields.io/github/v/tag/CRCT-Bioinformatics/UMIvar?label=Version&color=7c3aed)](https://github.com/CRCT-Bioinformatics/UMIvar/tags)
[![Tests](https://github.com/CRCT-Bioinformatics/UMIvar/actions/workflows/tests.yml/badge.svg)](https://github.com/CRCT-Bioinformatics/UMIvar/actions/workflows/tests.yml)
[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

[Quick Start](#quick-start) • [Installation](#installation) • [Input Formats](#input-formats) • [CLI Reference](#cli-reference) • [Outputs](#outputs) • [Testing](#testing)

</div>

---

## Why UMIvar?

Unique Molecular Identifiers (UMIs) tag reads originating from the same template molecule so variant callers and deduplication tools can separate true mutations from PCR or sequencing errors. When variants are spiked naively at the read level, only a subset of PCR duplicates from a molecule may receive the mutation, breaking UMI family concordance.

**UMIvar** introduces **SNVs, MNVs, and indels** across **entire UMI families** (or UMI-tools error-corrected clusters) in aligned BAM files while minimizing strand bias, tracking exact achieved allele frequencies, and keeping BAM alignment tags (`MD`, `NM`, `CIGAR`) consistent. It is designed specifically for benchmarking UMI deduplication tools and somatic variant calling pipelines.

### Key Capabilities

- **Family-concordant simulation:** Mutates all reads sharing a selected UMI or UMI-tools cluster, supporting both read-name UMI suffixes (`_UMI` / `:UMI`) and SAM tags (`--umi-tag RX`, `MI`, including duplex `ACGT-TGCA`).
- **UMI-error awareness:** Optional clustering via `umi_tools group` (`-e`) with automatic UMI separator and paired-end detection. This allows the tool to account for errors in the UMIs themselves.
- **Exact coordinate & tag hygiene:** Properly resolves offsets across clipped/indel-containing reads, supports multiple variants on the same read, and recalculates `MD` and `NM` tags automatically.
- **Flexible output modes:** Emit unsorted BAM, coordinate-sorted & indexed BAM, or paired FASTQ files (preserving `--umi-tag` in FASTQ headers for re-alignment).
- **Strand-balanced & reproducible:** Selects forward/reverse UMIs to reduce strand bias and records the exact achieved AF, UMI coverage, and strand bias per variant.

---

## Quick Start

Run UMIvar on the bundled test dataset using `RX`-tagged UMIs and UMI clustering:

```bash
python3 bin/umivar.py \
  -i tests/data/test.bam \
  -v tests/data/test_vars.csv \
  -b tests/data/test_target.bed \
  --umi-tag RX \
  -e 1 \
  -o results/test_sim.bam
```

Or with Docker from any working directory:

```bash
docker run --rm \
  -v "$PWD/tests/data:/data:ro" \
  -v "$PWD/results:/work" \
  -w /work \
  umivar \
  -i /data/test.bam \
  -v /data/test_vars.csv \
  -b /data/test_target.bed \
  --umi-tag RX \
  -e 1 \
  -o /work/test_sim.bam
```

---

## Installation

### Option 1: Conda/Mamba (recommended)

```bash
conda env create -f environment.yml
conda activate umivar
```

### Option 2: Docker/Singularity

Build the container image locally:

```bash
docker build -t umivar .
```

The container entrypoint runs `/umivar/bin/umivar.py`, so it works cleanly with `docker run -w /work` and Singularity/Apptainer bind mounts (`singularity run -B "$PWD:/work" --pwd /work umivar.sif ...`).

### Option 3: Manual dependencies

UMIvar requires **Python 3.10+**, [`samtools`](http://www.htslib.org/) in `PATH`, and the following Python packages:

- `pysam`
- `numpy`
- `pyfaidx`
- `umi_tools` (required when `-e` / `--edit_threshold` > 0)

---

## Input Formats

To run any analysis with UMIvar you will need:

1. Input BAM
2. Variants

### 1. Input BAM (`-i`)

- Must be **coordinate-sorted and indexed** (`.bai` or `.csi` alongside the BAM).
- UMIs can be provided in either of two ways:
  - **Query-name suffix (default):** trailing UMI separated by a non-letter character (e.g. `_` or `:`):
    ```text
    @MISEQ:177:C3Y1KACXX:2:1101:1465:1937_GATTAGATT
    @MISEQ:177:C3Y1KACXX:2:1101:1465:1937:GATTAGATT
    ```
  - **SAM tag (`-u` / `--umi-tag`):** e.g. `--umi-tag RX` or `--umi-tag MI` (supports simplex tags and hyphenated duplex tags such as `ACGT-TGCA`).

### 2. Variants (`-v`)

Provide either a **CSV**, a **VCF**, or an **integer** (for random variant generation):

| Input | Format details |
| :--- | :--- |
| **CSV** | 5 columns (`chr,pos,ref,alt,af`). Header line is detected and skipped automatically. |
| **VCF** | Standard VCFv4+ columns with allele frequency in `INFO/AF` (e.g. `AF=0.05`). |
| **Random mode** | Integer count (e.g. `-v 50`); requires `-f <ref.fa>` and selects well-covered, reference-pure, spaced positions across the BAM. |

> **Variant normalization:** Variants should follow standard [variant normalization rules](https://genome.sph.umich.edu/wiki/Variant_Normalization) (`DEL` with `len(alt) == 1`, `INS` with `len(ref) == 1`, matching anchor base) and are best sorted by chromosome and position.

---

## CLI Reference

```bash
python3 bin/umivar.py -i <INPUT_BAM> -v <VARIANTS> [OPTIONS]
```

| Flag | Long option(s) | Required | Default | Description |
| :--- | :--- | :---: | :--- | :--- |
| `-i` | `--input_bam` | Yes | — | Indexed input BAM file. |
| `-v` | `--variants` | Yes | — | CSV/VCF variant file, or integer count to enable random mode. |
| `-o` | `--output` | No | `results/<sample>_UV.bam` | Output file path prefix/name. |
| `-t` | `--output_type` | No | `BAM` | Output format: `BAM`, `SORTED_BAM`, or `FASTQ`. |
| `-b` | `--bed` | No | Whole BAM | Target BED file; restricts simulation and output to overlapping reads (cached in `tmp/`). |
| `-f` | `--ref_fasta` | Random mode | `None` | Reference FASTA file. Required in random mode; optional in CSV/VCF mode to compute/update `MD` and `NM` tags. |
| `-e` | `--edit_threshold` | No | `0` | Edit distance threshold for `umi_tools group` UMI clustering (`0` disables clustering). |
| `-u` | `--umi_tag`, `--umi-tag` | No | `None` | SAM tag holding the UMI (e.g. `RX`, `MI`). Preserved in FASTQ headers via `-T` when `-t FASTQ` is used. |
| `-s` | `--seed` | No | `12` | Random seed for reproducible UMI and random-variant selection. |

---

## Outputs

UMIvar selects the nearest achievable allele frequency supported by the available UMI families (or UMI groups) at each locus, minimizes strand bias, and writes:

1. **Simulated reads** (determined by `-t` / `--output_type`):
   - `BAM`: `<output>.bam`
   - `SORTED_BAM`: `<output>.sorted.bam` + `.bai`
   - `FASTQ`: `<output>_R1.fastq` + `<output>_R2.fastq` (ready for re-alignment; includes `RX:Z:...` header tags if `--umi-tag` was passed)
   - Reads carrying `MD` / `NM` tags (or any read when `-f` is supplied) have `MD` and `NM` updated in BAM output modes.
2. **Truth CSV** (`<output>.csv`): records every variant actually introduced:

```text
chr,pos,ref,alt,af,cov,umis,sb
```

| Column | Description |
| :--- | :--- |
| `chr` | Chromosome / contig name |
| `pos` | 1-based genomic position |
| `ref` | Reference allele |
| `alt` | Alternate allele |
| `af` | **Achieved** allele frequency (`umis / cov`) |
| `cov` | Number of covering UMIs (or UMI-tools clusters when `-e > 0`) |
| `umis` | Number of mutated UMIs (or UMI-tools clusters) |
| `sb` | Strand bias metric (`|fwd_af - rev_af| / total_af`, `0.0` if single-strand) |

---

## Testing

Run the full unit, integration, and end-to-end CLI test suite:

```bash
pytest -v
```

---

## Workflow Overview

![UMIvar infographic](https://github.com/dgcamblor/UMIvar/assets/74027422/b3c6c3b7-3631-4cb0-9056-060dc37b056b)

---

## License

Distributed under the MIT License. See [`LICENSE`](LICENSE) for details.
