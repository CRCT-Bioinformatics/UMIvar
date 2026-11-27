import csv
from pathlib import Path
import subprocess
import sys

import pysam


REPO_ROOT = Path(__file__).resolve().parent.parent
UMIVAR_CLI = REPO_ROOT / "bin" / "umivar.py"
TEST_BAM = REPO_ROOT / "tests" / "data" / "test.bam"
TEST_VARS = REPO_ROOT / "tests" / "data" / "test_vars.csv"


def _run_umivar(cli_args, cwd):
    """Run bin/umivar.py as a subprocess inside cwd."""
    return subprocess.run(
        [sys.executable, str(UMIVAR_CLI), *cli_args],
        cwd=cwd,
        capture_output=True,
        text=True,
    )


def test_cli_end_to_end_bam_output(tmp_path):
    out_bam = tmp_path / "e2e_out.bam"
    out_csv = tmp_path / "e2e_out.csv"

    proc = _run_umivar(
        ["-i", str(TEST_BAM), "-v", str(TEST_VARS), "-o", str(out_bam), "-s", "12"],
        cwd=tmp_path,
    )

    assert proc.returncode == 0, f"CLI failed:\n{proc.stdout}\n{proc.stderr}"
    assert out_bam.exists()
    assert out_csv.exists()

    with pysam.AlignmentFile(TEST_BAM, "rb") as in_bam:
        expected_reads = sum(1 for _ in in_bam)
    with pysam.AlignmentFile(out_bam, "rb") as result_bam:
        actual_reads = sum(1 for _ in result_bam)
    assert actual_reads == expected_reads

    with open(out_csv, "r") as f:
        rows = list(csv.DictReader(f))
    assert len(rows) > 0
    assert set(rows[0].keys()) == {"chr", "pos", "ref", "alt", "af", "cov", "umis", "sb"}


def test_cli_sorted_bam_output_creates_index(tmp_path):
    out_bam = tmp_path / "sorted_sim.bam"
    sorted_bam = tmp_path / "sorted_sim.sorted.bam"
    sorted_bai = tmp_path / "sorted_sim.sorted.bam.bai"

    proc = _run_umivar(
        [
            "-i", str(TEST_BAM),
            "-v", str(TEST_VARS),
            "-o", str(out_bam),
            "-t", "SORTED_BAM",
        ],
        cwd=tmp_path,
    )

    assert proc.returncode == 0, f"CLI failed:\n{proc.stdout}\n{proc.stderr}"
    assert not out_bam.exists()  # unsorted BAM is cleaned up
    assert sorted_bam.exists()
    assert sorted_bai.exists()


def test_cli_random_mode_without_fasta_exits_with_error(tmp_path):
    proc = _run_umivar(
        ["-i", str(TEST_BAM), "-v", "5"],
        cwd=tmp_path,
    )

    assert proc.returncode == 1
    assert "Reference FASTA file is required in random mode" in proc.stdout


def test_cli_fastq_output_with_dot_in_output_dir(tmp_path):
    out_dir = tmp_path / "run.v1.3"
    out_dir.mkdir()
    out_bam = out_dir / "sim.bam"

    proc = _run_umivar(
        ["-i", str(TEST_BAM), "-v", str(TEST_VARS), "-o", str(out_bam), "-t", "FASTQ"],
        cwd=tmp_path,
    )

    assert proc.returncode == 0, f"CLI failed:\n{proc.stdout}\n{proc.stderr}"
    assert (out_dir / "sim_R1.fastq").exists()
    assert (out_dir / "sim_R2.fastq").exists()
    assert (out_dir / "sim.csv").exists()


def test_cli_edit_threshold_with_colon_umi_separator(tmp_path):
    out_bam = tmp_path / "grouped_e2e.bam"

    proc = _run_umivar(
        ["-i", str(TEST_BAM), "-v", str(TEST_VARS), "-o", str(out_bam), "-e", "1", "-s", "12"],
        cwd=tmp_path,
    )

    assert proc.returncode == 0, f"CLI failed:\n{proc.stdout}\n{proc.stderr}"
    assert out_bam.exists()
    assert (tmp_path / "grouped_e2e.csv").exists()


def test_cli_unindexed_bam_fails_cleanly(tmp_path):
    unindexed_bam = tmp_path / "no_index.bam"
    unindexed_bam.write_bytes(TEST_BAM.read_bytes())

    proc = _run_umivar(
        ["-i", str(unindexed_bam), "-v", str(TEST_VARS), "-o", str(tmp_path / "out.bam")],
        cwd=tmp_path,
    )

    assert proc.returncode == 1
    assert "must be indexed" in proc.stdout


def test_cli_umi_tag_rx_with_grouping_and_md_nm_updates(tmp_path):
    out_bam = tmp_path / "rx_e2e.bam"

    proc = _run_umivar(
        ["-i", str(TEST_BAM), "-v", str(TEST_VARS), "-o", str(out_bam), "--umi-tag", "RX", "-e", "1", "-s", "12"],
        cwd=tmp_path,
    )

    assert proc.returncode == 0, f"CLI failed:\n{proc.stdout}\n{proc.stderr}"
    assert out_bam.exists()
    assert (tmp_path / "rx_e2e.csv").exists()

    # Every mutated read carrying MD/NM in test.bam must have NM > 0 after indel/SNV introduction
    with pysam.AlignmentFile(out_bam, "rb") as result_bam:
        mutated_indels = [r for r in result_bam if r.cigarstring and ("3D" in r.cigarstring or "1I" in r.cigarstring)]
    assert len(mutated_indels) > 0
    assert all(r.get_tag("NM") > 0 for r in mutated_indels)


def test_cli_umi_tag_fastq_preserves_tag_in_headers(tmp_path):
    out_bam = tmp_path / "rx_fq.bam"

    proc = _run_umivar(
        ["-i", str(TEST_BAM), "-v", str(TEST_VARS), "-o", str(out_bam), "--umi-tag", "RX", "-t", "FASTQ"],
        cwd=tmp_path,
    )

    assert proc.returncode == 0, f"CLI failed:\n{proc.stdout}\n{proc.stderr}"
    r1_first_header = (tmp_path / "rx_fq_R1.fastq").read_text().splitlines()[0]
    assert "RX:Z:" in r1_first_header


def test_cli_missing_umi_tag_exits_with_error(tmp_path):
    proc = _run_umivar(
        ["-i", str(TEST_BAM), "-v", str(TEST_VARS), "-o", str(tmp_path / "bad.bam"), "--umi-tag", "ZZ"],
        cwd=tmp_path,
    )

    assert proc.returncode == 1
    assert "UMI tag 'ZZ' was not found" in proc.stdout


def test_cli_symlink_entrypoint_imports_src(tmp_path):
    symlink = tmp_path / "umivar"
    symlink.symlink_to(UMIVAR_CLI)

    proc = subprocess.run(
        [sys.executable, str(symlink), "--help"],
        cwd=tmp_path,
        capture_output=True,
        text=True,
    )

    assert proc.returncode == 0, f"Symlink invocation failed:\n{proc.stdout}\n{proc.stderr}"
    assert "--umi-tag" in proc.stdout


def test_cli_ontarget_fastq_preserves_boundary_mate_pairs(tmp_path, make_read, make_bam):
    # R1 overlaps BED [100, 130); R2 lies outside BED at [250, 270).
    # Both mates must survive -b + -t FASTQ so spiked boundary UMIs are not dropped.
    r1 = make_read("pair1_AAAA", "A" * 20, "20M", pos0=100, is_reverse=False)
    r1.flag = 0x1 | 0x2 | 0x40
    r1.next_reference_id = r1.reference_id
    r1.next_reference_start = 250
    r1.template_length = 170

    r2 = make_read("pair1_AAAA", "C" * 20, "20M", pos0=250, is_reverse=True)
    r2.flag = 0x1 | 0x2 | 0x80 | 0x10
    r2.next_reference_id = r2.reference_id
    r2.next_reference_start = 100
    r2.template_length = -170

    in_bam = make_bam([r1, r2], "boundary_pair.bam")
    bed_path = tmp_path / "target.bed"
    bed_path.write_text("chr1\t100\t130\n")
    csv_path = tmp_path / "vars.csv"
    csv_path.write_text("chr,pos,ref,alt,af\nchr1,110,A,G,1.0\n")
    out_bam = tmp_path / "boundary_out.bam"

    proc = _run_umivar(
        ["-i", str(in_bam), "-v", str(csv_path), "-b", str(bed_path), "-t", "FASTQ", "-o", str(out_bam)],
        cwd=tmp_path,
    )

    assert proc.returncode == 0, f"CLI failed:\n{proc.stdout}\n{proc.stderr}"
    r1_lines = (tmp_path / "boundary_out_R1.fastq").read_text().splitlines()
    r2_lines = (tmp_path / "boundary_out_R2.fastq").read_text().splitlines()
    assert len(r1_lines) == 4
    assert len(r2_lines) == 4
    assert r1_lines[1][9] == "G"  # pos1=110 -> pos0=109 -> offset 9 in R1
