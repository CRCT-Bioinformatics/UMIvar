from pathlib import Path
import subprocess
import sys

import pytest

from src.io_functions import extract_variants, get_outputs
from src.misc_utils import ontarget_hash
from src.variant import Variant


def test_get_outputs_default_creates_results_dir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)

    output_dir, sample_name, output_bam = get_outputs("sample1")

    assert output_dir == "results"
    assert sample_name == "sample1_UV"
    assert output_bam == "results/sample1_UV.bam"
    assert (tmp_path / "results").is_dir()


def test_get_outputs_custom_path(tmp_path):
    target = tmp_path / "nested" / "out" / "my_sim.bam"
    output_dir, sample_name, output_bam = get_outputs("sample1", str(target))

    assert output_dir == str(tmp_path / "nested" / "out")
    assert sample_name == "my_sim"
    assert output_bam == str(target)
    assert (tmp_path / "nested" / "out").is_dir()


def test_get_outputs_bare_filename(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)

    output_dir, sample_name, output_bam = get_outputs("sample1", "out.bam")

    assert output_dir == "."
    assert sample_name == "out"
    assert output_bam == "./out.bam"


def test_extract_variants_from_csv(tmp_path):
    csv_path = tmp_path / "vars.csv"
    csv_path.write_text(
        "chromosome,position,reference,alternative,allele_frequency\n"
        "chr4,100,A,C,0.25\n"
        "\n"
        "chr4,200,AT,G,0.5\n"  # invalid variant type -> skipped with warning
        "chr4,300,GAAA,G,1.0\n"
    )

    with open(csv_path, "r") as f:
        variants = extract_variants(f)

    assert variants == [
        Variant("chr4", 100, "A", "C", 0.25),
        Variant("chr4", 300, "GAAA", "G", 1.0),
    ]


def test_extract_variants_from_vcf(tmp_path):
    vcf_path = tmp_path / "vars.vcf"
    vcf_path.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t50\t.\tC\tT\t.\tPASS\tDP=100;VAF=0.99;AF=0.15;SOMATIC\n"
        "chr1\t60\t.\tC\tT\t.\tPASS\tDP=50;SOMATIC\n"  # missing AF -> skipped
        "chr1\t75\t.\tG\tGA\t.\tPASS\tAF=0.5\n"
    )

    with open(vcf_path, "r") as f:
        variants = extract_variants(f)

    assert variants == [
        Variant("chr1", 50, "C", "T", 0.15),
        Variant("chr1", 75, "G", "GA", 0.5),
    ]


def test_extract_variants_rejects_unsupported_extension(tmp_path):
    txt_path = tmp_path / "vars.txt"
    txt_path.write_text("chr1,10,A,G,0.5\n")

    with open(txt_path, "r") as f:
        with pytest.raises(SystemExit) as exc:
            extract_variants(f)
    assert exc.value.code == 1


def test_ontarget_hash_deterministic_and_sensitive(tmp_path):
    bam = tmp_path / "sample.bam"
    bed = tmp_path / "target.bed"
    bam.write_bytes(b"fake-bam-bytes")
    bed.write_text("chr1\t10\t20\n")

    repo_root = Path(__file__).resolve().parent.parent
    h1 = ontarget_hash(str(bam), str(bed))
    h2 = subprocess.check_output(
        [
            sys.executable,
            "-c",
            f"from src.misc_utils import ontarget_hash; print(ontarget_hash({str(bam)!r}, {str(bed)!r}))",
        ],
        cwd=repo_root,
        text=True,
    ).strip()
    assert h1 == h2

    bed.write_text("chr1\t10\t200\tEXTRA_REGION\n")
    h3 = ontarget_hash(str(bam), str(bed))
    assert h3 != h1
