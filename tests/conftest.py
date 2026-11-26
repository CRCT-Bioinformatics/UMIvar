import os
from pathlib import Path
import sys

import pysam
import pytest


@pytest.fixture(autouse=True, scope="session")
def ensure_env_bin_on_path():
    """Ensure tools in the active Python environment (e.g. samtools) are on PATH."""
    bin_dir = str(Path(sys.executable).parent)
    current_path = os.environ.get("PATH", "")
    if bin_dir not in current_path.split(os.pathsep):
        os.environ["PATH"] = f"{bin_dir}{os.pathsep}{current_path}"


DEFAULT_CONTIGS = [
    {"SN": "chr1", "LN": 1000},
    {"SN": "chr4", "LN": 1000},
]


@pytest.fixture
def bam_header():
    return pysam.AlignmentHeader.from_dict(
        {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": DEFAULT_CONTIGS,
        }
    )


@pytest.fixture
def make_read(bam_header):
    """Factory fixture to build synthetic pysam.AlignedSegment objects."""

    def _make_read(
        qname,
        seq,
        cigar,
        pos0,
        chrom="chr1",
        is_reverse=False,
        qual_char="I",
    ):
        seg = pysam.AlignedSegment(bam_header)
        seg.query_name = qname
        seg.query_sequence = seq
        seg.flag = 16 if is_reverse else 0
        seg.reference_id = bam_header.get_tid(chrom)
        seg.reference_start = pos0
        seg.mapping_quality = 60
        seg.cigarstring = cigar
        seg.query_qualities = pysam.qualitystring_to_array(qual_char * len(seq))
        return seg

    return _make_read


@pytest.fixture
def make_bam(tmp_path, bam_header):
    """Factory fixture to write, sort, and index a synthetic BAM file in tmp_path."""

    def _make_bam(reads, filename="input.bam"):
        unsorted_path = tmp_path / f"unsorted_{filename}"
        sorted_path = tmp_path / filename

        with pysam.AlignmentFile(unsorted_path, "wb", header=bam_header) as out:
            for read in reads:
                out.write(read)

        pysam.sort("-o", str(sorted_path), str(unsorted_path))
        pysam.index(str(sorted_path))
        unsorted_path.unlink()
        return sorted_path

    return _make_bam
