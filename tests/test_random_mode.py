import numpy as np

from src.random_mode import get_positions


def test_get_positions_handles_small_target_and_cross_chrom_spacing(
    tmp_path, make_read, make_bam
):
    np.random.seed(12)

    fasta_path = tmp_path / "ref.fa"
    fasta_path.write_text(
        ">chr1\n" + ("A" * 1000) + "\n"
        ">chr4\n" + ("A" * 1000) + "\n"
    )

    # Identical coordinates on chr1 and chr4 (pos0=100..119) should NOT block each other
    reads = [
        make_read("r1_AAAA", "A" * 20, "20M", pos0=100, chrom="chr1"),
        make_read("r2_CCCC", "A" * 20, "20M", pos0=100, chrom="chr4"),
    ]
    bam_path = make_bam(reads, "two_chr.bam")

    # Request more positions (5) than exist spaced by POS_DIFF (at most 2: one per chrom)
    selected = get_positions(str(bam_path), n_pos=5, ref_fasta=__import__("pyfaidx").Fasta(str(fasta_path)))
    chroms = {pos[0] for pos in selected}
    assert chroms == {"chr1", "chr4"}
