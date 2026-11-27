import numpy as np
import pysam

from src.adding_variants import (
    add_variants,
    check_read_validity,
    get_umi_from_qname,
    rec_defaultdict,
    valid_sim,
)
from src.io_functions import write_reads
from src.variant import Variant


def test_valid_sim(make_read):
    assert valid_sim(make_read("r1_AAAA", "A" * 10, "10M", 100)) is True
    assert valid_sim(make_read("r2_AAAA", "A" * 8, "4M2D4M", 100)) is True
    assert valid_sim(make_read("r3_AAAA", "A" * 9, "10M", 100)) is False


def test_check_read_validity_blacklists_truncated_and_softclipped_reads(make_read):
    # Variant: DEL of length 1 at pos0=109 (1-based pos1=110)
    variant = Variant("chr1", 110, "AT", "A", af=0.5)

    valid_read = make_read("valid_AAAA", "A" * 20, "20M", pos0=100)
    too_short_read = make_read("short_CCCC", "A" * 5, "5M", pos0=105)
    # Regression (commit 9d2013c): 2S5M3S at pos0=105 aligns pos0=105..109 as M,
    # followed immediately by 3S. Deletion at pos0=109 hits the trailing soft-clip!
    trailing_clip_read = make_read("clip_GGGG", "A" * 10, "2S5M3S", pos0=105)

    _, umi_blacklist = check_read_validity(
        rec_defaultdict(),
        rec_defaultdict(),
        variant,
        [valid_read, too_short_read, trailing_clip_read],
    )

    assert "AAAA" not in umi_blacklist
    assert "CCCC" in umi_blacklist
    assert "GGGG" in umi_blacklist


def test_add_variants_and_write_reads_mutates_all_pcr_duplicates_of_umi(
    tmp_path, make_read, make_bam
):
    np.random.seed(12)

    # 2 UMI families, 2 PCR duplicates each (1 forward, 1 reverse)
    reads = [
        make_read("r1_AAAA", "A" * 30, "30M", pos0=100, is_reverse=False),
        make_read("r2_AAAA", "A" * 30, "30M", pos0=100, is_reverse=True),
        make_read("r3_CCCC", "A" * 30, "30M", pos0=100, is_reverse=False),
        make_read("r4_CCCC", "A" * 30, "30M", pos0=100, is_reverse=True),
    ]
    in_bam_path = make_bam(reads, "umi_family.bam")
    out_bam_path = tmp_path / "mutated.bam"
    out_csv_path = tmp_path / "mutated.csv"

    # SNV at 1-based pos 111 (pos0=110, index 10 in read), AF=0.5 -> 1 of 2 UMIs
    variants = [Variant("chr1", 111, "A", "G", af=0.5)]
    stats = {"written_reads": 0, "variant_reads": 0, "added_variants": 0}

    with (
        pysam.AlignmentFile(in_bam_path, "rb") as in_bam,
        pysam.AlignmentFile(out_bam_path, "wb", template=in_bam) as out_bam,
        open(out_csv_path, "w") as out_csv,
    ):
        out_csv.write("chr,pos,ref,alt,af,cov,umis,sb\n")
        record = add_variants(in_bam, variants, out_csv, stats)
        write_reads(in_bam, out_bam, record, stats)

    assert stats["added_variants"] == 1
    assert stats["written_reads"] == 4
    assert stats["variant_reads"] == 2  # Both PCR duplicates of the chosen UMI

    # Group output reads by UMI and verify every duplicate agrees on base at index 10
    bases_by_umi = {}
    with pysam.AlignmentFile(out_bam_path, "rb") as result_bam:
        for read in result_bam:
            umi = get_umi_from_qname(read.query_name)
            bases_by_umi.setdefault(umi, set()).add(read.query_sequence[10])

    assert sorted(bases_by_umi.values(), key=lambda s: sorted(s)) == [{"A"}, {"G"}]

    csv_lines = out_csv_path.read_text().strip().splitlines()
    assert len(csv_lines) == 2
    assert csv_lines[1].startswith("chr1,111,A,G,0.5,2,1,")


def test_add_variants_handles_indels_and_keeps_valid_cigar(tmp_path, make_read, make_bam):
    np.random.seed(12)
    reads = [
        make_read("r1_AAAA", "A" * 30, "30M", pos0=100, is_reverse=False),
        make_read("r2_CCCC", "A" * 30, "30M", pos0=100, is_reverse=True),
    ]
    in_bam_path = make_bam(reads, "indels.bam")
    out_bam_path = tmp_path / "indels_out.bam"
    out_csv_path = tmp_path / "indels_out.csv"

    variants = [
        Variant("chr1", 105, "A", "ATT", af=1.0),  # +2 bp insertion
        Variant("chr1", 120, "AAA", "A", af=1.0),  # -2 bp deletion
    ]
    stats = {"written_reads": 0, "variant_reads": 0, "added_variants": 0}

    with (
        pysam.AlignmentFile(in_bam_path, "rb") as in_bam,
        pysam.AlignmentFile(out_bam_path, "wb", template=in_bam) as out_bam,
        open(out_csv_path, "w") as out_csv,
    ):
        out_csv.write("chr,pos,ref,alt,af,cov,umis,sb\n")
        record = add_variants(in_bam, variants, out_csv, stats)
        write_reads(in_bam, out_bam, record, stats)

    assert stats["added_variants"] == 2
    with pysam.AlignmentFile(out_bam_path, "rb") as result_bam:
        out_reads = list(result_bam)
        assert len(out_reads) == 2
        for read in out_reads:
            assert valid_sim(read)
            assert "2I" in read.cigarstring
            assert "2D" in read.cigarstring
            assert len(read.query_sequence) == len(read.query_qualities) == 30


def test_write_reads_does_not_drop_reads_when_last_variant_has_no_coverage(
    tmp_path, make_read, make_bam
):
    # Regression test (commit 4e907b3): write_reads must reset BAM iterator even if
    # the final variant in the list has zero coverage.
    reads = [
        make_read("r1_AAAA", "A" * 20, "20M", pos0=100, is_reverse=False),
        make_read("r2_CCCC", "A" * 20, "20M", pos0=100, is_reverse=True),
    ]
    in_bam_path = make_bam(reads, "uncovered_last.bam")
    out_bam_path = tmp_path / "uncovered_last_out.bam"
    out_csv_path = tmp_path / "uncovered_last_out.csv"

    variants = [
        Variant("chr1", 105, "A", "G", af=1.0),
        Variant("chr4", 500, "A", "T", af=1.0),  # Zero reads on chr4
    ]
    stats = {"written_reads": 0, "variant_reads": 0, "added_variants": 0}

    with (
        pysam.AlignmentFile(in_bam_path, "rb") as in_bam,
        pysam.AlignmentFile(out_bam_path, "wb", template=in_bam) as out_bam,
        open(out_csv_path, "w") as out_csv,
    ):
        out_csv.write("chr,pos,ref,alt,af,cov,umis,sb\n")
        record = add_variants(in_bam, variants, out_csv, stats)
        write_reads(in_bam, out_bam, record, stats)

    assert stats["added_variants"] == 1
    assert stats["written_reads"] == 2
    with pysam.AlignmentFile(out_bam_path, "rb") as result_bam:
        assert len(list(result_bam)) == 2


def test_check_read_validity_mnv_and_snv_clip_boundaries(make_read):
    # SNV on the last aligned base before a trailing soft-clip must remain valid
    snv_at_boundary = Variant("chr1", 110, "A", "G", af=1.0)
    snv_read = make_read("r1_AAAA", "A" * 13, "10M3S", pos0=100)
    _, snv_bl = check_read_validity(rec_defaultdict(), rec_defaultdict(), snv_at_boundary, [snv_read])
    assert "AAAA" not in snv_bl

    # MNV of length 2 on the last 2 aligned bases of 10M is valid
    mnv_fit = Variant("chr1", 109, "AA", "GC", af=1.0)
    mnv_ok = make_read("r2_AAAA", "A" * 10, "10M", pos0=100)
    _, mnv_bl_ok = check_read_validity(rec_defaultdict(), rec_defaultdict(), mnv_fit, [mnv_ok])
    assert "AAAA" not in mnv_bl_ok

    # MNV overlapping a pre-existing deletion must be blacklisted
    mnv_del = make_read("r3_CCCC", "A" * 10, "9M1D1M", pos0=100)
    _, mnv_bl_del = check_read_validity(rec_defaultdict(), rec_defaultdict(), mnv_fit, [mnv_del])
    assert "CCCC" in mnv_bl_del


def test_add_variants_downstream_indel_does_not_shift_upstream_mutation(
    tmp_path, make_read, make_bam
):
    reads = [make_read("r1_AAAA", "A" * 20, "10M2I8M", pos0=100, is_reverse=False)]
    in_bam_path = make_bam(reads, "downstream_ins.bam")
    out_bam_path = tmp_path / "downstream_ins_out.bam"
    out_csv_path = tmp_path / "downstream_ins_out.csv"

    # SNV at pos0=103 (index 3), upstream of the 2I at index 10
    variants = [Variant("chr1", 104, "A", "C", af=1.0)]
    stats = {"written_reads": 0, "variant_reads": 0, "added_variants": 0}

    with (
        pysam.AlignmentFile(in_bam_path, "rb") as in_bam,
        pysam.AlignmentFile(out_bam_path, "wb", template=in_bam) as out_bam,
        open(out_csv_path, "w") as out_csv,
    ):
        out_csv.write("chr,pos,ref,alt,af,cov,umis,sb\n")
        record = add_variants(in_bam, variants, out_csv, stats)
        write_reads(in_bam, out_bam, record, stats)

    with pysam.AlignmentFile(out_bam_path, "rb") as result_bam:
        mutated = next(iter(result_bam))
        assert mutated.query_sequence[3] == "C"
        assert mutated.query_sequence[5] == "A"


def test_handle_groups_colon_separator_and_avoids_cross_locus_collision(
    tmp_path, make_read, make_bam, monkeypatch
):
    from src.misc_utils import handle_groups

    monkeypatch.chdir(tmp_path)
    (tmp_path / "tmp").mkdir()

    # Two distinct loci on chr1 reuse the same raw UMI ("AAAAAAAA"), and locus 1
    # also has a 1-edit UMI mate ("AAAAAAAT") at the same 5' start position.
    reads = [
        make_read("r1:AAAAAAAA", "A" * 20, "20M", pos0=100, is_reverse=False),
        make_read("r2:AAAAAAAA", "A" * 20, "20M", pos0=100, is_reverse=True),
        make_read("r3:AAAAAAAT", "A" * 20, "20M", pos0=100, is_reverse=False),
        make_read("r4:CCCCCCCC", "A" * 20, "20M", pos0=100, is_reverse=True),
        make_read("r5:AAAAAAAA", "A" * 20, "20M", pos0=500, is_reverse=False),
        make_read("r6:GGGGGGGG", "A" * 20, "20M", pos0=500, is_reverse=True),
    ]
    in_bam_path = make_bam(reads, "colon_groups.bam")
    umi_groups = handle_groups("colon_groups", str(in_bam_path), edit_threshold=1, seed=12)

    # r1 (AAAAAAAA) and r3 (AAAAAAAT) at pos0=100 cluster together, distinct from r5 at pos0=500
    assert umi_groups["chr1"]["r1:AAAAAAAA"] == umi_groups["chr1"]["r3:AAAAAAAT"]
    assert umi_groups["chr1"]["r1:AAAAAAAA"] != umi_groups["chr1"]["r5:AAAAAAAA"]

    out_bam_path = tmp_path / "grouped_out.bam"
    out_csv_path = tmp_path / "grouped_out.csv"
    variants = [
        Variant("chr1", 110, "A", "G", af=0.5),
        Variant("chr1", 510, "A", "T", af=0.5),
    ]
    stats = {"written_reads": 0, "variant_reads": 0, "added_variants": 0}

    with (
        pysam.AlignmentFile(in_bam_path, "rb") as in_bam,
        pysam.AlignmentFile(out_bam_path, "wb", template=in_bam) as out_bam,
        open(out_csv_path, "w") as out_csv,
    ):
        out_csv.write("chr,pos,ref,alt,af,cov,umis,sb\n")
        record = add_variants(in_bam, variants, out_csv, stats, umi_groups)
        write_reads(in_bam, out_bam, record, stats)

    assert stats["added_variants"] == 2
    with pysam.AlignmentFile(out_bam_path, "rb") as result_bam:
        by_qname = {r.query_name: r.query_sequence[9] for r in result_bam}
    # At locus 1 (pos0=109 -> index 9), AAAAAAAA and its 1-edit mate AAAAAAAT must agree
    assert by_qname["r1:AAAAAAAA"] == by_qname["r3:AAAAAAAT"]


def test_add_variants_supports_sam_umi_tag_and_skips_untagged(tmp_path, make_read, make_bam):
    np.random.seed(12)

    r1 = make_read("read1", "A" * 20, "20M", pos0=100, is_reverse=False)
    r1.set_tag("RX", "AAAA-CCCC")
    r2 = make_read("read2", "A" * 20, "20M", pos0=100, is_reverse=True)
    r2.set_tag("RX", "AAAA-CCCC")
    r3 = make_read("read3", "A" * 20, "20M", pos0=100, is_reverse=False)
    r3.set_tag("RX", "GGGG-TTTT")
    r4_untagged = make_read("read4_no_rx", "A" * 20, "20M", pos0=100, is_reverse=True)

    in_bam_path = make_bam([r1, r2, r3, r4_untagged], "rx_tagged.bam")
    out_bam_path = tmp_path / "rx_out.bam"
    out_csv_path = tmp_path / "rx_out.csv"

    variants = [Variant("chr1", 105, "A", "G", af=0.5)]
    stats = {"written_reads": 0, "variant_reads": 0, "added_variants": 0}

    with (
        pysam.AlignmentFile(in_bam_path, "rb") as in_bam,
        pysam.AlignmentFile(out_bam_path, "wb", template=in_bam) as out_bam,
        open(out_csv_path, "w") as out_csv,
    ):
        out_csv.write("chr,pos,ref,alt,af,cov,umis,sb\n")
        record = add_variants(in_bam, variants, out_csv, stats, umi_tag="RX")
        write_reads(in_bam, out_bam, record, stats)

    assert stats["added_variants"] == 1
    with pysam.AlignmentFile(out_bam_path, "rb") as result_bam:
        by_qname = {r.query_name: r for r in result_bam}

    # Both duplicates of the chosen RX family agree; untagged read stays unmutated
    assert by_qname["read1"].query_sequence[4] == by_qname["read2"].query_sequence[4]
    assert by_qname["read4_no_rx"].query_sequence[4] == "A"
    assert out_csv_path.read_text().strip().splitlines()[1].startswith("chr1,105,A,G,0.5,2,1,")


def test_handle_groups_with_sam_umi_tag(tmp_path, make_read, make_bam, monkeypatch):
    from src.misc_utils import handle_groups

    monkeypatch.chdir(tmp_path)
    (tmp_path / "tmp").mkdir()

    r1 = make_read("pair1", "A" * 20, "20M", pos0=100, is_reverse=False)
    r1.set_tag("RX", "AAAAAAAA")
    r2 = make_read("pair2", "A" * 20, "20M", pos0=100, is_reverse=False)
    r2.set_tag("RX", "AAAAAAAT")  # 1 edit away at same position
    r3 = make_read("pair3", "A" * 20, "20M", pos0=100, is_reverse=True)
    r3.set_tag("RX", "CCCCCCCC")

    in_bam_path = make_bam([r1, r2, r3], "rx_groups.bam")
    umi_groups = handle_groups("rx_groups", str(in_bam_path), edit_threshold=1, seed=12, umi_tag="RX")

    assert umi_groups["chr1"]["pair1"] == umi_groups["chr1"]["pair2"]
    assert umi_groups["chr1"]["pair1"] != umi_groups["chr1"]["pair3"]


def test_md_and_nm_tags_updated_across_snv_ins_del(tmp_path, make_read, make_bam):
    import subprocess
    from pyfaidx import Fasta

    ref_seq = "ACGTACGTACGTACGTACGTACGTACGTACGT"
    fasta_path = tmp_path / "ref.fa"
    fasta_path.write_text(f">chr1\n{ref_seq}\n")
    pysam.faidx(str(fasta_path))

    # Read 1 already has MD/NM (with a pre-existing mismatch at offset 2: T instead of G -> MD='2G17', NM=1)
    seq1 = list(ref_seq[:20])
    seq1[2] = "T"
    r1 = make_read("r1_AAAA", "".join(seq1), "20M", pos0=0, is_reverse=False)
    r1.set_tag("MD", "2G17")
    r1.set_tag("NM", 1)

    # Read 2 has NO MD/NM tags; will get them computed from ref_fasta
    r2 = make_read("r2_CCCC", ref_seq[:20], "20M", pos0=0, is_reverse=True)

    in_bam_path = make_bam([r1, r2], "mdnm.bam")
    out_bam_no_fa = tmp_path / "mdnm_nofa.bam"
    out_bam_with_fa = tmp_path / "mdnm_fa.bam"

    # Mutate SNV (1-based pos 5: A->T), INS (pos 8: T->TCC), DEL (pos 12: TACG->T)
    variants = [
        Variant("chr1", 5, "A", "T", af=1.0),
        Variant("chr1", 8, "T", "TCC", af=1.0),
        Variant("chr1", 12, "TACG", "T", af=1.0),
    ]

    for out_path, fa_obj in [(out_bam_no_fa, None), (out_bam_with_fa, Fasta(str(fasta_path)))]:
        stats = {"written_reads": 0, "variant_reads": 0, "added_variants": 0}
        with (
            pysam.AlignmentFile(in_bam_path, "rb") as in_bam,
            pysam.AlignmentFile(out_path, "wb", template=in_bam) as out_bam,
            open(tmp_path / f"{out_path.stem}.csv", "w") as out_csv,
        ):
            out_csv.write("chr,pos,ref,alt,af,cov,umis,sb\n")
            record = add_variants(in_bam, variants, out_csv, stats, ref_fasta=fa_obj)
            write_reads(in_bam, out_bam, record, stats)

        # Verify against `samtools calmd` ground truth
        calmd_path = tmp_path / f"{out_path.stem}_calmd.bam"
        with open(calmd_path, "wb") as calmd_fh:
            subprocess.run(["samtools", "calmd", "-b", str(out_path), str(fasta_path)], stdout=calmd_fh, stderr=subprocess.DEVNULL, check=True)

        with pysam.AlignmentFile(out_path, "rb") as got_b, pysam.AlignmentFile(calmd_path, "rb") as exp_b:
            got_by_name = {r.query_name: r for r in got_b}
            exp_by_name = {r.query_name: r for r in exp_b}

        # r1_AAAA must match samtools calmd in BOTH runs (even without -f!)
        assert got_by_name["r1_AAAA"].get_tag("MD") == exp_by_name["r1_AAAA"].get_tag("MD")
        assert got_by_name["r1_AAAA"].get_tag("NM") == exp_by_name["r1_AAAA"].get_tag("NM")

        # r2_CCCC gets MD/NM when ref_fasta is provided, and leaves them absent when not
        if fa_obj is not None:
            assert got_by_name["r2_CCCC"].get_tag("MD") == exp_by_name["r2_CCCC"].get_tag("MD")
            assert got_by_name["r2_CCCC"].get_tag("NM") == exp_by_name["r2_CCCC"].get_tag("NM")
        else:
            assert not got_by_name["r2_CCCC"].has_tag("MD")
            assert not got_by_name["r2_CCCC"].has_tag("NM")


def test_add_variants_ignores_secondary_supplementary_and_qcfail_reads(
    tmp_path, make_read, make_bam
):
    primary = make_read("r1_AAAA", "A" * 20, "20M", pos0=100, is_reverse=False)

    # Heavily clipped supplementary/secondary/qcfail alignments at the same locus
    # must neither blacklist the UMI nor inflate cov/sb.
    supp = make_read("r1_AAAA", "A" * 20, "15S5M", pos0=105, is_reverse=False)
    supp.flag |= 0x800
    sec = make_read("r2_CCCC", "A" * 20, "5M15S", pos0=105, is_reverse=True)
    sec.flag |= 0x100
    qcf = make_read("r3_GGGG", "A" * 20, "20M", pos0=100, is_reverse=True)
    qcf.flag |= 0x200

    in_bam_path = make_bam([primary, supp, sec, qcf], "non_primary.bam")
    out_bam_path = tmp_path / "non_primary_out.bam"
    out_csv_path = tmp_path / "non_primary_out.csv"

    # DEL at pos0=108..109 (1-based 109) would fail against 15S5M/5M15S if not filtered
    variants = [Variant("chr1", 109, "AA", "A", af=1.0)]
    stats = {"written_reads": 0, "variant_reads": 0, "added_variants": 0}

    with (
        pysam.AlignmentFile(in_bam_path, "rb") as in_bam,
        pysam.AlignmentFile(out_bam_path, "wb", template=in_bam) as out_bam,
        open(out_csv_path, "w") as out_csv,
    ):
        out_csv.write("chr,pos,ref,alt,af,cov,umis,sb\n")
        record = add_variants(in_bam, variants, out_csv, stats)
        write_reads(in_bam, out_bam, record, stats)

    assert stats["added_variants"] == 1
    assert stats["variant_reads"] == 1
    assert out_csv_path.read_text().strip().splitlines()[1].startswith("chr1,109,AA,A,1.0,1,1,")
