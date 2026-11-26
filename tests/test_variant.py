import pytest

from src.variant import Variant


def test_snv_attributes():
    v = Variant("chr4", 102584763, "A", "C", af=0.33)

    assert v.type == "SNV"
    assert v.length == 1
    assert v.pos1 == 102584763
    assert v.pos0 == 102584762  # 0-based coordinate for pysam


def test_mnv_attributes():
    v = Variant("chr1", 100, "AT", "GC", af=0.5)

    assert v.type == "MNV"
    assert v.length == 2


def test_insertion_attributes():
    v = Variant("chr4", 102584780, "T", "TC", af=0.5)

    assert v.type == "INS"
    assert v.length == 1
    assert v.indel_seq == "C"


def test_deletion_attributes():
    v = Variant("chr4", 102584775, "GAAA", "G", af=1.0)

    assert v.type == "DEL"
    assert v.length == 3
    assert v.indel_seq == "AAA"


@pytest.mark.parametrize(
    "ref,alt",
    [
        ("A", "GC"),     # length mismatch without shared anchor base
        ("AT", "G"),     # deletion without shared anchor base
        ("ACG", "AT"),   # complex/unnormalized deletion
        ("AT", "ACGT"),  # complex/unnormalized insertion
    ],
)
def test_invalid_variant_raises_value_error(ref, alt):
    with pytest.raises(ValueError, match="Invalid variant type"):
        Variant("chr1", 100, ref, alt)


@pytest.mark.parametrize("bad_af", [-0.1, 1.1])
def test_invalid_af_raises_value_error(bad_af):
    with pytest.raises(ValueError, match="Allele frequency"):
        Variant("chr1", 100, "A", "G", af=bad_af)


def test_variant_equality_and_hash():
    v1 = Variant("chr1", 500, "A", "G", af=0.1)
    v2 = Variant("chr1", 500, "A", "G", af=0.9)
    v3 = Variant("chr1", 501, "A", "G", af=0.1)

    assert v1 == v2
    assert hash(v1) == hash(v2)
    assert v1 != v3
    assert len({v1, v2, v3}) == 2


def test_variant_sorting_order():
    v_chrx = Variant("chrX", 10, "A", "G")
    v_chr10 = Variant("chr10", 5, "A", "G")
    v_chr2_late = Variant("chr2", 200, "A", "G")
    v_chr2_early = Variant("chr2", 50, "A", "G")
    v_non_ucsc = Variant("1", 1, "A", "G")

    ordered = sorted([v_non_ucsc, v_chrx, v_chr10, v_chr2_late, v_chr2_early])
    assert ordered == [v_chr2_early, v_chr2_late, v_chr10, v_chrx, v_non_ucsc]


def test_variant_str_formatting():
    v_with_af = Variant("chr1", 100, "A", "T", af=0.25)
    v_zero_af = Variant("chr1", 100, "A", "T", af=0.0)
    v_no_af = Variant("chr1", 100, "A", "T")

    assert str(v_with_af) == "chr1:100A>T (AF=0.25)"
    assert str(v_zero_af) == "chr1:100A>T (AF=0.00)"
    assert str(v_no_af) == "chr1:100A>T"
