import numpy as np
import pytest

from src.adding_variants import (
    calculate_sb,
    change_cigar,
    change_pos,
    check_indel_cigar,
    expand_cigar,
    get_umi_combination,
    get_umi_from_qname,
    groups_to_umis,
    umis_to_groups,
    unique_umis,
)
from src.variant import Variant


def test_unique_umis_preserves_order():
    umis = ["AAAA", "CCCC", "AAAA", "GGGG", "CCCC"]
    assert unique_umis(umis) == ["AAAA", "CCCC", "GGGG"]


@pytest.mark.parametrize(
    "qname,expected",
    [
        ("MISEQ:177:C3Y1KACXX:2:1101:1465:1937_GATTAGATT", "GATTAGATT"),
        ("MISEQ:177:C3Y1KACXX:2:1101:1465:1937:ACGTA", "ACGTA"),
        ("READ123-TTTTGGGG", "TTTTGGGG"),
    ],
)
def test_get_umi_from_qname(qname, expected):
    assert get_umi_from_qname(qname) == expected


def test_expand_cigar():
    assert expand_cigar("4M2I3M") == "MMMMIIMMM"
    assert expand_cigar("2S5M1D2M") == "SSMMMMMDMM"


def test_check_indel_cigar():
    assert check_indel_cigar("50M") is False
    assert check_indel_cigar("10M1I39M") is True
    assert check_indel_cigar("10M2D38M") is True
    assert check_indel_cigar("3S47M") is True


def test_change_cigar_insertion():
    v_ins = Variant("chr1", 10, "A", "ATT", af=0.5)
    assert change_cigar("10M", v_ins, pos=3) == "4M2I6M"


def test_change_cigar_deletion():
    v_del = Variant("chr1", 10, "GAA", "G", af=0.5)
    assert change_cigar("10M", v_del, pos=3) == "4M2D4M"


def test_change_pos_adjusts_for_clipping_and_indels(make_read):
    read_softclip = make_read("r1_AAAA", "ACGTACGTACGT", "2S10M", 100)
    assert change_pos(3, read_softclip) == (5, 5)

    read_del = make_read("r2_AAAA", "ACGTACGTAC", "5M1D5M", 100)
    assert change_pos(6, read_del) == (6, 7)
    assert change_pos(2, read_del) == (2, 2)  # ignores downstream 1D

    read_ins = make_read("r3_AAAA", "ACGTACGTACGT", "5M2I5M", 100)
    assert change_pos(6, read_ins) == (8, 8)
    assert change_pos(2, read_ins) == (2, 2)  # ignores downstream 2I

    read_hard_soft = make_read("r4_AAAA", "ACGTACGTACGT", "2H2S10M", 100)
    assert change_pos(3, read_hard_soft) == (5, 7)


def test_calculate_sb_balanced_and_biased():
    # Equal mutation rate on both strands -> 0 strand bias
    assert calculate_sb(5, 5, 5, 5) == pytest.approx(0.0)

    # All mutations on forward strand -> high strand bias
    assert calculate_sb(0, 5, 5, 0) == pytest.approx(2.0)


def test_calculate_sb_edge_cases_do_not_divide_by_zero():
    # Regression test (commit 64fa92f): mut_ratio == 0 or one empty strand
    assert calculate_sb(5, 0, 5, 0) == 0.0
    assert calculate_sb(0, 0, 5, 5) == pytest.approx(1.0)
    assert calculate_sb(0, 0, 0, 0) == 0.0


def test_umi_group_conversions():
    umi_groups = {"AAAA": "G1", "AAAT": "G1", "CCCC": "G2"}

    assert umis_to_groups(["AAAA", "AAAT", "CCCC", "TTTT"], umi_groups) == ["G1", "G2"]
    assert groups_to_umis(["G1"], umi_groups) == ["AAAA", "AAAT"]


def test_get_umi_combination_af_zero_and_one():
    umis = ["AAAA", "CCCC", "GGGG", "TTTT"]
    umis_fwd = ["AAAA", "CCCC"]
    umis_rev = ["GGGG", "TTTT"]

    v0 = Variant("chr1", 100, "A", "G", af=0.0)
    comb0, af0 = get_umi_combination(v0, umis, umis_fwd, umis_rev, umi_blacklist=[])
    assert comb0 == []
    assert af0 == 0

    v1 = Variant("chr1", 100, "A", "G", af=1.0)
    comb1, af1 = get_umi_combination(v1, umis, umis_fwd, umis_rev, umi_blacklist=["TTTT"])
    assert comb1 == ["AAAA", "CCCC", "GGGG"]
    assert af1 == pytest.approx(0.75)


def test_get_umi_combination_achieved_af_and_tie_handling():
    umis = [f"UMI{i}" for i in range(10)]
    umis_fwd = umis[:5]
    umis_rev = umis[5:]

    # 0.22 is closer to 2/10 (0.2) than 3/10 (0.3); achieved_af must match len(comb)/10
    v_round_down = Variant("chr1", 100, "A", "G", af=0.22)
    comb, af = get_umi_combination(v_round_down, umis, umis_fwd, umis_rev, umi_blacklist=[])
    assert len(comb) == 2
    assert af == pytest.approx(0.2)

    # Exact midpoint tie with binary-exact floats (1/4=0.25 vs 2/4=0.5, target=0.375)
    v_tie = Variant("chr1", 100, "A", "G", af=0.375)
    comb_tie, af_tie = get_umi_combination(
        v_tie, umis[:4], umis[:2], umis[2:4], umi_blacklist=[]
    )
    assert len(comb_tie) in (1, 2)
    assert af_tie == pytest.approx(len(comb_tie) / 4)

    # All UMIs blacklisted or empty UMIs must not crash
    assert get_umi_combination(v_round_down, umis[:2], umis[:1], umis[1:2], umi_blacklist=umis[:2]) == ([], 0)
    assert get_umi_combination(v_round_down, [], [], [], umi_blacklist=[]) == ([], 0)


def test_get_umi_combination_reproducible_with_seed():
    umis = ["AAAA", "CCCC", "GGGG", "TTTT"]
    umis_fwd = ["AAAA", "CCCC"]
    umis_rev = ["GGGG", "TTTT"]
    variant = Variant("chr1", 100, "A", "G", af=0.5)

    np.random.seed(12)
    comb_a, af_a = get_umi_combination(variant, umis, umis_fwd, umis_rev, umi_blacklist=[])

    np.random.seed(12)
    comb_b, af_b = get_umi_combination(variant, umis, umis_fwd, umis_rev, umi_blacklist=[])

    assert comb_a == comb_b
    assert af_a == pytest.approx(0.5)
    assert af_b == pytest.approx(0.5)
    assert len(comb_a) == 2


def test_get_umi_combination_scopes_groups_by_chromosome():
    # Regression test (commit 64fa92f): identical raw UMIs on chr1 and chr2 must not collide
    umi_groups = {
        "chr1": {"AAAA": "G_CHR1_A", "CCCC": "G_CHR1_B"},
        "chr2": {"AAAA": "G_CHR2_X", "GGGG": "G_CHR2_Y"},
    }
    variant = Variant("chr2", 200, "A", "T", af=1.0)
    comb, af = get_umi_combination(
        variant,
        umis=["AAAA", "GGGG"],
        umis_fwd=["AAAA"],
        umis_rev=["GGGG"],
        umi_blacklist=[],
        umi_groups=umi_groups,
    )
    assert set(comb) == {"AAAA", "GGGG"}
    assert af == pytest.approx(1.0)
