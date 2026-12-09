import pytest

from src.crispr import design_guides, score_guide
from src.offtarget import find_pam_sites, scan_offtargets
from src.sequence import reverse_complement

GUIDE = "AGCTTAGGCATCGATCGATA"


def test_forward_strand_pam_exact():
    seq = "ACGTACGTACGTACGTACGT" + "AGG"
    sites = find_pam_sites(seq)
    assert sites == [{
        "guide": "ACGTACGTACGTACGTACGT",
        "pam": "AGG",
        "strand": "+",
        "start": 1,
        "end": 20,
    }]


def test_reverse_strand_pam_exact():
    guide = "ACGTACGTACGTACGTACGT"
    seq = "CCA" + reverse_complement(guide)
    sites = find_pam_sites(seq)
    assert sites == [{
        "guide": guide,
        "pam": "TGG",
        "strand": "-",
        "start": 4,
        "end": 23,
    }]


def test_design_guides_reports_positions_and_breakdown():
    results = design_guides(GUIDE + "AGG")
    assert len(results) == 1
    result = results[0]
    assert result["guide"] == GUIDE
    assert result["strand"] == "+"
    assert (result["start"], result["end"]) == (1, 20)
    assert result["pam"] == "AGG"
    assert result["rank"] == 1
    assert result["score"] == pytest.approx(sum(result["score_breakdown"].values()))
    assert result["offtarget_counts"] == {"mm0": 0, "mm1": 0, "mm2": 0, "mm3": 0}


def test_poly_t_flag_and_penalty():
    guide = "TTTTACGTACGTACGTACGT"
    results = design_guides(guide + "AGG")
    assert len(results) == 1
    assert results[0]["poly_t"] is True
    assert results[0]["score_breakdown"]["homopolymer"] <= 8.0


def test_gc_filter_excludes_extreme_guide():
    seq = "ATATATATATATATATATAT" + "AGG"
    assert design_guides(seq) == []
    assert len(design_guides(seq, gc_min=0.0)) == 1


def test_top_n_limit_and_ranking_order():
    seq = (GUIDE + "AGG" + "ATAT" + "TTTTACGTACGTACGTACGT" + "AGG")
    results = design_guides(seq, top_n=1)
    assert len(results) == 1
    assert results[0]["rank"] == 1


def test_score_guide_offtarget_penalty():
    clean = score_guide(GUIDE, {"mm0": 0, "mm1": 0, "mm2": 0, "mm3": 0})
    dirty = score_guide(GUIDE, {"mm0": 1, "mm1": 0, "mm2": 0, "mm3": 0})
    assert clean["score_breakdown"]["off_target"] == 25.0
    assert dirty["score_breakdown"]["off_target"] == 0.0
    assert dirty["score"] < clean["score"]


def _mutate(guide, positions):
    bases = list(guide)
    for pos in positions:
        bases[pos] = "A" if bases[pos] != "A" else "C"
    return "".join(bases)


def test_offtarget_counts_hand_built_reference():
    variants = [
        GUIDE,                       # own site, excluded
        _mutate(GUIDE, [0]),         # 1 mismatch
        _mutate(GUIDE, [0, 5]),      # 2 mismatches
        _mutate(GUIDE, [0, 5, 10]),  # 3 mismatches
        _mutate(GUIDE, [0, 5, 10, 15]),  # 4 mismatches, not counted
    ]
    reference = "ATAT".join(variant + "AGG" for variant in variants)
    scan = scan_offtargets(GUIDE, reference, exclude_site=("+", 1))
    assert scan["counts"] == {"mm0": 0, "mm1": 1, "mm2": 1, "mm3": 1}
    assert [m["mismatches"] for m in scan["matches"]] == [1, 2, 3]


def test_offtarget_exact_duplicate_on_reverse_strand():
    reference = GUIDE + "AGG" + "ATAT" + "CCA" + reverse_complement(GUIDE)
    scan = scan_offtargets(GUIDE, reference, exclude_site=("+", 1))
    assert scan["counts"] == {"mm0": 1, "mm1": 0, "mm2": 0, "mm3": 0}
    assert scan["matches"][0]["strand"] == "-"


def test_offtarget_reference_length_guard():
    reference = "ACGT" * 60_000  # 240,000 bp, above the 200,000 bp limit
    with pytest.raises(ValueError, match="above the"):
        scan_offtargets(GUIDE, reference)


def test_guide_with_n_skipped():
    seq = "ACGTNCGTACGTACGTACGT" + "AGG"
    assert find_pam_sites(seq) == []
