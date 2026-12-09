import json

import pytest

from src.examples import EXAMPLE_FASTA
from src.export import rows_to_csv, rows_to_json
from src.primers import design_primers
from src.sequence import parse_sequence, reverse_complement

TEMPLATE = parse_sequence(EXAMPLE_FASTA)


def test_primer_pairs_on_synthetic_template():
    pairs = design_primers(TEMPLATE, amplicon_min=150, amplicon_max=450, top_n=5)
    assert pairs
    for pair in pairs:
        assert 150 <= pair["amplicon_size"] <= 450
        assert pair["tm_difference"] <= 2.0
        assert 18 <= pair["forward"]["length"] <= 25
        assert 18 <= pair["reverse"]["length"] <= 25
        assert pair["score"] == pytest.approx(sum(pair["score_breakdown"].values()))


def test_primer_sequences_match_template():
    pair = design_primers(TEMPLATE, amplicon_min=150, amplicon_max=450, top_n=1)[0]
    forward = pair["forward"]
    reverse = pair["reverse"]
    assert TEMPLATE[forward["start"] - 1:forward["end"]] == forward["sequence"]
    binding = TEMPLATE[reverse["start"] - 1:reverse["end"]]
    assert reverse_complement(binding) == reverse["sequence"]
    assert pair["amplicon_size"] == reverse["end"] - forward["start"] + 1


def test_primer_pairs_ranked_by_score():
    pairs = design_primers(TEMPLATE, top_n=10)
    scores = [pair["score"] for pair in pairs]
    assert scores == sorted(scores, reverse=True)
    assert [pair["rank"] for pair in pairs] == list(range(1, len(pairs) + 1))


def test_no_pair_when_amplicon_longer_than_template():
    assert design_primers(TEMPLATE, amplicon_min=5000, amplicon_max=6000) == []


def test_no_pair_with_impossible_tm_range():
    assert design_primers(TEMPLATE, tm_min=90.0, tm_max=95.0) == []


def test_invalid_primer_length_range_rejected():
    with pytest.raises(ValueError, match="18-25"):
        design_primers(TEMPLATE, primer_len_min=10, primer_len_max=30)


def test_export_csv_flattens_nested_fields():
    rows = [{"rank": 1, "guide": "ACGT", "score_breakdown": {"gc_content": 30.0}}]
    csv_text = rows_to_csv(rows)
    assert "score_breakdown.gc_content" in csv_text.splitlines()[0]
    assert "ACGT" in csv_text


def test_export_json_round_trip():
    rows = [{"rank": 1, "offtarget_counts": {"mm0": 0, "mm1": 2}}]
    assert json.loads(rows_to_json(rows)) == rows


def test_export_empty_rows():
    assert rows_to_csv([]) == ""
    assert json.loads(rows_to_json([])) == []
