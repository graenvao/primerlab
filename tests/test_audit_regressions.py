import pytest

from src.crispr import design_guides
from src.export import flatten_row, rows_to_json
from src.offtarget import find_pam_sites
from src.primers import design_primers
from src.sequence import melting_temperature


SEQ = "ACGTACGTACGTACGTACGTAGG" + "ACGT" * 30


def test_external_reference_embedding_excludes_verified_own_locus():
    guide = design_guides(SEQ, reference="TTTT" + SEQ)[0]
    assert guide["offtarget_counts"]["mm0"] == 0


def test_unverified_reference_does_not_exclude_same_coordinate_site():
    # Same guide/PAM at the same coordinate, but the full input sequence does
    # not occur in this reference, so coordinate identity is unverified.
    reference = SEQ[:23] + "TTTT" * 30
    guide = design_guides(SEQ, reference=reference)[0]
    assert guide["offtarget_counts"]["mm0"] == 1


def test_ambiguous_pam_bases_are_not_sites():
    assert find_pam_sites("ACGTACGTACGTACGTACGTNGG") == []
    assert find_pam_sites("CCNACGTACGTACGTACGTACGTA") == []


def test_primer_validation_runs_before_length_early_return():
    with pytest.raises(ValueError):
        design_primers("ACGT" * 10, amplicon_min=500, amplicon_max=150, gc_min=float("nan"))


def test_nonfinite_parameters_are_rejected():
    with pytest.raises(ValueError):
        melting_temperature("ACGTACGT", na_mm=float("nan"))
    with pytest.raises(ValueError):
        design_guides(SEQ, gc_min=float("inf"))


def test_strict_json_and_flatten_collisions():
    with pytest.raises(ValueError):
        rows_to_json([{"x": float("nan")}])
    with pytest.raises(ValueError):
        flatten_row({"a.b": 1, "a": {"b": 2}})
