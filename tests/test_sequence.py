import pytest

from src.sequence import (
    complementarity_run,
    gc_content,
    homopolymer_runs,
    longest_homopolymer,
    melting_temperature,
    parse_fasta_records,
    parse_sequence,
    reverse_complement,
    three_prime_complementarity_run,
)


def test_parse_plain_text_strips_whitespace_numbers_and_case():
    assert parse_sequence(" 1 acgt\n2 ACGT ") == "ACGTACGT"


def test_parse_fasta_single_record():
    assert parse_sequence(">my gene\nACGT\nacgt\n") == "ACGTACGT"


def test_parse_fasta_records_multiple():
    records = parse_fasta_records(">a\nACGT\n>b description\nTTTT\n")
    assert records == [("a", "ACGT"), ("b description", "TTTT")]


def test_parse_multiple_fasta_records_rejected_for_design():
    with pytest.raises(ValueError, match="2 FASTA records"):
        parse_sequence(">a\nACGT\n>b\nTTTT\n")


def test_parse_invalid_character_named():
    with pytest.raises(ValueError, match="Invalid character"):
        parse_sequence("ACGTXACGT")


def test_parse_rna_input_gets_helpful_hint():
    with pytest.raises(ValueError, match="replace U with T"):
        parse_sequence("ACGUACGU")


def test_parse_empty_rejected():
    with pytest.raises(ValueError, match="empty"):
        parse_sequence("   ")


def test_reverse_complement():
    assert reverse_complement("AACGTN") == "NACGTT"


def test_gc_content_excludes_n():
    assert gc_content("ACGTNN") == 50.0
    assert gc_content("GGCC") == 100.0
    assert gc_content("AATT") == 0.0
    assert gc_content("NNNN") == 0.0


def test_homopolymer_detection():
    assert longest_homopolymer("AACCCCCC GT".replace(" ", "")) == (6, "C")
    runs = homopolymer_runs("AAAACGC TTTT".replace(" ", ""))
    assert runs == [
        {"base": "A", "length": 4, "start": 1},
        {"base": "T", "length": 4, "start": 8},
    ]


def test_tm_plausible_for_20mer_half_gc():
    tm = melting_temperature("ACGTACGTACGTACGTACGT")
    assert 50.0 < tm < 65.0


def test_tm_gc_rich_higher_than_at_rich():
    assert melting_temperature("GCGCGCGCGCGCGCGCGCGC") > melting_temperature(
        "ATATATATATATATATATAT"
    )


def test_tm_longer_primer_higher_than_shorter_same_composition():
    assert melting_temperature("ACGTACGTACGTACGTACGTACGT") > melting_temperature(
        "ACGTACGTACGT"
    )


def test_tm_rejects_n():
    with pytest.raises(ValueError, match="containing N"):
        melting_temperature("ACGTNACGTACGT")


def test_complementarity_run_heuristic():
    # ACGT is its own reverse complement, so the full run matches.
    assert complementarity_run("ACGT", "ACGT") == 4
    assert complementarity_run("AAAA", "AAAA") == 0


def test_three_prime_complementarity_run():
    assert three_prime_complementarity_run("TTTACGT", "ACGTAAA") >= 4
