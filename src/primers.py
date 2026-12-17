"""PCR primer pair design with transparent heuristic scoring.

Candidate primers are filtered on GC content, nearest-neighbour melting
temperature, homopolymer runs and a longest-complementary-run dimer
heuristic, then pairs are ranked by a documented composite score.
The dimer check is a screening heuristic, not a thermodynamic duplex
calculation. Always validate primers experimentally.
"""

from __future__ import annotations

import math

from .sequence import (
    complementarity_run,
    gc_content,
    longest_homopolymer,
    melting_temperature,
    parse_sequence,
    reverse_complement,
    three_prime_complementarity_run,
)

SCORE_WEIGHTS = {
    "tm_match": 30,
    "tm_difference": 20,
    "gc_content": 20,
    "dimer_screen": 20,
    "gc_clamp": 10,
}


def _individual_score(primer: dict, tm_target: float) -> float:
    """Rank length variants at one position; higher is better."""
    score = 100.0
    score -= 4.0 * abs(primer["tm_c"] - tm_target)
    score -= 1.5 * abs(primer["gc_percent"] - 50.0)
    if primer["gc_clamp"]:
        score += 5.0
    score -= 3.0 * max(0, primer["self_complementarity_run"] - 3)
    return score


def _candidate(
    primer_seq: str,
    start: int,
    end: int,
    gc_min: float,
    gc_max: float,
    tm_min: float,
    tm_max: float,
    max_homopolymer: int,
    max_self_run: int,
) -> dict | None:
    """Build a primer record if it passes all single-primer filters.

    ``start``/``end`` are 1-based binding-site coordinates on the forward
    template, inclusive. The primer sequence is written 5' to 3'.
    """
    if "N" in primer_seq:
        return None
    gc = gc_content(primer_seq)
    if gc < gc_min or gc > gc_max:
        return None
    run_length, _ = longest_homopolymer(primer_seq)
    if run_length > max_homopolymer:
        return None
    tm = melting_temperature(primer_seq)
    if tm < tm_min or tm > tm_max:
        return None
    self_run = complementarity_run(primer_seq, primer_seq)
    if self_run > max_self_run:
        return None
    return {
        "sequence": primer_seq,
        "length": len(primer_seq),
        "start": start,
        "end": end,
        "gc_percent": gc,
        "tm_c": tm,
        "gc_clamp": primer_seq[-1] in "GC",
        "longest_homopolymer": run_length,
        "self_complementarity_run": self_run,
    }


def _dimer_component(forward: dict, reverse: dict, hetero_run: int, three_prime_run: int) -> float:
    worst = max(
        forward["self_complementarity_run"],
        reverse["self_complementarity_run"],
        hetero_run,
    )
    score = 20.0
    if worst > 3:
        score -= 3.0 * (worst - 3)
    if three_prime_run > 3:
        score -= 2.0 * (three_prime_run - 3)
    return max(0.0, score)


def design_primers(
    template: str,
    amplicon_min: int = 150,
    amplicon_max: int = 450,
    primer_len_min: int = 18,
    primer_len_max: int = 25,
    gc_min: float = 35.0,
    gc_max: float = 65.0,
    tm_min: float = 55.0,
    tm_max: float = 65.0,
    max_tm_diff: float = 2.0,
    max_homopolymer: int = 4,
    max_dimer_run: int = 6,
    top_n: int = 10,
) -> list[dict]:
    """Design ranked PCR primer pairs for a template sequence.

    Returns an empty list when no pair passes the filters; widen the
    amplicon, Tm or GC ranges and try again. Amplicon size counts from the
    first base of the forward primer binding site to the last base of the
    reverse primer binding site, inclusive.
    """
    seq = parse_sequence(template)
    numeric = [gc_min, gc_max, tm_min, tm_max, max_tm_diff]
    if not all(math.isfinite(value) for value in numeric):
        raise ValueError("Primer design parameters must be finite numbers.")
    if not (18 <= primer_len_min <= primer_len_max <= 25):
        raise ValueError("Primer length range must lie within 18-25 nt.")
    if amplicon_min < 2 * primer_len_min or amplicon_max < amplicon_min:
        raise ValueError(
            "Amplicon range is invalid: the minimum must fit both primers "
            "and not exceed the maximum."
        )
    if not (0.0 <= gc_min <= gc_max <= 100.0):
        raise ValueError("GC filter must satisfy 0 <= gc_min <= gc_max <= 100.")
    if tm_min > tm_max or max_tm_diff < 0:
        raise ValueError("Tm range or maximum Tm difference is invalid.")
    if top_n < 1:
        raise ValueError("top_n must be at least 1.")
    if len(seq) > 50_000:
        raise ValueError("Template sequence is above the 50,000 bp limit for primer design.")
    if amplicon_min > len(seq):
        return []

    tm_target = (tm_min + tm_max) / 2.0

    # Best forward primer per start position.
    forward_by_start: dict[int, dict] = {}
    for start0 in range(0, len(seq) - primer_len_min + 1):
        best = None
        for length in range(primer_len_min, primer_len_max + 1):
            if start0 + length > len(seq):
                break
            cand = _candidate(
                seq[start0:start0 + length], start0 + 1, start0 + length,
                gc_min, gc_max, tm_min, tm_max, max_homopolymer, max_dimer_run,
            )
            if cand and (best is None or _individual_score(cand, tm_target) > _individual_score(best, tm_target)):
                best = cand
        if best:
            forward_by_start[best["start"]] = best

    # Best reverse primer per amplicon end position.
    reverse_by_end: dict[int, dict] = {}
    for end0 in range(primer_len_min, len(seq) + 1):  # end0 is exclusive
        best = None
        for length in range(primer_len_min, primer_len_max + 1):
            start0 = end0 - length
            if start0 < 0:
                break
            binding = seq[start0:end0]
            cand = _candidate(
                reverse_complement(binding), start0 + 1, end0,
                gc_min, gc_max, tm_min, tm_max, max_homopolymer, max_dimer_run,
            )
            if cand and (best is None or _individual_score(cand, tm_target) > _individual_score(best, tm_target)):
                best = cand
        if best:
            reverse_by_end[best["end"]] = best

    pairs: list[dict] = []
    for forward in forward_by_start.values():
        for end in range(forward["start"] + amplicon_min - 1,
                         forward["start"] + amplicon_max):
            reverse = reverse_by_end.get(end)
            if reverse is None:
                continue
            if reverse["start"] <= forward["end"]:
                continue  # primers must not overlap
            tm_diff = round(abs(forward["tm_c"] - reverse["tm_c"]), 2)
            if tm_diff > max_tm_diff:
                continue
            hetero_run = complementarity_run(forward["sequence"], reverse["sequence"])
            if hetero_run > max_dimer_run:
                continue
            three_prime_run = max(
                three_prime_complementarity_run(forward["sequence"], reverse["sequence"]),
                three_prime_complementarity_run(reverse["sequence"], forward["sequence"]),
            )
            breakdown = {
                "tm_match": round(max(0.0, 30.0 - 3.0 * (
                    abs(forward["tm_c"] - tm_target) + abs(reverse["tm_c"] - tm_target)
                )), 2),
                "tm_difference": round(max(0.0, 20.0 - 6.0 * tm_diff), 2),
                "gc_content": round(max(0.0, 20.0 - 0.5 * (
                    abs(forward["gc_percent"] - 50.0) + abs(reverse["gc_percent"] - 50.0)
                )), 2),
                "dimer_screen": round(_dimer_component(forward, reverse, hetero_run, three_prime_run), 2),
                "gc_clamp": float(
                    (5.0 if forward["gc_clamp"] else 0.0)
                    + (5.0 if reverse["gc_clamp"] else 0.0)
                ),
            }
            pairs.append({
                "forward": forward,
                "reverse": reverse,
                "amplicon_size": end - forward["start"] + 1,
                "amplicon_start": forward["start"],
                "amplicon_end": end,
                "tm_difference": round(tm_diff, 2),
                "hetero_dimer_run": hetero_run,
                "three_prime_dimer_run": three_prime_run,
                "score": round(sum(breakdown.values()), 2),
                "score_breakdown": breakdown,
            })

    pairs.sort(key=lambda p: (-p["score"], p["amplicon_size"], p["amplicon_start"]))
    pairs = pairs[:top_n]
    for rank, pair in enumerate(pairs, start=1):
        pair["rank"] = rank
    return pairs
