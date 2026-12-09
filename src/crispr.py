"""SpCas9 CRISPR guide design with transparent heuristic scoring.

The composite score ranks candidates using simple, documented rules
(GC content, homopolymers, poly-T, self-complementarity, melting
temperature, and off-target counts inside the provided reference).
It is a heuristic ranking for shortlisting, not a validated on-target
efficacy predictor in the class of Azimuth / Rule Set 2, and it must not
be read as a probability that a guide will cut.
"""

from __future__ import annotations

from .offtarget import MAX_REFERENCE_LENGTH, find_pam_sites, scan_offtargets
from .sequence import (
    complementarity_run,
    gc_content,
    homopolymer_runs,
    melting_temperature,
    parse_sequence,
)

SCORE_WEIGHTS = {
    "gc_content": 30,
    "off_target": 25,
    "homopolymer": 20,
    "self_complementarity": 15,
    "melting_temperature": 10,
}


def _gc_component(gc: float) -> float:
    """30 points for 40-60% GC, tapering to 0 at 15% and 85%."""
    if 40.0 <= gc <= 60.0:
        return 30.0
    distance = (40.0 - gc) if gc < 40.0 else (gc - 60.0)
    return round(max(0.0, 30.0 * (1.0 - distance / 25.0)), 2)


def _homopolymer_component(guide: str) -> float:
    """20 points, minus 12 for a poly-T run (TTTT), minus 4 per other run."""
    score = 20.0
    for run in homopolymer_runs(guide, min_length=4):
        if run["base"] == "T":
            score -= 12.0
        else:
            score -= 4.0
        if run["length"] >= 5:
            score -= 4.0
    return max(0.0, score)


def _self_complementarity_component(run: int) -> float:
    """15 points for a complementary run of 3 or less, then minus 3 per base."""
    if run <= 3:
        return 15.0
    return max(0.0, 15.0 - 3.0 * (run - 3))


def _tm_component(tm: float) -> float:
    """10 points for a guide Tm estimate of 55-65 C, tapering outside."""
    if 55.0 <= tm <= 65.0:
        return 10.0
    distance = (55.0 - tm) if tm < 55.0 else (tm - 65.0)
    return round(max(0.0, 10.0 * (1.0 - distance / 15.0)), 2)


def _offtarget_component(counts: dict) -> float:
    """25 points, penalised by near-match sites in the provided reference."""
    penalty = (
        25.0 * counts["mm0"]
        + 8.0 * counts["mm1"]
        + 3.0 * counts["mm2"]
        + 1.0 * counts["mm3"]
    )
    return max(0.0, 25.0 - penalty)


def score_guide(guide: str, offtarget_counts: dict) -> dict:
    """Transparent score breakdown for one guide. Components sum to the total."""
    gc = gc_content(guide)
    tm = melting_temperature(guide)
    self_run = complementarity_run(guide, guide)
    breakdown = {
        "gc_content": _gc_component(gc),
        "off_target": _offtarget_component(offtarget_counts),
        "homopolymer": _homopolymer_component(guide),
        "self_complementarity": _self_complementarity_component(self_run),
        "melting_temperature": _tm_component(tm),
    }
    return {
        "score": round(sum(breakdown.values()), 2),
        "score_breakdown": breakdown,
        "gc_percent": gc,
        "tm_c": tm,
        "self_complementarity_run": self_run,
    }


def design_guides(
    sequence: str,
    reference: str | None = None,
    gc_min: float = 20.0,
    gc_max: float = 80.0,
    top_n: int | None = None,
) -> list[dict]:
    """Find and rank SpCas9 guides (20 nt, NGG PAM) on both strands.

    ``sequence`` and ``reference`` accept plain text or single-record FASTA.
    When ``reference`` is omitted, off-targets are scanned within the input
    sequence itself. A site at the guide's own strand and start position in
    the reference is treated as the guide's own locus and excluded from its
    off-target counts. Positions are 1-based protospacer coordinates on the
    forward input sequence (see offtarget.find_pam_sites).
    """
    seq = parse_sequence(sequence)
    ref = parse_sequence(reference) if reference else seq
    if len(ref) > MAX_REFERENCE_LENGTH:
        raise ValueError(
            f"Reference sequence is {len(ref):,} bp, above the "
            f"{MAX_REFERENCE_LENGTH:,} bp limit for this scan. "
            "Paste a smaller region around your target instead."
        )
    if not (0.0 <= gc_min <= gc_max <= 100.0):
        raise ValueError("GC filter must satisfy 0 <= gc_min <= gc_max <= 100.")
    if top_n is not None and top_n < 1:
        raise ValueError("top_n must be at least 1.")

    ref_sites = find_pam_sites(ref)
    results: list[dict] = []
    for site in find_pam_sites(seq):
        guide = site["guide"]
        gc = gc_content(guide)
        if gc < gc_min or gc > gc_max:
            continue
        scan = scan_offtargets(
            guide,
            ref,
            exclude_site=(site["strand"], site["start"]),
            sites=ref_sites,
        )
        scored = score_guide(guide, scan["counts"])
        results.append({
            "guide": guide,
            "pam": site["pam"],
            "strand": site["strand"],
            "start": site["start"],
            "end": site["end"],
            "gc_percent": scored["gc_percent"],
            "tm_c": scored["tm_c"],
            "poly_t": "TTTT" in guide,
            "homopolymer_runs": homopolymer_runs(guide, min_length=4),
            "self_complementarity_run": scored["self_complementarity_run"],
            "offtarget_counts": scan["counts"],
            "score": scored["score"],
            "score_breakdown": scored["score_breakdown"],
        })
    results.sort(key=lambda r: (-r["score"], r["start"], r["strand"]))
    if top_n is not None:
        results = results[:top_n]
    for rank, result in enumerate(results, start=1):
        result["rank"] = rank
    return results
