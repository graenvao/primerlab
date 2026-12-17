"""Off-target scanning within a user-provided reference sequence.

This is deliberately not a genome-wide search. It only looks at
PAM-adjacent 20 nt sites inside the reference the user supplies (by
default, the input sequence itself), on both strands, and counts how many
differ from a guide by 0, 1, 2 or 3 mismatches.
"""

from __future__ import annotations

from .sequence import parse_sequence, reverse_complement, validate_sequence

GUIDE_LENGTH = 20
MAX_REFERENCE_LENGTH = 200_000


def find_pam_sites(seq: str) -> list[dict]:
    """All SpCas9 NGG PAM-adjacent 20 nt sites on both strands.

    Coordinate convention: ``start`` and ``end`` are 1-based positions of
    the 20 nt protospacer on the forward reference sequence, inclusive.
    ``guide`` and ``pam`` are written 5' to 3' on the strand the guide
    targets, so a reverse-strand guide is the reverse complement of the
    forward reference segment between ``start`` and ``end``.
    Sites whose protospacer or PAM contains N are skipped.
    """
    seq = validate_sequence(seq)
    sites: list[dict] = []
    for i in range(len(seq) - GUIDE_LENGTH - 2):
        # Forward strand: 20 nt guide followed by NGG.
        pam = seq[i + GUIDE_LENGTH:i + GUIDE_LENGTH + 3]
        if pam[1:] == "GG" and pam[0] != "N":
            guide = seq[i:i + GUIDE_LENGTH]
            if "N" not in guide:
                sites.append({
                    "guide": guide,
                    "pam": pam,
                    "strand": "+",
                    "start": i + 1,
                    "end": i + GUIDE_LENGTH,
                })
        # Reverse strand: CCN on the forward sequence, protospacer after it.
        forward_pam = seq[i:i + 3]
        if forward_pam[:2] == "CC" and forward_pam[2] != "N":
            segment = seq[i + 3:i + 3 + GUIDE_LENGTH]
            if "N" not in segment:
                sites.append({
                    "guide": reverse_complement(segment),
                    "pam": reverse_complement(forward_pam),
                    "strand": "-",
                    "start": i + 4,
                    "end": i + 3 + GUIDE_LENGTH,
                })
    return sites


def _mismatches(a: str, b: str, limit: int) -> int:
    """Hamming distance, stopping early once it exceeds ``limit``."""
    count = 0
    for x, y in zip(a, b):
        if x != y:
            count += 1
            if count > limit:
                return count
    return count


def scan_offtargets(
    guide: str,
    reference: str,
    exclude_site: tuple[str, int] | None = None,
    max_mismatches: int = 3,
    sites: list[dict] | None = None,
) -> dict:
    """Count PAM-adjacent sites in ``reference`` similar to ``guide``.

    ``exclude_site`` is a (strand, start) pair identifying the guide's own
    locus, which is not counted. Returns counts by mismatch level plus the
    matching sites for inspection.
    """
    guide = validate_sequence(guide)
    if len(guide) != GUIDE_LENGTH or "N" in guide:
        raise ValueError("Off-target scanning needs a 20 nt guide without N bases.")
    reference = parse_sequence(reference)
    if len(reference) > MAX_REFERENCE_LENGTH:
        raise ValueError(
            f"Reference sequence is {len(reference):,} bp, above the "
            f"{MAX_REFERENCE_LENGTH:,} bp limit for this in-browser scan. "
            "Paste a smaller region around your target instead."
        )
    if sites is None:
        sites = find_pam_sites(reference)

    counts = {"mm0": 0, "mm1": 0, "mm2": 0, "mm3": 0}
    matches: list[dict] = []
    for site in sites:
        if exclude_site is not None and (site["strand"], site["start"]) == exclude_site:
            continue
        distance = _mismatches(guide, site["guide"], max_mismatches)
        if distance <= max_mismatches:
            counts[f"mm{distance}"] += 1
            matches.append({**site, "mismatches": distance})
    return {"counts": counts, "matches": matches}
