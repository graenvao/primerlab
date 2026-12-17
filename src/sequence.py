"""DNA sequence parsing and basic sequence properties.

Melting temperature uses the SantaLucia (1998) unified nearest-neighbour
parameters, implemented here directly so the assumptions stay visible.
Default conditions: 50 mM monovalent salt (Na+) and 250 nM primer.
These are estimates for ranking and comparison, not a substitute for the
calculation conditions of a specific polymerase or buffer system.
"""

from __future__ import annotations

import math
import re

VALID_BASES = set("ACGTN")
_COMPLEMENT = str.maketrans("ACGTN", "TGCAN")

# SantaLucia unified nearest-neighbour parameters.
# dinucleotide (5' to 3' on one strand): (dH kcal/mol, dS cal/mol/K)
_NN = {
    "AA": (-7.9, -22.2), "TT": (-7.9, -22.2),
    "AT": (-7.2, -20.4),
    "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7), "TG": (-8.5, -22.7),
    "GT": (-8.4, -22.4), "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0), "AG": (-7.8, -21.0),
    "GA": (-8.2, -22.2), "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2),
    "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9), "CC": (-8.0, -19.9),
}


def _clean(raw: str) -> str:
    """Remove whitespace and position numbers, then uppercase."""
    return re.sub(r"[\s0-9]", "", raw).upper()


def validate_sequence(seq: str) -> str:
    """Validate a cleaned sequence and return it, or raise ValueError."""
    if not seq:
        raise ValueError("Sequence is empty. Paste a DNA sequence and try again.")
    invalid = sorted(set(seq) - VALID_BASES)
    if invalid:
        shown = ", ".join(repr(c) for c in invalid)
        hint = ""
        if "U" in invalid:
            hint = " This looks like RNA: replace U with T for DNA input."
        raise ValueError(
            f"Invalid character(s) in sequence: {shown}. "
            f"Only A, C, G, T and N are accepted.{hint}"
        )
    return seq


def parse_fasta_records(text: str) -> list[tuple[str, str]]:
    """Parse FASTA text into (header, sequence) records."""
    records: list[tuple[str, str]] = []
    header: str | None = None
    chunks: list[str] = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, validate_sequence(_clean("".join(chunks)))))
            header = line[1:].strip() or "unnamed"
            chunks = []
        elif header is None:
            raise ValueError("FASTA sequence data found before any '>' header line.")
        else:
            chunks.append(line)
    if header is not None:
        records.append((header, validate_sequence(_clean("".join(chunks)))))
    if not records:
        raise ValueError("No FASTA record found. A FASTA record starts with a '>' line.")
    return records


def parse_sequence(text: str) -> str:
    """Parse plain-text or single-record FASTA input into a DNA sequence.

    Whitespace and position numbers are stripped. Input is uppercased.
    Multiple FASTA records are rejected so records are never silently merged.
    """
    if text is None or not str(text).strip():
        raise ValueError("Sequence is empty. Paste a DNA sequence and try again.")
    text = str(text)
    if ">" in text:
        records = parse_fasta_records(text)
        if len(records) > 1:
            raise ValueError(
                f"Found {len(records)} FASTA records. PrimerLab designs against "
                "one sequence at a time, so paste a single record."
            )
        return records[0][1]
    return validate_sequence(_clean(text))


def reverse_complement(seq: str) -> str:
    """Reverse complement of a DNA sequence (N stays N)."""
    return validate_sequence(_clean(seq)).translate(_COMPLEMENT)[::-1]


def gc_content(seq: str) -> float:
    """GC percentage among A/C/G/T bases. N bases are excluded.

    Returns 0.0 when the sequence contains no A/C/G/T bases.
    """
    seq = validate_sequence(_clean(seq))
    called = [b for b in seq if b != "N"]
    if not called:
        return 0.0
    gc = sum(1 for b in called if b in "GC")
    return round(100.0 * gc / len(called), 2)


def longest_homopolymer(seq: str) -> tuple[int, str]:
    """Return (length, base) of the longest single-base run."""
    seq = validate_sequence(_clean(seq))
    best_len, best_base = 1, seq[0]
    run_len, run_base = 1, seq[0]
    for base in seq[1:]:
        if base == run_base:
            run_len += 1
        else:
            run_base, run_len = base, 1
        if run_len > best_len:
            best_len, best_base = run_len, run_base
    return best_len, best_base


def homopolymer_runs(seq: str, min_length: int = 4) -> list[dict]:
    """All homopolymer runs of at least ``min_length`` bases.

    Positions are 1-based start positions in the given sequence.
    """
    seq = validate_sequence(_clean(seq))
    runs: list[dict] = []
    start = 0
    for i in range(1, len(seq) + 1):
        if i == len(seq) or seq[i] != seq[start]:
            length = i - start
            if length >= min_length:
                runs.append({"base": seq[start], "length": length, "start": start + 1})
            start = i
    return runs


def melting_temperature(
    seq: str,
    na_mm: float = 50.0,
    primer_nm: float = 250.0,
) -> float:
    """Nearest-neighbour melting temperature in degrees Celsius.

    SantaLucia (1998) unified parameters with initiation terms for terminal
    A/T and G/C pairs, a symmetry correction for self-complementary
    sequences, and the SantaLucia salt correction for monovalent cations.
    Defaults: 50 mM Na+, 250 nM primer. Sequences containing N are rejected
    because their thermodynamics are undefined.
    """
    seq = validate_sequence(_clean(seq))
    if "N" in seq:
        raise ValueError("Melting temperature is undefined for sequences containing N.")
    if len(seq) < 2:
        raise ValueError("Melting temperature needs a sequence of at least 2 bases.")
    if not math.isfinite(na_mm) or not math.isfinite(primer_nm) or na_mm <= 0 or primer_nm <= 0:
        raise ValueError("Salt and primer concentrations must be positive finite numbers.")

    dh = 0.0  # kcal/mol
    ds = 0.0  # cal/mol/K
    for i in range(len(seq) - 1):
        step_dh, step_ds = _NN[seq[i:i + 2]]
        dh += step_dh
        ds += step_ds
    # Initiation terms, one per end.
    for terminal in (seq[0], seq[-1]):
        if terminal in "GC":
            dh += 0.1
            ds += -2.8
        else:
            dh += 2.3
            ds += 4.1
    self_complementary = seq == reverse_complement(seq)
    if self_complementary:
        ds += -1.4
    # Salt correction (SantaLucia 1998): ds adjusted for [Na+].
    ds += 0.368 * (len(seq) - 1) * math.log(na_mm / 1000.0)

    gas_constant = 1.987  # cal/mol/K
    concentration = primer_nm * 1e-9
    divisor = concentration if self_complementary else concentration / 4.0
    tm_kelvin = (dh * 1000.0) / (ds + gas_constant * math.log(divisor))
    return round(tm_kelvin - 273.15, 2)


def longest_common_substring_len(a: str, b: str) -> int:
    """Length of the longest substring shared by ``a`` and ``b``."""
    if not a or not b:
        return 0
    previous = [0] * (len(b) + 1)
    best = 0
    for i in range(1, len(a) + 1):
        current = [0] * (len(b) + 1)
        ai = a[i - 1]
        for j in range(1, len(b) + 1):
            if ai == b[j - 1]:
                current[j] = previous[j - 1] + 1
                if current[j] > best:
                    best = current[j]
        previous = current
    return best


def complementarity_run(a: str, b: str) -> int:
    """Longest antiparallel complementary run between two oligos.

    Heuristic only: the longest substring of ``a`` that appears in the
    reverse complement of ``b``. It ignores bulges, mismatches inside a run,
    and actual duplex thermodynamics, so treat it as a screening flag.
    """
    a = validate_sequence(_clean(a))
    b = validate_sequence(_clean(b))
    if "N" in a or "N" in b:
        return 0
    rc_b = reverse_complement(b)
    for length in range(min(len(a), len(b)), 0, -1):
        if any(a[i:i + length] in rc_b for i in range(len(a) - length + 1)):
            return length
    return 0


def three_prime_complementarity_run(a: str, b: str) -> int:
    """Longest complementary run anchored at the 3' end of ``a``.

    Heuristic dimer screen: the longest suffix of ``a`` found in the reverse
    complement of ``b``. 3' anchored complementarity is the pattern most
    likely to be extended by a polymerase.
    """
    a = validate_sequence(_clean(a))
    b = validate_sequence(_clean(b))
    if "N" in a or "N" in b:
        return 0
    rc_b = reverse_complement(b)
    for length in range(len(a), 0, -1):
        if a[-length:] in rc_b:
            return length
    return 0
