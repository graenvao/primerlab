# PrimerLab

CRISPR guide and PCR primer design with transparent, rule-based scoring.

PrimerLab is a small bioinformatics tool by Muhammad Revo Akbar Alrasyid
(Revo), a 2nd-year Bioengineering student at Dalian University of Technology.
It sits alongside BioPrep Validator (wet-lab calculations) and PlantDoc AI
(plant disease imaging) as a first sequence-analysis project: deterministic
rules, visible scoring, and honest limitations instead of black-box claims.

## Live demo

Try it here: https://graenvao-primerlab.streamlit.app/

The demo opens with a synthetic 720 bp sequence prefilled, so both tools
show ranked results immediately. Replace it with your own sequence to
design guides and primers for a real target.

## Workbench refresh

The interface now identifies input provenance, separates classroom example,
results and methods, makes reference scope and heuristic limitations explicit,
and lets a visitor restore the built-in synthetic example. Sample-only
metadata downloads contain its fingerprint and existing settings, not oligo
sequences. Existing CSV/JSON export formats, algorithms, scoring and verified
sample outputs are unchanged.

## What it does

**CRISPR Guides tab**

- Finds every SpCas9 candidate in your sequence: 20 nt protospacers next to
  an NGG PAM, on both strands.
- Reports guide, PAM, strand, 1-based protospacer coordinates, GC content,
  melting temperature estimate, poly-T flag, homopolymer runs, and a
  self-complementarity screening value.
- Scans a reference sequence you provide (default: the input sequence
  itself) for PAM-adjacent near-match sites with 0, 1, 2 or 3 mismatches,
  excluding the guide's own locus. Counts are reported as MM0 to MM3.
- Ranks guides with a documented 100-point heuristic score and shows the
  per-component breakdown in the table.
- Filters by GC range and number of guides shown. CSV and JSON download.

**PCR Primers tab**

- Designs forward and reverse primer pairs for a chosen amplicon size range.
- Primer length configurable within 18 to 25 nt. Filters on GC range, Tm
  range, pair Tm difference, homopolymer limit, and a dimer screening
  heuristic. 3' GC clamp is rewarded in scoring.
- Ranks pairs with a documented 100-point score, breakdown shown. Reports
  amplicon size and binding-site coordinates. CSV and JSON download.
- If no pair passes, the app says so and suggests which ranges to widen.

**About / Methods tab**

- Scoring weights, Tm method and assumptions, and limitations, in the app.

Input accepts plain text or single-record FASTA. Whitespace and position
numbers are stripped, lowercase is accepted, and invalid characters are
reported by name. A synthetic 720 bp demo sequence is prefilled so the app
works instantly. It is not taken from any organism.

## Visualisation

Both tabs open with a metric row (sequence length, GC content, candidates
found, best score) and charts above the exact-number tables. Hovering any
chart element shows the same values the table and downloads carry.

- **Guide map**: the top guides drawn on the input sequence, forward
  strand above the axis and reverse strand below, overlapping guides
  packed into lanes, bar colour encoding total score, rank 1 outlined.
- **Score breakdown**: stacked bars of the five score components for the
  top 8 guides, so the reason for each ranking is visible at a glance.
- **Near-match heatmap**: MM0 to MM3 counts in the provided reference for
  the top 8 guides.
- **GC against Tm scatter**: every guide that passes the filters, coloured
  by score, with the 40 to 60% GC band that earns full GC points shaded.
- **Amplicon map**: the top primer pair and its amplicon span drawn on the
  template sequence with binding-site coordinates.
- **Primer Tm match**: forward and reverse melting temperatures joined
  per pair for the top 8 pairs, amplicon size annotated. Short connectors
  mean well matched pairs.

Charts use a monochrome palette with one burnt-orange accent and
transparent backgrounds, so they read correctly in light and dark mode.

## Example run (verified)

On the built-in synthetic demo sequence (720 bp, 45.42% GC), with default
settings:

- Guides found: 73 candidates pass the default 20 to 80% GC filter.
- Top guide: `CCAACGCAGACCGTAATCCA`, PAM `TGG`, reverse strand,
  protospacer at positions 37 to 56, 55.0% GC, Tm estimate 56.83 C,
  no MM0 to MM3 near-match sites in the demo sequence, score 100.0.
  A perfect score here only means every heuristic component is in its
  preferred range on a synthetic sequence. It is not a cutting guarantee.
- Top primer pair (amplicon range 150 to 450 bp): forward
  `ATAAGCAAGACGCCCACCAATGAG` (Tm 59.41 C, binding site 126 to 149),
  reverse `TCTCGCCTACTTTCAAACACGACG` (Tm 59.37 C, binding site 412 to 435),
  amplicon 310 bp, Tm difference 0.04 C, score 96.1.

## Methods

### Coordinate convention

Positions are 1-based and inclusive, counted on the forward input sequence.
For a guide, start and end delimit the 20 nt protospacer on that forward
sequence; they are not cleavage coordinates. The strand field says which
strand carries the protospacer sequence. Guide and PAM are written 5' to 3'
on that strand, so a reverse-strand guide is the reverse complement of the
forward segment between start and end. The guide's own locus is excluded
from off-target counts only when the input sequence occurs exactly once in
the reference, giving a verified coordinate offset. For
primers, start and end delimit the binding site on the forward template;
the reverse primer sequence is the reverse complement of its binding site.
Amplicon size runs from the first base of the forward binding site to the
last base of the reverse binding site, inclusive.

### Melting temperature

SantaLucia (1998) unified nearest-neighbour parameters, implemented
directly in `src/sequence.py`, with initiation terms for terminal A/T and
G/C pairs, a symmetry correction for self-complementary sequences, and the
SantaLucia monovalent salt correction. Assumed conditions: 50 mM Na+ and
250 nM primer. Values are estimates for ranking and comparison under those
conditions, not a substitute for buffer- and polymerase-specific
calculations.

### Guide score (100 points, heuristic)

| Component | Max | Rule |
| --- | ---: | --- |
| GC content | 30 | Full marks at 40 to 60% GC, tapering to zero at 15% and 85% |
| Off-target | 25 | Minus 25 per MM0 site, 8 per MM1, 3 per MM2, 1 per MM3 in the provided reference |
| Homopolymer | 20 | Minus 12 for a poly-T run (TTTT), 4 per other run of 4+, extra 4 if a run reaches 5+ |
| Self-complementarity | 15 | Full marks for a longest complementary run of 3 or less, minus 3 per extra base |
| Melting temperature | 10 | Full marks at 55 to 65 C, tapering outside |

This is a heuristic ranking for shortlisting candidates. It is not a
validated on-target efficacy predictor in the class of Azimuth or
Rule Set 2, and a high score does not mean a guide will cut.

### Primer pair score (100 points, heuristic)

| Component | Max | Rule |
| --- | ---: | --- |
| Tm match | 30 | Rewards both primer Tms close to the middle of the chosen Tm range |
| Tm difference | 20 | Rewards matched pair Tms |
| GC content | 20 | Rewards GC close to 50% for both primers |
| Dimer screen | 20 | Penalises long complementary runs, including 3' anchored runs |
| GC clamp | 10 | 5 points per primer ending in G or C |

The dimer screen uses the longest antiparallel complementary run between
oligos. It ignores bulges, internal mismatches and duplex thermodynamics,
so treat it as a screening flag, not a thermodynamic calculation.

## Run locally

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
.venv/bin/streamlit run app.py
```

Run the tests:

```bash
.venv/bin/python -m pytest -q
```

The test suite covers FASTA parsing, invalid input, reverse complement, GC
content, Tm sanity checks, PAM finding on both strands with hand-built
sequences, poly-T flagging, off-target counts on a hand-built reference,
primer pair generation and coordinate checks, no-pair cases, export
serialisation, and chart construction from the demo data (trace counts,
axis ranges, empty-input handling, breakdown sums).

## Project structure

```text
app.py               Streamlit interface (Guides, Primers, About / Methods)
src/sequence.py      Parsing, GC, homopolymers, nearest-neighbour Tm, dimer heuristics
src/offtarget.py     PAM site finding and near-match scanning in a provided reference
src/crispr.py        Guide design and heuristic scoring
src/primers.py       Primer pair design and heuristic scoring
src/visuals.py       Plotly charts (guide map, breakdowns, amplicon map)
src/export.py        CSV and JSON serialisation
src/examples.py      Synthetic demo sequence
tests/               pytest suite
```

## Limitations

- SpCas9 with NGG PAM only. No other Cas enzymes or PAM variants.
- Off-target scanning only covers the reference sequence you provide
  (limit 200,000 bp). There is no genome-wide search, so a clean MM0 to MM3
  result says nothing about the rest of a genome. Guide and primer input
  sequences are limited to 50,000 bp.
- Primer search is heuristic and prunes candidates before pairing. An empty
  result means this search returned no pair under the chosen settings; it
  does not prove that no suitable pair exists.
- Guide and primer scores are transparent heuristics, not validated
  predictors of cutting efficiency or PCR success.
- Tm values assume 50 mM Na+ and 250 nM primer, with no Mg2+ or DMSO terms.
- Primer design does not check specificity against a genome, secondary
  structure beyond the dimer screen, or known SNP sites.
- Research and education use only. Validate every design experimentally.
  Not for clinical use.

## Author

Muhammad Revo Akbar Alrasyid (Revo), Bioengineering student at Dalian
University of Technology.

## License

MIT. See [LICENSE](LICENSE).
