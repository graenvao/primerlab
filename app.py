"""PrimerLab Streamlit app.

CRISPR guide and PCR primer design with transparent, rule-based scoring.
Research and education tool only. Scores are heuristics for shortlisting
candidates, not validated efficacy predictions. Validate experimentally.
"""

from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import pandas as pd
import streamlit as st

sys.path.insert(0, str(Path(__file__).resolve().parent))

from src.crispr import SCORE_WEIGHTS as GUIDE_WEIGHTS, design_guides  # noqa: E402
from src.examples import EXAMPLE_FASTA  # noqa: E402
from src.export import flatten_row, rows_to_csv, rows_to_json  # noqa: E402
from src.primers import SCORE_WEIGHTS as PRIMER_WEIGHTS, design_primers  # noqa: E402
from src.sequence import gc_content, parse_sequence  # noqa: E402
from src.visuals import (  # noqa: E402
    amplicon_map,
    gc_tm_scatter,
    offtarget_heatmap,
    primer_tm_chart,
    score_breakdown_chart,
    sequence_map,
)

DISCLAIMER = (
    "Research and education tool. Scores are transparent heuristics for "
    "shortlisting candidates, not validated predictions of cutting or PCR "
    "success. Off-target scanning only covers the reference sequence you "
    "provide. Validate every design experimentally. Not for clinical use."
)

st.set_page_config(page_title="PrimerLab", page_icon="P", layout="wide")
st.markdown(
    """
    <style>
    .block-container {max-width: 1180px; padding-top: 2.5rem; padding-bottom: 4rem;}
    h1 {font-size: clamp(2.2rem, 5vw, 3.4rem); letter-spacing: -.06em; line-height: 1.04;}
    h2, h3 {letter-spacing: -.025em;}
    [data-testid='stMetricValue'] {font-variant-numeric: tabular-nums;}
    [data-testid='stMetricLabel'] {font-size: .82rem; letter-spacing: .025em;}
    .lab-summary {display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:1rem;
      margin:.4rem 0 1.4rem;padding:.9rem 0;border-block:1px solid rgba(120,120,120,.3);}
    .lab-summary dt {font-size:.82rem;line-height:1.25;margin:0 0 .3rem;}
    .lab-summary dd {font-size:clamp(1.35rem,4vw,2.05rem);font-variant-numeric:tabular-nums;margin:0;}
    .lab-overline {font-family: monospace; text-transform: uppercase; font-size: .74rem;
      letter-spacing: .15em; color: inherit; border-left: 3px solid #C65D35; padding-left: .65rem;}
    @media (max-width: 600px) {.block-container {padding-top: 1.2rem; padding-left: 1rem; padding-right: 1rem;}}
    </style>
    <p class="lab-overline">Revo / Laboratory engineering / 02</p>
    """,
    unsafe_allow_html=True,
)
st.title("PrimerLab")
st.write("Sequence analysis with an inspectable, rule-based score.")
st.caption(
    "Research and classroom demonstration • Muhammad Revo Akbar Alrasyid • "
    "Dalian University of Technology"
)
st.warning("Educational only: heuristic scores are not efficacy or success predictions. Reference scanning is limited in scope. Not for clinical use.")


def _reset_example():
    """Restore the existing bundled synthetic example, not an external target."""
    st.session_state["sequence_text"] = EXAMPLE_FASTA
    st.session_state["reference_text"] = ""


def _sample_record(sequence: str, workflow: str, total: int, shown: int, settings: dict) -> str:
    """Metadata only. No oligo sequences or new analysis results are included."""
    if sequence != parse_sequence(EXAMPLE_FASTA):
        raise ValueError("Sample metadata is available only for the bundled synthetic example.")
    return json.dumps({
        "schema": "primerlab-education-sample-v1",
        "source": "Bundled synthetic example (not from an organism)",
        "sequence_length_bp": len(sequence),
        "sequence_sha256": hashlib.sha256(sequence.encode("ascii")).hexdigest(),
        "workflow": workflow, "returned_count": total, "displayed_count": shown,
        "settings": settings,
        "disclaimer": DISCLAIMER,
    }, indent=2)


with st.expander("01 / Input workspace — edit sequence", expanded=False):
    st.button("Restore bundled synthetic example", on_click=_reset_example, key="restore_example")
    sequence_text = st.text_area(
        "DNA sequence (plain text or single-record FASTA)",
        value=EXAMPLE_FASTA,
        height=160,
        max_chars=60_000,
        key="sequence_text",
        help="The example is synthetic, not taken from any organism.",
    )
    st.caption("Avoid uploading confidential, personally identifiable, or sensitive biological material.")

try:
    sequence = parse_sequence(sequence_text)
except ValueError as exc:
    st.error(f"Input not accepted: {exc}")
    st.caption("Use a single DNA record or restore the bundled classroom example.")
    st.stop()
example_active = sequence == parse_sequence(EXAMPLE_FASTA)
st.caption("Input source: bundled synthetic example" if example_active
           else "Input source: session-provided sequence")
called_bases = sum(base != "N" for base in sequence)
gc_label = f"{gc_content(sequence):.1f}%" if called_bases else "N/A"
st.markdown(
    f"""<dl class="lab-summary" aria-label="Input sequence summary">
    <div><dt>Sequence length</dt><dd>{len(sequence):,} bp</dd></div>
    <div><dt>GC content</dt><dd>{gc_label}</dd></div>
    <div><dt>Unknown bases (N)</dt><dd>{len(sequence) - called_bases:,}</dd></div>
    </dl>""", unsafe_allow_html=True,
)

tab_guides, tab_primers, tab_about = st.tabs(
    ["02 / CRISPR guides", "03 / PCR primers", "04 / Methods"]
)

with tab_guides:
    st.subheader("SpCas9 guides (20 nt, NGG PAM, both strands)")
    st.write(
        "Every candidate is scored out of 100 from documented components. "
        "The breakdown is shown so you can see exactly why a guide ranks "
        "where it does."
    )
    control_a, control_b = st.columns(2)
    top_n = control_a.slider("Guides to show", 1, 100, 20)
    gc_range = control_b.slider("Guide GC range (%)", 0, 100, (20, 80))
    reference_text = st.text_area(
        "Off-target reference sequence (optional)",
        value="",
        height=90,
        key="reference_text",
        max_chars=220_000,
        help=(
            "Leave blank to scan within the input sequence itself. Paste a "
            "larger region to check for near-match sites with 0 to 3 "
            "mismatches. Limit 200,000 bp. This is not a genome-wide search."
        ),
    )
    try:
        # Score every filtered guide once: the scatter and counts use all
        # of them, the map and table show the top slice.
        all_guides = design_guides(
            sequence,
            reference=reference_text.strip() or None,
            gc_min=float(gc_range[0]),
            gc_max=float(gc_range[1]),
            top_n=None,
        )
    except ValueError as exc:
        st.error(str(exc))
        all_guides = None
    guides = all_guides[:top_n] if all_guides is not None else []

    st.caption(
        "Reference scope: input sequence only" if not reference_text.strip() else
        "Reference scope: session-provided sequence. Completeness is not established."
    )
    if all_guides is not None and not guides:
        st.info(
            "No guides passed the current filters. Widen the GC range, or "
            "check that the sequence contains NGG PAM sites."
        )
    elif guides:
        metric_a, metric_b, metric_c, metric_d = st.columns(4)
        metric_a.metric("Sequence length", f"{len(sequence):,} bp")
        metric_b.metric("GC content", f"{gc_content(sequence):.1f}%" if called_bases else "N/A")
        metric_c.metric("Guides found", f"{len(all_guides):,}")
        metric_d.metric("Best heuristic", f"{guides[0]['score']:.1f} / 100")
        st.plotly_chart(sequence_map(guides, len(sequence)),
                        width="stretch", theme="streamlit")
        st.caption(
            "Each bar is a 20 nt protospacer. Forward-strand guides sit "
            "above the axis, reverse-strand below, and colour encodes the "
            "total score. Hover any bar for its exact numbers."
        )
        chart_left, chart_right = st.columns(2)
        with chart_left:
            st.plotly_chart(score_breakdown_chart(guides),
                            width="stretch", theme="streamlit")
        with chart_right:
            st.plotly_chart(offtarget_heatmap(guides),
                            width="stretch", theme="streamlit")
        st.plotly_chart(gc_tm_scatter(all_guides),
                        width="stretch", theme="streamlit")
        st.caption(
            "Every filtered guide, not only the top slice. Guides inside "
            "the shaded 40 to 60% GC band earn full GC points."
        )
        st.subheader("Result records")
        st.caption(f"Showing {len(guides)} ranked guide(s); score is not efficacy.")
        table = pd.DataFrame([flatten_row(g) for g in guides])
        preferred = [
            "rank", "guide", "pam", "strand", "start", "end", "gc_percent",
            "tm_c", "poly_t", "self_complementarity_run",
            "offtarget_counts.mm0", "offtarget_counts.mm1",
            "offtarget_counts.mm2", "offtarget_counts.mm3", "score",
            "score_breakdown.gc_content", "score_breakdown.off_target",
            "score_breakdown.homopolymer",
            "score_breakdown.self_complementarity",
            "score_breakdown.melting_temperature",
        ]
        st.dataframe(table[[c for c in preferred if c in table.columns]],
                     width="stretch", hide_index=True)
        st.caption(
            "Positions are 1-based protospacer coordinates on the forward "
            "input sequence. Guide and PAM are written 5' to 3' on the "
            "targeted strand. MM0 to MM3 count near-match PAM sites in the "
            "reference. The guide's own locus is excluded only when the "
            "input sequence occurs exactly once in that reference."
        )
        dl_csv, dl_json = st.columns(2)
        dl_csv.download_button(
            "Download guides CSV", rows_to_csv(guides),
            file_name="primerlab_guides.csv", mime="text/csv",
        )
        dl_json.download_button(
            "Download guides JSON", rows_to_json(guides),
            file_name="primerlab_guides.json", mime="application/json",
        )
        if example_active and not reference_text.strip():
            st.download_button(
                "Download classroom run metadata",
                _sample_record(sequence, "guides", len(all_guides), len(guides),
                               {"gc_range_percent": gc_range, "top_n": top_n, "reference": "bundled sample"}),
                "primerlab_sample_guides_metadata.json", "application/json",
                key="sample_guides",
            )


with tab_primers:
    st.subheader("PCR primer pairs")
    st.write(
        "Pairs are filtered on GC content, melting temperature, homopolymer "
        "runs and a dimer screening heuristic, then ranked by a documented "
        "composite score."
    )
    amp_a, amp_b = st.columns(2)
    amplicon_min = amp_a.number_input("Minimum amplicon size (bp)", 50, 5000, 150, step=10)
    amplicon_max = amp_b.number_input("Maximum amplicon size (bp)", 50, 10000, 450, step=10)
    len_range = st.slider("Primer length (nt)", 18, 25, (18, 25))
    tm_range = st.slider("Primer Tm range (C)", 40.0, 75.0, (55.0, 65.0), step=0.5)
    primer_gc = st.slider("Primer GC range (%)", 0, 100, (35, 65))
    max_tm_diff = st.slider("Maximum Tm difference in a pair (C)", 0.0, 5.0, 2.0, step=0.1)
    top_pairs = st.slider("Pairs to show", 1, 50, 10)

    try:
        pairs = design_primers(
            sequence,
            amplicon_min=int(amplicon_min),
            amplicon_max=int(amplicon_max),
            primer_len_min=int(len_range[0]),
            primer_len_max=int(len_range[1]),
            gc_min=float(primer_gc[0]),
            gc_max=float(primer_gc[1]),
            tm_min=float(tm_range[0]),
            tm_max=float(tm_range[1]),
            max_tm_diff=float(max_tm_diff),
            top_n=int(top_pairs),
        )
    except ValueError as exc:
        st.error(str(exc))
        pairs = None

    if pairs is not None and not pairs:
        st.info(
            "The heuristic search returned no primer pairs under these "
            "settings. This does not prove that no suitable pair exists. "
            "Try widening the amplicon size, Tm or GC ranges, or allowing "
            "a larger Tm difference between the pair."
        )
    elif pairs:
        metric_a, metric_b, metric_c, metric_d = st.columns(4)
        metric_a.metric("Sequence length", f"{len(sequence):,} bp")
        metric_b.metric("GC content", f"{gc_content(sequence):.1f}%" if called_bases else "N/A")
        metric_c.metric("Pairs shown", f"{len(pairs):,}")
        metric_d.metric("Best heuristic", f"{pairs[0]['score']:.1f} / 100")
        st.plotly_chart(amplicon_map(pairs[0], len(sequence)),
                        width="stretch", theme="streamlit")
        st.caption(
            "The top pair in context: forward primer, amplicon span and "
            "reverse primer binding sites on the input sequence. Hover "
            "for sequences, coordinates and Tm values."
        )
        st.plotly_chart(primer_tm_chart(pairs),
                        width="stretch", theme="streamlit")
        st.caption(
            "Forward and reverse Tm joined per pair. Short connectors "
            "mean well matched melting temperatures."
        )
        st.subheader("Result records")
        st.caption(f"Showing {len(pairs)} ranked primer pair(s); score is not a success prediction.")
        table = pd.DataFrame([flatten_row(p) for p in pairs])
        preferred = [
            "rank", "forward.sequence", "reverse.sequence", "amplicon_size",
            "amplicon_start", "amplicon_end", "forward.tm_c", "reverse.tm_c",
            "tm_difference", "forward.gc_percent", "reverse.gc_percent",
            "forward.gc_clamp", "reverse.gc_clamp", "hetero_dimer_run",
            "three_prime_dimer_run", "score",
            "score_breakdown.tm_match", "score_breakdown.tm_difference",
            "score_breakdown.gc_content", "score_breakdown.dimer_screen",
            "score_breakdown.gc_clamp",
        ]
        st.dataframe(table[[c for c in preferred if c in table.columns]],
                     width="stretch", hide_index=True)
        st.caption(
            "Primer sequences are written 5' to 3'. Amplicon size runs from "
            "the first base of the forward binding site to the last base of "
            "the reverse binding site, inclusive."
        )
        dl_csv, dl_json = st.columns(2)
        dl_csv.download_button(
            "Download primer pairs CSV", rows_to_csv(pairs),
            file_name="primerlab_primers.csv", mime="text/csv",
        )
        dl_json.download_button(
            "Download primer pairs JSON", rows_to_json(pairs),
            file_name="primerlab_primers.json", mime="application/json",
        )
        if example_active:
            st.download_button(
                "Download classroom run metadata",
                _sample_record(sequence, "primers", len(pairs), len(pairs),
                               {"amplicon_range_bp": [amplicon_min, amplicon_max],
                                "primer_length_nt": len_range, "tm_range_c": tm_range,
                                "gc_range_percent": primer_gc, "max_tm_diff_c": max_tm_diff,
                                "top_pairs": top_pairs}),
                "primerlab_sample_primers_metadata.json", "application/json",
                key="sample_primers",
            )


with tab_about:
    st.subheader("Methods and evidence")
    st.warning("No experimental performance estimate is established by this interface. A 100-point heuristic score is not a 100% probability.")
    st.caption("Read the documented assumptions before interpreting a result.")
    st.write(
        "Guides: all 20 nt protospacers next to an NGG PAM on both strands "
        "of the input sequence (SpCas9 only). Off-target counts cover "
        "PAM-adjacent sites in the reference you provide that differ from "
        "the guide by 0 to 3 mismatches, excluding the guide's own locus. "
        "There is no genome-wide search."
    )
    st.write(
        "Melting temperature: SantaLucia (1998) unified nearest-neighbour "
        "parameters, assuming 50 mM Na+ and 250 nM primer. Treat values as "
        "estimates for comparison under those conditions."
    )
    st.write(
        "Dimer screening uses the longest antiparallel complementary run "
        "between oligos, including a 3' anchored variant. It is a screening "
        "heuristic, not a thermodynamic duplex calculation."
    )
    st.markdown("**Guide score components (100 points)**")
    st.table(pd.DataFrame(
        [{"component": name, "max_points": points}
         for name, points in GUIDE_WEIGHTS.items()]
    ))
    st.markdown("**Primer pair score components (100 points)**")
    st.table(pd.DataFrame(
        [{"component": name, "max_points": points}
         for name, points in PRIMER_WEIGHTS.items()]
    ))
    st.write(
        "Guide scoring rewards 40 to 60% GC, penalises poly-T runs (a "
        "termination signal for U6-driven expression), other homopolymers, "
        "self-complementarity, Tm estimates outside 55 to 65 C, and "
        "near-match sites in the reference. It is a heuristic ranking for "
        "shortlisting, not a validated efficacy predictor like Azimuth or "
        "Rule Set 2."
    )
    st.warning(DISCLAIMER)

st.divider()
st.caption("PrimerLab • Educational portfolio workbench • [Source code](https://github.com/graenvao/primerlab)")
