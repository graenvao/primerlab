"""Tests for src.visuals: figures build from real demo data, empty inputs
degrade gracefully, and charted components match the underlying scores."""

import plotly.graph_objects as go
import pytest

from src.crispr import design_guides
from src.examples import EXAMPLE_FASTA
from src.primers import design_primers
from src.sequence import parse_sequence
from src.visuals import (
    GUIDE_COMPONENTS,
    amplicon_map,
    gc_tm_scatter,
    offtarget_heatmap,
    primer_tm_chart,
    score_breakdown_chart,
    sequence_map,
)


@pytest.fixture(scope="module")
def demo():
    sequence = parse_sequence(EXAMPLE_FASTA)
    guides = design_guides(sequence, top_n=None)
    pairs = design_primers(sequence, top_n=10)
    return sequence, guides, pairs


def test_demo_baseline_unchanged(demo):
    sequence, guides, pairs = demo
    assert len(sequence) == 720
    assert len(guides) == 73
    assert guides[0]["guide"] == "CCAACGCAGACCGTAATCCA"
    assert guides[0]["score"] == 100.0
    assert pairs[0]["amplicon_size"] == 310


def test_sequence_map_traces_shapes_and_range(demo):
    sequence, guides, _ = demo
    fig = sequence_map(guides[:20], len(sequence))
    assert isinstance(fig, go.Figure)
    # One bar trace per strand present in the top 20.
    strands = {g["strand"] for g in guides[:20]}
    assert len(fig.data) == len(strands)
    # Rank 1 highlight rectangle plus strand axis annotations.
    assert len(fig.layout.shapes) >= 1
    texts = [a.text for a in fig.layout.annotations]
    assert "Rank 1" in texts
    assert "Forward strand" in texts
    assert "Reverse strand" in texts
    # X axis covers the whole sequence.
    assert tuple(fig.layout.xaxis.range) == (0, len(sequence))
    # Every plotted bar starts inside the sequence.
    for trace in fig.data:
        assert min(trace.base) >= 1
        assert max(b + x for b, x in zip(trace.base, trace.x)) <= len(sequence) + 1


def test_score_breakdown_components_sum_to_total(demo):
    _, guides, _ = demo
    fig = score_breakdown_chart(guides, top_n=8)
    assert len(fig.data) == len(GUIDE_COMPONENTS) == 5
    # First bar in each trace belongs to the rank 1 guide; the stacked
    # components must sum to its total score.
    total = sum(trace.x[0] for trace in fig.data)
    assert total == pytest.approx(guides[0]["score"])
    assert tuple(fig.layout.xaxis.range) == (0, 100)


def test_gc_tm_scatter_covers_all_guides(demo):
    _, guides, _ = demo
    fig = gc_tm_scatter(guides)
    assert len(fig.data) == 1
    assert len(fig.data[0].x) == len(guides) == 73
    # Ideal GC band rectangle is present.
    assert len(fig.layout.shapes) == 1
    shape = fig.layout.shapes[0]
    assert (shape.x0, shape.x1) == (40, 60)


def test_offtarget_heatmap_shape(demo):
    _, guides, _ = demo
    fig = offtarget_heatmap(guides, top_n=8)
    assert len(fig.data) == 1
    heat = fig.data[0]
    assert list(heat.x) == ["MM0", "MM1", "MM2", "MM3"]
    assert len(heat.z) == 8
    assert all(len(row) == 4 for row in heat.z)
    # Top guide has no near-match sites in the demo sequence.
    assert list(heat.z[0]) == [0, 0, 0, 0]


def test_amplicon_map_and_tm_chart(demo):
    sequence, _, pairs = demo
    fig = amplicon_map(pairs[0], len(sequence))
    assert len(fig.data) == 3  # amplicon, forward, reverse
    assert tuple(fig.layout.xaxis.range) == (0, len(sequence))
    texts = [a.text for a in fig.layout.annotations]
    assert "310 bp" in texts

    tm_fig = primer_tm_chart(pairs, top_n=8)
    # One connector per pair plus forward and reverse marker traces.
    assert len(tm_fig.data) == 8 + 2
    forward_trace = tm_fig.data[-2]
    assert forward_trace.x[0] == pytest.approx(pairs[0]["forward"]["tm_c"])


@pytest.mark.parametrize("builder,args", [
    (sequence_map, ([], 720)),
    (sequence_map, ([], 0)),
    (score_breakdown_chart, ([],)),
    (gc_tm_scatter, ([],)),
    (offtarget_heatmap, ([],)),
    (amplicon_map, (None, 720)),
    (primer_tm_chart, ([],)),
])
def test_empty_inputs_return_annotated_figure(builder, args):
    fig = builder(*args)
    assert isinstance(fig, go.Figure)
    assert len(fig.data) == 0
    assert len(fig.layout.annotations) == 1
    assert "No " in fig.layout.annotations[0].text
