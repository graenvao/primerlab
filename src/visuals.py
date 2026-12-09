"""Plotly visualisations for PrimerLab results.

Pure functions: each takes the plain dictionaries produced by
``src.crispr.design_guides`` / ``src.primers.design_primers`` and returns a
``plotly.graph_objects.Figure``. No Streamlit imports, so every chart is
unit-testable headlessly.

Style: monochrome with one burnt-orange accent, transparent backgrounds and
mid-grey text/gridlines so the figures sit correctly on both light and dark
Streamlit themes (the app also renders them with ``theme="streamlit"``).
Empty inputs return a figure carrying an explanatory annotation instead of
raising, so the app can render unconditionally.
"""

from __future__ import annotations

import plotly.graph_objects as go

ACCENT = "#C05621"       # burnt orange, the single accent colour
ACCENT_SOFT = "#E8A87C"
SLATE = "#718096"
SLATE_DARK = "#4A5568"
WARM_GREY = "#B8AFA6"
SAND = "#D9C7B0"
INK_GREY = "#8A8A8A"     # readable on light and dark backgrounds
GRID = "rgba(128, 128, 128, 0.18)"

# Score colour scale: quiet grey for weak candidates, burnt orange for best.
SCORE_SCALE = [
    [0.0, "#CBD5E0"],
    [0.55, "#E8A87C"],
    [1.0, ACCENT],
]

# Guide score components in display order: (key, label, max points, colour).
GUIDE_COMPONENTS = [
    ("gc_content", "GC content (30)", 30, ACCENT),
    ("off_target", "Off-target (25)", 25, SLATE_DARK),
    ("homopolymer", "Homopolymer (20)", 20, SLATE),
    ("self_complementarity", "Self-complementarity (15)", 15, WARM_GREY),
    ("melting_temperature", "Melting temperature (10)", 10, SAND),
]


def _layout(fig: go.Figure, title: str, height: int = 360) -> go.Figure:
    fig.update_layout(
        title=dict(text=title, font=dict(size=15, color=INK_GREY)),
        height=height,
        margin=dict(l=56, r=24, t=48, b=44),
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        font=dict(family="Inter, Helvetica, Arial, sans-serif",
                  size=12, color=INK_GREY),
        legend=dict(orientation="h", yanchor="bottom", y=1.0,
                    xanchor="right", x=1.0, font=dict(size=11)),
        hoverlabel=dict(font=dict(size=12)),
    )
    fig.update_xaxes(gridcolor=GRID, zerolinecolor=GRID, linecolor=GRID)
    fig.update_yaxes(gridcolor=GRID, zerolinecolor=GRID, linecolor=GRID)
    return fig


def _empty(title: str, message: str, height: int = 240) -> go.Figure:
    fig = go.Figure()
    fig.add_annotation(text=message, x=0.5, y=0.5, xref="paper",
                       yref="paper", showarrow=False,
                       font=dict(size=13, color=INK_GREY))
    fig.update_xaxes(visible=False)
    fig.update_yaxes(visible=False)
    return _layout(fig, title, height=height)


def _lane_pack(items: list[dict]) -> list[int]:
    """Greedy lane assignment so overlapping bars stack instead of hiding.

    Items must be sorted by start. Returns a lane index per item.
    """
    lane_ends: list[int] = []
    lanes: list[int] = []
    for item in items:
        for lane, end in enumerate(lane_ends):
            if item["start"] > end:
                lane_ends[lane] = item["end"]
                lanes.append(lane)
                break
        else:
            lane_ends.append(item["end"])
            lanes.append(len(lane_ends) - 1)
    return lanes


def sequence_map(guides: list[dict], sequence_length: int) -> go.Figure:
    """Genome-browser style map of the top guides on both strands.

    Forward-strand guides sit above the axis, reverse-strand below, packed
    into lanes where they overlap. Bar colour encodes total score; the
    rank 1 guide gets an outline and label. Hover carries the exact
    numbers that also appear in the results table.
    """
    title = "Guide map: where the top candidates sit"
    if not guides or sequence_length <= 0:
        return _empty(title, "No guides to map for the current filters.")

    fig = go.Figure()
    max_lane = {"+": 0, "-": 0}
    for strand, sign, label in [("+", 1, "Forward strand"),
                                ("-", -1, "Reverse strand")]:
        strand_guides = sorted(
            (g for g in guides if g["strand"] == strand),
            key=lambda g: g["start"],
        )
        if not strand_guides:
            continue
        lanes = _lane_pack(strand_guides)
        max_lane[strand] = max(lanes)
        fig.add_trace(go.Bar(
            name=label,
            orientation="h",
            base=[g["start"] for g in strand_guides],
            x=[g["end"] - g["start"] + 1 for g in strand_guides],
            y=[sign * (lane + 1) for lane in lanes],
            width=0.62,
            marker=dict(
                color=[g["score"] for g in strand_guides],
                colorscale=SCORE_SCALE,
                cmin=0, cmax=100,
                line=dict(color="rgba(0,0,0,0.25)", width=0.5),
                showscale=(strand == "+"),
                colorbar=dict(title="Score", thickness=10, len=0.55,
                              outlinewidth=0, tickfont=dict(size=10)),
            ),
            customdata=[[
                g["rank"], g["guide"], g["pam"], g["start"], g["end"],
                g["gc_percent"], g["score"],
            ] for g in strand_guides],
            hovertemplate=(
                "Rank %{customdata[0]}<br>%{customdata[1]}<br>"
                "PAM %{customdata[2]} · %{customdata[3]} to %{customdata[4]} bp<br>"
                "GC %{customdata[5]:.1f}% · Score %{customdata[6]:.1f}"
                "<extra></extra>"
            ),
        ))

    top = min(guides, key=lambda g: g["rank"])
    top_sign = 1 if top["strand"] == "+" else -1
    # Recompute the rank 1 lane within its strand for the highlight box.
    strand_sorted = sorted(
        (g for g in guides if g["strand"] == top["strand"]),
        key=lambda g: g["start"],
    )
    top_lane = _lane_pack(strand_sorted)[strand_sorted.index(top)]
    top_y = top_sign * (top_lane + 1)
    fig.add_shape(
        type="rect", x0=top["start"] - 2, x1=top["end"] + 3,
        y0=top_y - 0.45, y1=top_y + 0.45,
        line=dict(color=ACCENT, width=2.2), fillcolor="rgba(0,0,0,0)",
    )
    fig.add_annotation(
        x=(top["start"] + top["end"]) / 2, y=top_y + top_sign * 0.85,
        text="Rank 1", showarrow=False,
        font=dict(size=11, color=ACCENT),
    )
    fig.add_hline(y=0, line=dict(color=INK_GREY, width=1.2))
    fig.add_annotation(x=0, y=max_lane["+"] + 1.9, text="Forward strand",
                       showarrow=False, xanchor="left",
                       font=dict(size=11, color=INK_GREY))
    fig.add_annotation(x=0, y=-(max_lane["-"] + 1.9), text="Reverse strand",
                       showarrow=False, xanchor="left",
                       font=dict(size=11, color=INK_GREY))

    height = 300 + 26 * (max_lane["+"] + max_lane["-"])
    _layout(fig, title, height=max(320, min(height, 560)))
    fig.update_xaxes(title="Position on input sequence (bp)",
                     range=[0, sequence_length])
    fig.update_yaxes(
        range=[-(max_lane["-"] + 2.4), max_lane["+"] + 2.4],
        showticklabels=False, showgrid=False, zeroline=False,
    )
    fig.update_layout(barmode="overlay", bargap=0.25)
    return fig


def score_breakdown_chart(guides: list[dict], top_n: int = 8) -> go.Figure:
    """Stacked horizontal bars of the five score components, top guides."""
    title = "Why each guide ranks where it does"
    shown = guides[:top_n]
    if not shown:
        return _empty(title, "No guides to break down for the current filters.")

    fig = go.Figure()
    labels = [f"#{g['rank']} {g['guide'][:10]}… ({g['score']:.0f})"
              for g in shown]
    for key, label, _maximum, colour in GUIDE_COMPONENTS:
        fig.add_trace(go.Bar(
            name=label,
            orientation="h",
            y=labels,
            x=[g["score_breakdown"][key] for g in shown],
            marker=dict(color=colour),
            hovertemplate=(
                "%{y}<br>" + label.split(" (")[0] +
                ": %{x:.1f} points<extra></extra>"
            ),
        ))
    _layout(fig, title, height=110 + 34 * len(shown))
    fig.update_layout(barmode="stack")
    fig.update_xaxes(title="Score points (100 maximum)", range=[0, 100])
    fig.update_yaxes(autorange="reversed", showgrid=False,
                     tickfont=dict(size=11))
    return fig


def gc_tm_scatter(guides: list[dict]) -> go.Figure:
    """GC content against Tm for every filtered guide, coloured by score.

    The shaded band marks the 40 to 60 percent GC range that earns full
    GC points, so the preferred cluster is visible at a glance.
    """
    title = "GC content against melting temperature"
    if not guides:
        return _empty(title, "No guides to plot for the current filters.")

    fig = go.Figure()
    fig.add_vrect(
        x0=40, x1=60, fillcolor=ACCENT, opacity=0.08, line_width=0,
        annotation_text="Full GC points: 40 to 60%",
        annotation_position="top left",
        annotation_font=dict(size=11, color=ACCENT),
    )
    fig.add_trace(go.Scatter(
        mode="markers",
        x=[g["gc_percent"] for g in guides],
        y=[g["tm_c"] for g in guides],
        marker=dict(
            size=10,
            color=[g["score"] for g in guides],
            colorscale=SCORE_SCALE, cmin=0, cmax=100,
            line=dict(color="rgba(0,0,0,0.3)", width=0.6),
            colorbar=dict(title="Score", thickness=10, len=0.6,
                          outlinewidth=0, tickfont=dict(size=10)),
        ),
        customdata=[[g["rank"], g["guide"], g["start"], g["strand"],
                     g["score"]] for g in guides],
        hovertemplate=(
            "Rank %{customdata[0]} · %{customdata[1]}<br>"
            "Start %{customdata[2]} bp (%{customdata[3]} strand)<br>"
            "GC %{x:.1f}% · Tm %{y:.1f} C · Score %{customdata[4]:.1f}"
            "<extra></extra>"
        ),
        showlegend=False,
    ))
    _layout(fig, title, height=380)
    fig.update_xaxes(title="Guide GC content (%)")
    fig.update_yaxes(title="Melting temperature estimate (C)")
    return fig


def offtarget_heatmap(guides: list[dict], top_n: int = 8) -> go.Figure:
    """Compact MM0 to MM3 near-match counts for the top guides."""
    title = "Near-match sites in the reference (MM0 to MM3)"
    shown = guides[:top_n]
    if not shown:
        return _empty(title, "No guides to summarise for the current filters.")

    counts = [[g["offtarget_counts"][f"mm{i}"] for i in range(4)]
              for g in shown]
    fig = go.Figure(go.Heatmap(
        z=counts,
        x=["MM0", "MM1", "MM2", "MM3"],
        y=[f"#{g['rank']} {g['guide'][:10]}…" for g in shown],
        text=[[str(c) for c in row] for row in counts],
        texttemplate="%{text}",
        textfont=dict(size=12),
        colorscale=[[0.0, "rgba(203,213,224,0.35)"],
                    [0.5, ACCENT_SOFT], [1.0, ACCENT]],
        zmin=0,
        showscale=False,
        hovertemplate=("%{y}<br>%{x}: %{z} site(s) in the provided "
                       "reference<extra></extra>"),
        xgap=3, ygap=3,
    ))
    _layout(fig, title, height=120 + 30 * len(shown))
    fig.update_xaxes(side="top", showgrid=False)
    fig.update_yaxes(autorange="reversed", showgrid=False,
                     tickfont=dict(size=11))
    return fig


def amplicon_map(pair: dict | None, sequence_length: int) -> go.Figure:
    """Track view of the top primer pair and its amplicon on the template."""
    title = "Top primer pair on the template"
    if not pair or sequence_length <= 0:
        return _empty(title, "No primer pair to map for the current filters.")

    forward, reverse = pair["forward"], pair["reverse"]
    fig = go.Figure()
    rows = [
        ("Amplicon", pair["amplicon_start"], pair["amplicon_end"], 1,
         "rgba(192, 86, 33, 0.28)",
         f"Amplicon {pair['amplicon_size']} bp<br>"
         f"{pair['amplicon_start']} to {pair['amplicon_end']} bp"),
        ("Forward primer", forward["start"], forward["end"], 2, ACCENT,
         f"Forward primer<br>{forward['sequence']}<br>"
         f"{forward['start']} to {forward['end']} bp · "
         f"Tm {forward['tm_c']:.1f} C · GC {forward['gc_percent']:.1f}%"),
        ("Reverse primer", reverse["start"], reverse["end"], 0, SLATE_DARK,
         f"Reverse primer<br>{reverse['sequence']}<br>"
         f"{reverse['start']} to {reverse['end']} bp · "
         f"Tm {reverse['tm_c']:.1f} C · GC {reverse['gc_percent']:.1f}%"),
    ]
    for name, start, end, y, colour, hover in rows:
        fig.add_trace(go.Bar(
            name=name, orientation="h",
            base=[start], x=[end - start + 1], y=[y], width=0.52,
            marker=dict(color=colour),
            hovertemplate=hover + "<extra></extra>",
        ))
        fig.add_annotation(
            x=(start + end) / 2, y=y + 0.52, text=name, showarrow=False,
            font=dict(size=11, color=INK_GREY),
        )
    fig.add_annotation(
        x=(pair["amplicon_start"] + pair["amplicon_end"]) / 2, y=1,
        text=f"{pair['amplicon_size']} bp", showarrow=False,
        font=dict(size=12, color=ACCENT),
    )
    _layout(fig, title, height=300)
    fig.update_layout(barmode="overlay")
    fig.update_xaxes(title="Position on input sequence (bp)",
                     range=[0, sequence_length])
    fig.update_yaxes(range=[-0.8, 2.9], showticklabels=False,
                     showgrid=False, zeroline=False)
    return fig


def primer_tm_chart(pairs: list[dict], top_n: int = 8) -> go.Figure:
    """Forward against reverse Tm for the top pairs, joined per pair.

    Short connectors mean well matched melting temperatures. The amplicon
    size is annotated at the right of each pair.
    """
    title = "Primer Tm match per pair"
    shown = pairs[:top_n]
    if not shown:
        return _empty(title, "No primer pairs to compare for the current filters.")

    fig = go.Figure()
    labels = [f"#{p['rank']} ({p['score']:.0f})" for p in shown]
    for pair, label in zip(shown, labels):
        fig.add_trace(go.Scatter(
            x=[pair["forward"]["tm_c"], pair["reverse"]["tm_c"]],
            y=[label, label], mode="lines",
            line=dict(color="rgba(128,128,128,0.45)", width=2),
            hoverinfo="skip", showlegend=False,
        ))
    for side, colour, symbol in [("forward", ACCENT, "circle"),
                                 ("reverse", SLATE_DARK, "diamond")]:
        fig.add_trace(go.Scatter(
            name=f"{side.capitalize()} primer",
            mode="markers",
            x=[p[side]["tm_c"] for p in shown],
            y=labels,
            marker=dict(size=11, color=colour, symbol=symbol,
                        line=dict(color="rgba(0,0,0,0.3)", width=0.6)),
            customdata=[[p[side]["sequence"], p["amplicon_size"],
                         p["tm_difference"]] for p in shown],
            hovertemplate=(
                f"{side.capitalize()} primer<br>"
                "%{customdata[0]}<br>Tm %{x:.2f} C · "
                "amplicon %{customdata[1]} bp · "
                "pair difference %{customdata[2]:.2f} C<extra></extra>"
            ),
        ))
    all_tm = [p[side]["tm_c"] for p in shown for side in ("forward", "reverse")]
    span = max(all_tm) - min(all_tm)
    pad = max(0.6, span * 0.18)
    for pair, label in zip(shown, labels):
        fig.add_annotation(
            x=max(all_tm) + pad * 0.55, y=label,
            text=f"{pair['amplicon_size']} bp", showarrow=False,
            xanchor="left", font=dict(size=11, color=INK_GREY),
        )
    _layout(fig, title, height=120 + 34 * len(shown))
    fig.update_xaxes(
        title="Melting temperature (C)",
        range=[min(all_tm) - pad, max(all_tm) + pad * 2.4],
    )
    fig.update_yaxes(autorange="reversed", showgrid=False,
                     tickfont=dict(size=11))
    return fig
