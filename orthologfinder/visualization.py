"""Figures drawn from the result dictionary (or a loaded ``results.json``).

Nothing is simulated or filled in: a figure without data is reported as unavailable,
together with the reason.
"""

from __future__ import annotations

import io
import math
from collections import Counter, defaultdict
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import matplotlib as mpl
import networkx as nx
import numpy as np
import pandas as pd
import seaborn as sns
from Bio import Phylo
from matplotlib.axes import Axes
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

from orthologfinder.phylogeny import root_tree, split_supports, tip_names

INK, MUTED, GRID, AXIS, NEUTRAL = "#191919", "#666666", "#e7e7e7", "#c2c2c2", "#b4b4b4"
CATEGORICAL = (
    "#257de0",
    "#f47230",
    "#00b894",
    "#f2a600",
    "#ee7fac",
    "#008a17",
    "#6a4ce2",
    "#ec4647",
)
MARKERS = ("o", "s", "^", "D", "v", "P", "X", "h")  # second channel besides colour
BLUES = LinearSegmentedColormap.from_list(
    "orthologfinder_blue", ["#e8f2fe", "#9dc8f7", "#519ced", "#2370cd", "#0e3d7e"]
)
STYLE: Any = {
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "font.size": 9,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.titlelocation": "left",
    "axes.titlepad": 12,
    "axes.labelsize": 9,
    "axes.labelcolor": MUTED,
    "axes.edgecolor": AXIS,
    "axes.linewidth": 0.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.axisbelow": True,
    "grid.color": GRID,
    "grid.linewidth": 0.7,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "text.color": INK,
    "legend.frameon": False,
    "legend.fontsize": 8,
    "svg.hashsalt": "orthologfinder",
}


class NoDataError(Exception):
    """Raised by a plot function when the results contain nothing to draw."""


@dataclass(frozen=True)
class FigureInfo:
    name: str
    title: str
    caption: str
    png: str | None = None
    svg: str | None = None
    unavailable: str = ""


def _figure(width: float, height: float) -> tuple[Figure, Axes]:
    figure = Figure(figsize=(width, height), layout="constrained")
    FigureCanvasAgg(figure)
    return figure, figure.add_subplot()


def _species(result: dict[str, Any]) -> list[str]:
    return [s["species"] for s in result["species"]]


def _style_of(result: dict[str, Any]) -> dict[str, tuple[str, str]]:
    """Fixed colour and marker per species; from the ninth species on both are neutral."""
    return {
        s: (CATEGORICAL[i], MARKERS[i]) if i < len(CATEGORICAL) else (NEUTRAL, "o")
        for i, s in enumerate(_species(result))
    }


def _legend(result: dict[str, Any]) -> list[Line2D]:
    return [
        Line2D([], [], marker=m, color=c, linestyle="", markersize=7, label=s)
        for s, (c, m) in _style_of(result).items()
    ]


def _short(name: str) -> str:
    """``Genus species rest`` -> ``G. species rest`` for tight axes."""
    genus, _, rest = name.partition(" ")
    return f"{genus[0]}. {rest}" if rest else name


def _heatmap(ax: Axes, table: pd.DataFrame, label: str, **options: Any) -> None:
    if options.get("cbar", True):
        options["cbar_kws"] = {"label": label, "shrink": 0.7}
    sns.heatmap(
        table,
        ax=ax,
        cmap=BLUES,
        linewidths=options.pop("linewidths", 1.5),
        linecolor="white",
        **options,
    )
    ax.set_facecolor("#f4f4f4")
    ax.tick_params(length=0)
    bar = ax.collections[0].colorbar
    if bar is not None:
        outline: Any = bar.outline
        outline.set_visible(False)
        bar.ax.tick_params(length=0)


# --- figures -------------------------------------------------------------------------


def identity_heatmap(result: dict[str, Any]) -> Figure:
    rows = [c for c in result["candidates"] if c["identity"] is not None]
    if not rows:
        raise NoDataError("there are no ortholog candidates")
    table = pd.DataFrame(
        {
            "group": [c["group_id"] for c in rows],
            "pair": [f"{_short(c['query_species'])}\n{_short(c['subject_species'])}" for c in rows],
            "identity": [c["identity"] for c in rows],
        }
    ).pivot_table(index="group", columns="pair", values="identity", aggfunc="mean")
    table = table.loc[table.mean(axis=1).sort_values(ascending=False, kind="stable").index]
    labelled = len(table) <= result["config"]["visualization"]["max_labels"]
    figure, ax = _figure(
        max(5.5, 2.6 + 1.0 * table.shape[1]), min(9.0, max(3.2, 1.6 + 0.2 * len(table)))
    )
    _heatmap(
        ax, table, "Mean identity (%)", yticklabels=labelled, linewidths=1.0 if labelled else 0.0
    )
    ax.set_xlabel("Species pair")
    ax.set_ylabel(
        "Ortholog candidate group" if labelled else f"{len(table)} ortholog candidate groups"
    )
    long = max(len(line) for name in table.columns for line in name.split("\n")) > 16
    ax.tick_params(axis="x", rotation=90 if long or table.shape[1] > 6 else 0)
    ax.set_title("Sequence identity of ortholog candidates")
    return figure


def candidate_network(result: dict[str, Any]) -> Figure:
    limit = result["config"]["visualization"]["max_network_nodes"]
    by_group: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for c in result["candidates"]:
        by_group[c["group_id"]].append(c)
    if not by_group:
        raise NoDataError("there are no ortholog candidates")
    chosen: list[dict[str, Any]] = []
    nodes = 0
    for group in result["ortholog_groups"]:  # largest first
        if chosen and nodes + group["n_members"] > limit:
            break
        chosen.append(group)
        nodes += group["n_members"]
    n_columns = max(1, math.ceil(math.sqrt(len(chosen) * 1.5)))
    n_rows = math.ceil(len(chosen) / n_columns)
    figure, ax = _figure(max(6.0, 1.25 * n_columns), max(3.6, 1.35 * n_rows + 0.9))
    styles = _style_of(result)
    colors = {"seed": "#8a8a8a", "co": "#cfcfcf", "conflict": "#dc3c3d"}
    for index, group in enumerate(chosen):
        x0, y0 = (index % n_columns) * 2.8, -(index // n_columns) * 2.9
        graph: nx.Graph = nx.Graph()
        for c in by_group[group["group_id"]]:
            kind = (
                "conflict"
                if c["evidence_level"] == "conflicting_evidence"
                else ("seed" if c["role"] == "seed_rbh" else "co")
            )
            graph.add_edge(
                (c["query_species"], c["query_id"]),
                (c["subject_species"], c["subject_id"]),
                kind=kind,
            )
        order = sorted(graph.nodes)
        layout = (
            nx.circular_layout(order)
            if len(order) <= 12
            else nx.spring_layout(graph, seed=1, iterations=100)
        )
        position = {n: (x0 + layout[n][0], y0 + layout[n][1]) for n in order}
        for kind, style, width in (
            ("co", "solid", 1.0),
            ("seed", "solid", 1.4),
            ("conflict", (0, (3, 2)), 1.8),
        ):
            lines = [
                (position[a], position[b]) for a, b, k in graph.edges(data="kind") if k == kind
            ]
            ax.add_collection(
                LineCollection(
                    lines, colors=colors[kind], linewidths=width, linestyles=style, zorder=1
                )
            )
        for species, (color, marker) in styles.items():
            points = np.array([position[n] for n in order if n[0] == species])
            if len(points):
                ax.scatter(
                    points[:, 0],
                    points[:, 1],
                    s=46,
                    c=color,
                    marker=marker,
                    edgecolors="white",
                    linewidths=1.0,
                    zorder=2,
                )
        ax.text(x0, y0 - 1.42, group["group_id"], ha="center", va="top", fontsize=6.5, color=MUTED)
    ax.set_xlim(-1.4, (n_columns - 1) * 2.8 + 1.4)
    ax.set_ylim(-(n_rows - 1) * 2.9 - 1.9, 1.3)
    ax.set_aspect("equal")
    ax.set_axis_off()
    total = len(result["ortholog_groups"])
    shown = "" if len(chosen) == total else f" ({len(chosen)} largest of {total} groups)"
    figure.suptitle(
        f"Ortholog candidate network{shown}", x=0.02, ha="left", fontsize=11, fontweight="bold"
    )
    handles = [
        *_legend(result),
        Line2D([], [], color=colors["seed"], lw=1.4, label="reciprocal best hit"),
        Line2D([], [], color=colors["co"], lw=1.4, label="co-ortholog candidate"),
        Line2D(
            [],
            [],
            color=colors["conflict"],
            lw=1.8,
            ls=(0, (3, 2)),
            label="gene tree suggests paralogy",
        ),
    ]
    figure.legend(handles=handles, loc="outside lower center", ncols=3)
    return figure


def species_matrix(result: dict[str, Any]) -> Figure:
    if not result["candidates"]:
        raise NoDataError("there are no ortholog candidates")
    names = _species(result)
    counts = Counter(
        tuple(sorted((g["species_a"], g["species_b"]))) for g in result["relationship_groups"]
    )
    values = np.full((len(names), len(names)), np.nan)
    for i, a in enumerate(names):
        for j, b in enumerate(names):
            if i != j:
                values[i, j] = counts[tuple(sorted((a, b)))]
    labels = [_short(n) for n in names]
    side = max(4.6, 2.4 + 0.75 * len(names))
    figure, ax = _figure(side + 0.8, side)
    _heatmap(
        ax,
        pd.DataFrame(values, labels, labels),
        "Relationship groups",
        vmin=0,
        annot=len(names) <= 12,
        cbar=len(names) > 12,
        fmt=".0f",
        square=True,
    )
    ax.tick_params(axis="x", rotation=90)
    ax.tick_params(axis="y", rotation=0)
    ax.set_title("Candidate relationship groups per species pair")
    return figure


def _cross_hits(result: dict[str, Any]) -> pd.DataFrame:
    hits = pd.DataFrame(result["hits"])
    if hits.empty or (cross := hits[hits["query_species"] != hits["subject_species"]]).empty:
        raise NoDataError("there are no hits between species")
    pairs = set()
    for r in result["rbh"]:
        if r["status"].startswith("reciprocal"):
            a, b = (r["species_a"], r["sequence_a"]), (r["species_b"], r["sequence_b"])
            pairs |= {(*a, *b), (*b, *a)}
    keys = zip(
        cross["query_species"],
        cross["query"],
        cross["subject_species"],
        cross["subject"],
        strict=True,
    )
    return cross.assign(reciprocal=[k in pairs for k in keys])


def coverage_plot(result: dict[str, Any]) -> Figure:
    hits = _cross_hits(result)
    search = result["config"]["search"]
    q, s = search["min_query_coverage"], search["min_subject_coverage"]
    crowded = len(hits) > 1000
    figure = Figure(figsize=(9.0, 5.0), layout="constrained")
    FigureCanvasAgg(figure)
    panels = figure.subplots(1, 2, sharex=True, sharey=True)
    for ax, value, color, label in (
        (panels[0], True, CATEGORICAL[0], "Reciprocal best hits"),
        (panels[1], False, CATEGORICAL[1], "Other hits"),
    ):
        part = hits[hits["reciprocal"] == value]
        ax.scatter(
            part["query_coverage"],
            part["subject_coverage"],
            s=9 if crowded else 40,
            c=color,
            alpha=0.35 if crowded else 0.7,
            edgecolors="none",
            rasterized=crowded,
        )
        ax.axvline(q, color=MUTED, lw=1.2, ls=(0, (6, 4)))
        ax.axhline(s, color=MUTED, lw=1.2, ls=(0, (6, 4)))
        ax.set(xlim=(0, 103), ylim=(0, 103), xlabel="Query coverage (%)")
        ax.grid(True)
        ax.set_title(f"{label} (n={len(part):,})", fontsize=9.5, fontweight="normal")
    panels[0].set_ylabel("Subject coverage (%)")
    figure.suptitle(
        f"Coverage of cross-species hits (dashed: thresholds {q:g} % and {s:g} %)",
        x=0.02,
        ha="left",
        fontsize=11,
        fontweight="bold",
    )
    return figure


def _histogram(values: pd.DataFrame, column: str, xlabel: str, title: str) -> Figure:
    figure, ax = _figure(6.4, 4.0)
    groups = [values.loc[values["reciprocal"], column], values.loc[~values["reciprocal"], column]]
    ax.hist(
        groups,
        bins=30,
        stacked=True,
        color=[CATEGORICAL[0], CATEGORICAL[1]],
        edgecolor="white",
        linewidth=0.8,
        label=[f"reciprocal best hit (n={len(groups[0]):,})", f"other hit (n={len(groups[1]):,})"],
    )
    ax.set(xlabel=xlabel, ylabel="Number of hits")
    ax.grid(True, axis="y")
    ax.set_title(title)
    figure.legend(loc="outside lower center", ncols=2)
    return figure


def evalue_distribution(result: dict[str, Any]) -> Figure:
    hits = _cross_hits(result)
    # BLAST prints 0 below about 1e-180; those hits have no finite logarithm.
    finite = hits[hits["evalue"] > 0]
    zero = len(hits) - len(finite)
    if finite.empty:
        raise NoDataError("all E-values are reported as 0")
    finite = finite.assign(score=-np.log10(finite["evalue"]))
    note = f"\n({zero:,} further hits have E = 0 and are not shown)" if zero else ""
    return _histogram(
        finite, "score", r"$-\log_{10}$(E-value)", f"E-values of cross-species hits{note}"
    )


def bitscore_distribution(result: dict[str, Any]) -> Figure:
    return _histogram(
        _cross_hits(result),
        "bitscore",
        "Bit score of the best HSP",
        "Bit scores of cross-species hits",
    )


def relationship_chart(result: dict[str, Any]) -> Figure:
    counts = Counter(g["relationship"] for g in result["relationship_groups"])
    if not counts:
        raise NoDataError("there are no ortholog candidates")
    names = ["one-to-one", "one-to-many", "many-to-one", "many-to-many"]
    values = [counts[n] for n in names]
    figure, ax = _figure(6.4, 2.9)
    bars = ax.barh(names, values, height=0.5, color=CATEGORICAL[0])
    ax.bar_label(bars, labels=[f"{v:,}" for v in values], padding=4, fontsize=9)
    ax.invert_yaxis()
    ax.grid(True, axis="x")
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0, labelcolor=INK)
    ax.margins(x=0.1)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.set_xlabel("Groups, summed over all species pairs")
    ax.set_title("Candidate relationship classes")
    return figure


def conservation_plot(result: dict[str, Any]) -> Figure:
    if not result["alignments"]:
        raise NoDataError("no multiple sequence alignment was made (MAFFT missing or disabled)")
    species_count = {g["group_id"]: g["n_species"] for g in result["ortholog_groups"]}
    chosen = max(
        result["alignments"],
        key=lambda a: (species_count[a["group_id"]], a["n_sequences"], a["alignment_length"]),
    )
    scores = np.array([np.nan if v is None else v for v in chosen["conservation"]], dtype=float)
    window = min(11, max(1, len(scores) // 10 * 2 + 1))
    smooth = pd.Series(scores).rolling(window, center=True, min_periods=1).mean()
    x = np.arange(1, len(scores) + 1)
    figure = Figure(figsize=(8.4, 4.4), layout="constrained")
    FigureCanvasAgg(figure)
    top, bottom = figure.subplots(2, 1, sharex=True, height_ratios=[3, 1])
    top.vlines(x, 0, np.nan_to_num(scores), color="#cce3fd", linewidth=max(0.4, 420 / len(x)))
    top.plot(x, smooth, color=CATEGORICAL[0], linewidth=1.8)
    top.set(ylim=(0, 1.03), ylabel="Conservation")
    top.set_title(
        f"Conservation profile of {chosen['group_id']} "
        f"({chosen['n_sequences']} sequences, {chosen['alignment_length']} columns)"
    )
    top.grid(True, axis="y")
    figure.legend(
        handles=[
            Line2D([], [], color="#cce3fd", lw=5, label="single column"),
            Line2D([], [], color=CATEGORICAL[0], lw=1.8, label=f"mean over {window} columns"),
        ],
        loc="outside lower center",
        ncols=2,
    )
    bottom.fill_between(x, chosen["gap_fraction"], step="mid", color=NEUTRAL, linewidth=0)
    bottom.set(
        ylim=(0, 1), ylabel="Gap fraction", xlabel="Alignment column", xlim=(0.5, len(x) + 0.5)
    )
    bottom.grid(True, axis="y")
    return figure


def family_plot(result: dict[str, Any]) -> Figure:
    families = result["gene_families"]
    if not families:
        raise NoDataError("no gene family with at least two members was found")
    names = _species(result)
    # Families that deviate from one copy per species carry the interesting information.
    ranked = sorted(
        families, key=lambda f: (-sum(abs(f["copies"][s] - 1) for s in names), f["family_id"])
    )
    shown = ranked[:30]
    table = pd.DataFrame(
        [[f["copies"][s] for s in names] for f in shown],
        index=[f["family_id"] for f in shown],
        columns=[_short(n) for n in names],
    )
    figure, ax = _figure(max(5.0, 2.8 + 0.85 * len(names)), max(3.0, 1.7 + 0.24 * len(shown)))
    _heatmap(
        ax,
        table,
        "Gene copies",
        annot=True,
        fmt="d",
        vmin=0,
        cbar=False,
        annot_kws={"fontsize": 7.5},
    )
    long = max(len(_short(n)) for n in names) > 14
    ax.tick_params(axis="x", rotation=90 if long or len(names) > 5 else 0)
    ax.tick_params(axis="y", rotation=0)
    ax.set_ylabel("Gene family")
    suffix = (
        ""
        if len(shown) == len(families)
        else (f"\n({len(shown)} of {len(families)} families, most unequal copy numbers first)")
    )
    ax.set_title(f"Gene copies per family and species{suffix}")
    return figure


def gene_tree(result: dict[str, Any]) -> Figure:
    drawable = [t for t in result["trees"] if t["n_tips"] <= 60]
    if not drawable:
        raise NoDataError("no gene tree of a drawable size is available")
    conflicts = {
        c["group_id"] for c in result["candidates"] if c["evidence_level"] == "conflicting_evidence"
    }
    family_conflict = {
        g["family_id"] for g in result["ortholog_groups"] if g["group_id"] in conflicts
    }
    chosen = max(drawable, key=lambda t: (t["family_id"] in family_conflict, t["n_tips"]))
    tree = Phylo.read(io.StringIO(chosen["newick"]), "newick")
    supports = split_supports(tree)
    everything = frozenset(tip_names(tree))
    if chosen["rooting_for_evidence"] == "midpoint":
        root_tree(tree, "midpoint")
    tree.ladderize()
    tips = tree.get_terminals()
    y: dict[int, float] = {id(t): float(i) for i, t in enumerate(tips)}
    for clade in tree.get_nonterminals(order="postorder"):
        y[id(clade)] = sum(y[id(c)] for c in clade.clades) / len(clade.clades)
    x = {id(c): d for c, d in tree.depths().items()}
    figure, ax = _figure(7.6, max(3.2, 1.6 + 0.32 * len(tips)))
    span = max(x.values()) or 1.0
    for clade in tree.get_nonterminals():
        ys = [y[id(c)] for c in clade.clades]
        ax.plot([x[id(clade)]] * 2, [min(ys), max(ys)], color="#555555", lw=1.3)
        for child in clade.clades:
            ax.plot([x[id(clade)], x[id(child)]], [y[id(child)]] * 2, color="#555555", lw=1.3)
        side = frozenset(t.name for t in clade.get_terminals())
        support = supports.get(everything - side if min(everything) in side else side)
        if support is not None and clade is not tree.root:
            ax.annotate(
                f"{support:.2f}",
                (x[id(clade)], y[id(clade)]),
                xytext=(-3, 3),
                textcoords="offset points",
                ha="right",
                fontsize=6.5,
                color=MUTED,
            )
    styles = _style_of(result)
    for tip in tips:
        color, marker = styles[chosen["tip_species"][tip.name]]
        ax.scatter(
            x[id(tip)], y[id(tip)], s=42, c=color, marker=marker, edgecolors="white", zorder=3
        )
        ax.text(
            x[id(tip)] + 0.02 * span,
            y[id(tip)],
            tip.name.rsplit("|", 1)[0],
            va="center",
            fontsize=8,
        )
    ax.set_xlim(-0.03 * span, 1.35 * span)
    ax.set_ylim(len(tips) - 0.4, -0.6)
    ax.set_yticks([])
    ax.spines["left"].set_visible(False)
    ax.set_xlabel("Substitutions per site" if chosen["source"] == "FastTree" else "Branch length")
    ax.set_title(
        f"Gene tree of {chosen['family_id']} ({chosen['source']}, "
        f"{chosen['rooting_for_evidence'].replace('_', ' ')} rooting)"
    )
    figure.legend(handles=_legend(result), loc="outside lower center", ncols=2)
    return figure


FIGURES: list[tuple[str, str, str, Callable[[dict[str, Any]], Figure]]] = [
    (
        "identity_heatmap",
        "Sequence identity heatmap",
        "Mean percentage identity of the candidate pairs in each group. Empty cells have no "
        "candidate pair for that species pair.",
        identity_heatmap,
    ),
    (
        "candidate_network",
        "Ortholog candidate network",
        "Each point is a sequence. Edges join candidate pairs; a dashed red edge marks a pair "
        "whose gene tree suggests a duplication, i.e. paralogy.",
        candidate_network,
    ),
    (
        "species_matrix",
        "Species comparison matrix",
        "Number of candidate relationship groups for each species pair.",
        species_matrix,
    ),
    (
        "coverage",
        "Query versus subject coverage",
        "Coverage is calculated separately for query and subject from the union of aligned "
        "intervals. Points far from the diagonal indicate fragments or partial matches.",
        coverage_plot,
    ),
    (
        "evalue_distribution",
        "E-value distribution",
        "Hits between species, both search directions.",
        evalue_distribution,
    ),
    (
        "bitscore_distribution",
        "Bit score distribution",
        "Hits between species, both search directions.",
        bitscore_distribution,
    ),
    (
        "relationship_classes",
        "Relationship classification",
        "Classes of the co-ortholog candidate groups. They are computational candidates, not "
        "confirmed orthology relationships.",
        relationship_chart,
    ),
    (
        "conservation_profile",
        "Alignment conservation profile",
        "Gap-weighted Shannon conservation for the group that covers most species.",
        conservation_plot,
    ),
    (
        "gene_families",
        "Gene family comparison",
        "Copy number of each similarity-based gene family. A zero means that no homolog passed the "
        "thresholds, which is not proof of gene loss.",
        family_plot,
    ),
    (
        "gene_tree",
        "Gene tree",
        "Values at the nodes are the branch supports given by the tree source. A gene tree is not "
        "a species tree, and its root position is an assumption.",
        gene_tree,
    ),
]


def render_figures(result: dict[str, Any], folder: Path) -> list[FigureInfo]:
    """Draw every figure as PNG and SVG; unavailable ones are listed with the reason."""
    folder.mkdir(parents=True, exist_ok=True)
    dpi = result["config"]["visualization"]["dpi"]
    infos = []
    for name, title, caption, function in FIGURES:
        try:
            with mpl.rc_context(STYLE):
                figure = function(result)
                figure.savefig(folder / f"{name}.png", dpi=dpi, facecolor="white")
                figure.savefig(folder / f"{name}.svg", facecolor="white", metadata={"Date": None})
        except NoDataError as exc:
            infos.append(FigureInfo(name, title, caption, unavailable=str(exc)))
            continue
        infos.append(
            FigureInfo(
                name, title, caption, f"{folder.name}/{name}.png", f"{folder.name}/{name}.svg"
            )
        )
    return infos
