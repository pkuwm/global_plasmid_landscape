#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Plot plasmid-cluster connectivity networks.

Input:
    plasmid_cluster.xlsx
Required columns:
    Cluster, Ecosystem, genus

Output:
    cluster_connectivity_networks/ecosystem_genus_connectivity.pdf
"""

from pathlib import Path
import math

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch


# =========================
# Configuration
# =========================
INPUT = Path("plasmid_ecosystem_genus_connectivity.xlsx")
OUTDIR = Path("cluster_connectivity_networks")
OUTPUT = OUTDIR / "ecosystem_genus_connectivity.pdf"

ECOSYSTEM_ORDER = [
    "Human", "Plant", "Soil", "Livestock", "Natural Water",
    "Food", "Wastewater", "Wildlife", "Sediment", "Extreme Env",
]

GENUS_ORDER = [
    "Escherichia", "Acinetobacter", "Salmonella", "Enterococcus",
    "Klebsiella", "Shigella", "Enterobacter", "Pseudomonas",
    "Citrobacter", "Staphylococcus",
]

PALETTE = [
    "#4F8DBA", "#4E6479", "#6E8A2F", "#8D4F2C", "#0C5A12",
    "#D9A11F", "#95A374", "#6E95AE", "#B96E5C", "#476F35",
]


# =========================
# Data processing
# =========================
def load_data(path: Path) -> pd.DataFrame:
    df = pd.read_excel(path)

    required = {"Cluster", "Ecosystem", "genus"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing required columns: {', '.join(sorted(missing))}")

    df = df.copy()
    df["Cluster"] = df["Cluster"].fillna("-").astype(str)
    df["Ecosystem"] = df["Ecosystem"].fillna("-").astype(str)
    df["genus"] = df["genus"].fillna("-").astype(str)

    return df[df["Cluster"] != "-"].copy()


def compute_connectivity(
    df: pd.DataFrame,
    group_col: str,
    group_order: list[str],
) -> tuple[pd.Series, pd.DataFrame]:
    """Return cluster richness per group and pairwise shared-cluster counts."""
    available = set(df.loc[df[group_col] != "-", group_col])
    groups = [g for g in group_order if g in available]

    work = (
        df.loc[df[group_col].isin(groups), ["Cluster", group_col]]
        .drop_duplicates()
    )

    presence = (
        work.assign(value=1)
        .pivot(index="Cluster", columns=group_col, values="value")
        .fillna(0)
        .reindex(columns=groups, fill_value=0)
        .astype(int)
    )

    sizes = presence.sum(axis=0)
    shared = presence.T @ presence

    return sizes, shared


def select_top_edges(
    shared: pd.DataFrame,
    top_k_per_node: int,
    min_shared: int,
) -> list[tuple[str, str, float]]:
    """
    Keep the strongest edges for each node.
    Duplicate undirected edges are merged.
    """
    selected = {}

    for src in shared.index:
        candidates = (
            shared.loc[src]
            .drop(index=src)
            .sort_values(ascending=False)
        )

        kept = 0
        for dst, value in candidates.items():
            value = float(value)

            if value < min_shared:
                continue

            edge = tuple(sorted((src, dst)))
            selected[edge] = max(value, selected.get(edge, 0.0))

            kept += 1
            if kept >= top_k_per_node:
                break

    return [
        (a, b, w)
        for (a, b), w in sorted(
            selected.items(),
            key=lambda x: x[1],
            reverse=True,
        )
    ]


# =========================
# Plotting
# =========================
def scale_value(
    value: float,
    vmin: float,
    vmax: float,
    out_min: float,
    out_max: float,
) -> float:
    if math.isclose(vmin, vmax):
        return (out_min + out_max) / 2
    return out_min + (value - vmin) / (vmax - vmin) * (out_max - out_min)


def circular_positions(nodes: list[str]) -> dict[str, tuple[float, float]]:
    angles = np.linspace(
        np.deg2rad(-82),
        np.deg2rad(278),
        len(nodes),
        endpoint=False,
    )
    return {
        node: (math.cos(angle), math.sin(angle))
        for node, angle in zip(nodes, angles)
    }


def wrap_label(text: str) -> str:
    words = text.split()
    if len(words) <= 1:
        return text
    if len(words) == 2:
        return "\n".join(words)

    mid = math.ceil(len(words) / 2)
    return " ".join(words[:mid]) + "\n" + " ".join(words[mid:])


def draw_panel(
    ax,
    sizes: pd.Series,
    edges: list[tuple[str, str, float]],
    title: str,
    panel_label: str,
    global_size_range: tuple[float, float],
    global_edge_range: tuple[float, float],
):
    nodes = list(sizes.index)
    pos = circular_positions(nodes)
    colors = {
        node: PALETTE[i % len(PALETTE)]
        for i, node in enumerate(nodes)
    }

    size_min, size_max = global_size_range
    edge_min, edge_max = global_edge_range

    # guide circle
    circle = plt.Circle(
        (0, 0), 1.0,
        fill=False,
        linewidth=0.8,
        edgecolor="#E7E1D8",
        zorder=0,
    )
    ax.add_patch(circle)

    # edges
    node_index = {node: i for i, node in enumerate(nodes)}

    for src, dst, weight in sorted(edges, key=lambda x: x[2]):
        x1, y1 = pos[src]
        x2, y2 = pos[dst]

        gap = abs(node_index[src] - node_index[dst])
        gap = min(gap, len(nodes) - gap)

        sign = 1 if node_index[dst] > node_index[src] else -1
        rad = sign * (0.12 + 0.035 * gap)

        width = scale_value(weight, edge_min, edge_max, 0.8, 6.0)
        alpha = scale_value(weight, edge_min, edge_max, 0.30, 0.80)

        edge = FancyArrowPatch(
            (x1, y1),
            (x2, y2),
            arrowstyle="-",
            connectionstyle=f"arc3,rad={rad}",
            linewidth=width,
            color=colors[src],
            alpha=alpha,
            zorder=1,
        )
        ax.add_patch(edge)

    # nodes
    for node in nodes:
        x, y = pos[node]
        richness = float(sizes.loc[node])
        node_size = scale_value(
            richness,
            size_min,
            size_max,
            1800,
            6000,
        )

        ax.scatter(
            x, y,
            s=node_size,
            color=colors[node],
            edgecolor="white",
            linewidth=2.0,
            zorder=3,
        )

        ax.text(
            x, y,
            wrap_label(node),
            ha="center",
            va="center",
            fontsize=8.5,
            fontweight="bold",
            color="white",
            zorder=4,
        )

        ax.text(
            x,
            y - 0.18,
            f"{int(richness)} clusters",
            ha="center",
            va="top",
            fontsize=7.5,
            color="#666666",
            zorder=4,
        )

    ax.text(
        0.01, 0.98,
        panel_label,
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=18,
        fontweight="bold",
    )

    ax.set_title(
        title,
        fontsize=14,
        fontweight="bold",
        pad=16,
    )

    ax.set_xlim(-1.35, 1.35)
    ax.set_ylim(-1.35, 1.35)
    ax.set_aspect("equal")
    ax.axis("off")


def add_legends(
    fig,
    global_size_range: tuple[float, float],
    global_edge_range: tuple[float, float],
):
    size_min, size_max = global_size_range
    edge_min, edge_max = global_edge_range

    # Node-size legend
    size_values = [
        size_min,
        (size_min + size_max) / 2,
        size_max,
    ]

    node_handles = []
    node_labels = []

    for value in size_values:
        marker_size = math.sqrt(
            scale_value(value, size_min, size_max, 1800, 6000)
        )
        handle = plt.Line2D(
            [],
            [],
            marker="o",
            linestyle="",
            markersize=marker_size / 3,
            markerfacecolor="#A9B6C0",
            markeredgecolor="white",
        )
        node_handles.append(handle)
        node_labels.append(str(int(round(value))))

    leg1 = fig.legend(
        node_handles,
        node_labels,
        title="Node size\n(cluster richness)",
        loc="lower center",
        bbox_to_anchor=(0.40, 0.015),
        ncol=3,
        frameon=False,
        fontsize=8,
        title_fontsize=9,
    )

    # Edge-width legend
    edge_values = [
        edge_min,
        (edge_min + edge_max) / 2,
        edge_max,
    ]

    edge_handles = []
    edge_labels = []

    for value in edge_values:
        lw = scale_value(value, edge_min, edge_max, 0.8, 6.0)
        handle = plt.Line2D(
            [0], [0],
            linewidth=lw,
            color="#7A5848",
        )
        edge_handles.append(handle)
        edge_labels.append(str(int(round(value))))

    fig.legend(
        edge_handles,
        edge_labels,
        title="Edge width\n(shared clusters)",
        loc="lower center",
        bbox_to_anchor=(0.65, 0.015),
        ncol=3,
        frameon=False,
        fontsize=8,
        title_fontsize=9,
    )

    fig.add_artist(leg1)


def main():
    df = load_data(INPUT)

    eco_sizes, eco_shared = compute_connectivity(
        df,
        "Ecosystem",
        ECOSYSTEM_ORDER,
    )
    genus_sizes, genus_shared = compute_connectivity(
        df,
        "genus",
        GENUS_ORDER,
    )

    eco_edges = select_top_edges(
        eco_shared,
        top_k_per_node=2,
        min_shared=20,
    )
    genus_edges = select_top_edges(
        genus_shared,
        top_k_per_node=2,
        min_shared=10,
    )

    if len(eco_sizes) == 0 or len(genus_sizes) == 0:
        raise ValueError("No valid ecosystem/genus groups found in input data.")

    all_edge_weights = [w for _, _, w in eco_edges + genus_edges]
    if not all_edge_weights:
        raise ValueError("No edges passed the current thresholds.")

    global_size_range = (
        float(min(eco_sizes.min(), genus_sizes.min())),
        float(max(eco_sizes.max(), genus_sizes.max())),
    )
    global_edge_range = (
        float(min(all_edge_weights)),
        float(max(all_edge_weights)),
    )

    fig, axes = plt.subplots(
        1, 2,
        figsize=(16, 8.4),
        constrained_layout=False,
    )

    draw_panel(
        axes[0],
        eco_sizes,
        eco_edges,
        title="Ecosystem connectivity",
        panel_label="a",
        global_size_range=global_size_range,
        global_edge_range=global_edge_range,
    )

    draw_panel(
        axes[1],
        genus_sizes,
        genus_edges,
        title="Genus connectivity",
        panel_label="b",
        global_size_range=global_size_range,
        global_edge_range=global_edge_range,
    )

    fig.suptitle(
        "Connectivity landscape across ecosystems and host genera",
        fontsize=17,
        fontweight="bold",
        y=0.97,
    )

    fig.text(
        0.5,
        0.93,
        "Node size represents cluster richness; edge width represents raw shared plasmid-cluster count.",
        ha="center",
        fontsize=9.5,
        color="#666666",
    )

    add_legends(
        fig,
        global_size_range,
        global_edge_range,
    )

    plt.subplots_adjust(
        left=0.03,
        right=0.97,
        top=0.88,
        bottom=0.13,
        wspace=0.04,
    )

    OUTDIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(
        OUTPUT,
        format="pdf",
        bbox_inches="tight",
    )
    plt.close(fig)

    print(f"Saved: {OUTPUT}")


if __name__ == "__main__":
    main()