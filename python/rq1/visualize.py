"""Figures for RQ1 (hub centrality) and RQ4 (co-targeted proteins).

Usage (from the python/ directory):

    .venv/bin/python -m rq1.visualize
"""
from __future__ import annotations

import argparse
from pathlib import Path

import igraph as ig
import matplotlib.pyplot as plt
import matplotlib.cm as cm
import matplotlib.colors as mcolors
import matplotlib.lines as mlines

from cancer_network.paths import DEFAULT_COMPOUND_TARGET_PATH, DEFAULT_MAPPING_PATH
from cancer_network.ppi import DEFAULT_PPI_PATH
from rq1.reproduce_rq1 import load_graph, top_hubs

TOP_N_HUBS = 10


def plot_top_hubs(g: ig.Graph, output_path: Path, top_n: int = TOP_N_HUBS) -> None:
    hubs = top_hubs(g, top_n).iloc[::-1]  # reverse so the biggest hub ends up on top

    norm = mcolors.Normalize(vmin=hubs["Betweenness"].min(), vmax=hubs["Betweenness"].max())
    colors = cm.Reds(norm(hubs["Betweenness"]))

    fig, ax = plt.subplots(figsize=(8, 5))
    bars = ax.barh(hubs["Protein"], hubs["Degree"], color=colors, edgecolor="#333333", linewidth=0.5)
    for bar, degree in zip(bars, hubs["Degree"]):
        ax.text(bar.get_width() + max(hubs["Degree"]) * 0.01, bar.get_y() + bar.get_height() / 2,
                 f"{degree:,}", va="center", fontsize=9)

    ax.set_xlabel("Degree (drug-target edges + target-target PPI edges)")
    ax.set_title(f"Top {top_n} hub proteins — RQ1")
    ax.spines[["top", "right"]].set_visible(False)

    sm = cm.ScalarMappable(norm=norm, cmap=cm.Reds)
    sm.set_array([])
    cbar = fig.colorbar(sm, ax=ax, pad=0.02)
    cbar.set_label("Betweenness centrality")

    fig.tight_layout()
    fig.savefig(output_path, dpi=150)
    plt.close(fig)


def _packed_layout(sub: ig.Graph) -> dict[str, tuple[float, float]]:
    """Lay out the main connected component with force-direction, then pack any
    smaller components (isolated nodes, small pairs) in a tidy row underneath -
    avoids the huge empty space a force-directed layout leaves around
    disconnected pieces when it spreads them apart with nothing pulling them back.
    """
    components = sorted(sub.connected_components(mode="weak"), key=len, reverse=True)

    def local_coords(idx_list: list[int]) -> list[tuple[float, float]]:
        if len(idx_list) == 1:
            return [(0.0, 0.0)]
        if len(idx_list) == 2:
            return [(-0.4, 0.0), (0.4, 0.0)]
        layout = sub.induced_subgraph(idx_list).layout("kk")
        return [tuple(point) for point in layout]

    coords_by_vertex: dict[int, tuple[float, float]] = {}
    main_idx = components[0]
    for i, vtx in enumerate(main_idx):
        coords_by_vertex[vtx] = local_coords(main_idx)[i]

    xs = [c[0] for c in coords_by_vertex.values()]
    ys = [c[1] for c in coords_by_vertex.values()]
    xmin, xmax, ymin, ymax = min(xs), max(xs), min(ys), max(ys)
    row_y = ymin - (ymax - ymin) * 0.25
    cursor_x = xmin
    gap = (xmax - xmin) * 0.08

    for comp in components[1:]:
        local = local_coords(comp)
        lxs = [p[0] for p in local]
        lys = [p[1] for p in local]
        width = max(lxs) - min(lxs)
        offset_x = cursor_x - min(lxs)
        offset_y = row_y - (sum(lys) / len(lys))
        for i, vtx in enumerate(comp):
            lx, ly = local[i]
            coords_by_vertex[vtx] = (lx + offset_x, ly + offset_y)
        cursor_x += width + gap

    return {sub.vs[i]["name"]: coords_by_vertex[i] for i in range(sub.vcount())}


def plot_target_ppi_network(g: ig.Graph, drug_target_edges, ppi_edges, output_path: Path, top_n: int = TOP_N_HUBS) -> None:
    protein_names = sorted(set(drug_target_edges["to"]))
    full_degree = dict(zip(g.vs["name"], g.degree()))
    hub_names = set(top_hubs(g, top_n)["Protein"])

    name_to_edges = list(zip(ppi_edges["from"], ppi_edges["to"]))
    sub = ig.Graph()
    sub.add_vertices(protein_names)
    sub.add_edges(name_to_edges)
    sub.simplify(multiple=True, loops=True)

    coords = _packed_layout(sub)

    degrees = [full_degree[n] for n in protein_names]
    dmin, dmax = min(degrees), max(degrees)
    sizes = {n: 150 + 900 * (full_degree[n] - dmin) / (dmax - dmin or 1) for n in protein_names}

    fig, ax = plt.subplots(figsize=(9, 9))
    for a, b in name_to_edges:
        xa, ya = coords[a]
        xb, yb = coords[b]
        ax.plot([xa, xb], [ya, yb], color="#bbbbbb", linewidth=1, zorder=1)

    for name in protein_names:
        x, y = coords[name]
        is_hub = name in hub_names
        ax.scatter(
            x, y, s=sizes[name],
            color="#d62728" if is_hub else "#4c72b0",
            edgecolor="white", linewidth=1, zorder=2,
        )
        ax.annotate(name, (x, y), textcoords="offset points", xytext=(0, 8),
                    ha="center", fontsize=8, zorder=3)

    ax.set_title(f"Protein-protein interactions among the {len(protein_names)} drug-target proteins — RQ1")
    ax.set_xticks([])
    ax.set_yticks([])
    for spine in ax.spines.values():
        spine.set_visible(False)

    hub_handle = mlines.Line2D([], [], color="#d62728", marker="o", linestyle="", markersize=10,
                                label=f"Top {top_n} hub (by degree)")
    other_handle = mlines.Line2D([], [], color="#4c72b0", marker="o", linestyle="", markersize=10,
                                  label="Other drug-target protein")
    ax.legend(handles=[hub_handle, other_handle], loc="upper left", frameon=False)
    ax.text(0.99, 0.01, "Node size ~ total degree (drug + PPI edges)", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=8, color="#666666")
    ax.margins(0.12)

    fig.tight_layout()
    fig.savefig(output_path, dpi=150)
    plt.close(fig)


def run(input_csv: Path, mapping_csv: Path, ppi_path: Path, output_dir: Path) -> None:
    g, drug_target_edges, ppi_edges, _merged = load_graph(input_csv, mapping_csv, ppi_path)
    output_dir.mkdir(parents=True, exist_ok=True)
    plot_top_hubs(g, output_dir / "top_hubs.png")
    plot_target_ppi_network(g, drug_target_edges, ppi_edges, output_dir / "target_ppi_network.png")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--input", type=Path, default=DEFAULT_COMPOUND_TARGET_PATH)
    p.add_argument("--mapping", type=Path, default=DEFAULT_MAPPING_PATH)
    p.add_argument("--ppi", type=Path, default=DEFAULT_PPI_PATH)
    p.add_argument("--output", type=Path, default=Path("rq1/results"))
    args = p.parse_args()
    run(args.input, args.mapping, args.ppi, args.output)
    print(f"Wrote figures to {args.output}")
