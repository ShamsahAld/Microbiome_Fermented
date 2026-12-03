"""Show where the graphlet differences sit in the two networks.

Uses positive (co-occurrence) edges only, like scripts/graphlets.py.
Writes three figures to results/figures/ (PNG and PDF):
  graphlet_counts   graphlets per edge, consumers vs non-consumers
  graphlet_core     zoom on the densest part: every genus in a 4-clique
  graphlet_rewired  zoom on the genera whose local wiring changed most
                    (lowest GDV similarity) and their neighbours
In the zooms, each genus sits in the same place in both panels.
Edges in a 4-clique are brick red, edges in a triangle (but no 4-clique) gold,
other edges grey. In the rewired zoom only edges touching the rewired genera
(filled dark) are drawn.
"""
from itertools import combinations
import math
import re
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import networkx as nx
import pandas as pd
import yaml

seed = yaml.safe_load(Path("config/config.yaml").read_text())["seed"]
out = Path("results/figures")
out.mkdir(parents=True, exist_ok=True)

GROUPS = {"consumer": "Fermented-plant consumers", "nonconsumer": "Non-consumers"}
DARK, TEAL, ORANGE, GREY, BG = "#12302F", "#2F7A74", "#D9822B", "#B9B9B2", "#FFFFFF"
K4, TRI = "#B5452B", "#E3B04B"  # zoom edge colours (orange/teal mean the groups)
N_REWIRED = 6  # genera with the lowest GDV similarity to show

plt.rcParams.update({"font.size": 12, "axes.edgecolor": DARK, "text.color": DARK,
                     "axes.labelcolor": DARK, "xtick.color": DARK, "ytick.color": DARK})


def positive_graph(group):
    full = nx.read_graphml(f"results/networks/{group}.graphml")
    return nx.Graph((u, v) for u, v, d in full.edges(data=True) if d["weight"] > 0)


def edge_roles(g):
    """Edge -> 'k4' if in a 4-clique, 'tri' if in a triangle only, else 'plain'."""
    role = {frozenset(e): "plain" for e in g.edges()}
    for u, v in g.edges():
        if set(g[u]) & set(g[v]):
            role[frozenset((u, v))] = "tri"
    for clique in nx.find_cliques(g):
        if len(clique) >= 4:
            for u, v in combinations(clique, 2):
                role[frozenset((u, v))] = "k4"
    return role


def label(n):
    n = re.sub(r"_\d+$", "", n)  # drop Greengenes2 number suffixes (Blautia_A_141781)
    return n.replace("_unclassified", " (unclass.)")


def packed_layout(g):
    """Lay out each connected piece on its own and place the pieces side by side,
    so a small separate cluster does not squash the rest into a dot."""
    pieces = sorted(nx.connected_components(g), key=len, reverse=True)
    pos, x, y, row_h = {}, 0.0, 0.0, 0.0
    width = 2.2 * math.sqrt(len(pieces[0]))  # row width set by the biggest piece
    for nodes in pieces:
        r = math.sqrt(len(nodes))  # piece radius grows with its size
        if x > 0 and x + 2 * r > width:
            x, y, row_h = 0.0, y - row_h - 1.2, 0.0
        sub = g.subgraph(nodes)
        if len(nodes) == 1:
            p = {next(iter(nodes)): (0.0, 0.0)}
        else:
            p = nx.spring_layout(sub, seed=seed, iterations=500, scale=r)
        for n, (px, py) in p.items():
            pos[n] = (x + r + px, y - r + py)
        x += 2 * r + 1.2
        row_h = max(row_h, 2 * r)
    return pos


graphs = {g: positive_graph(g) for g in GROUPS}
roles = {g: edge_roles(G) for g, G in graphs.items()}

# ---- 1. Graphlets per edge -------------------------------------------------
counts = pd.read_csv("results/graphlets/graphlet_counts.tsv", sep="\t", index_col="graphlet")
per_edge = counts.drop(index="G0 edge") / counts.loc["G0 edge"]
shapes = {  # graphlet: (node positions, edges) for the little drawings
    "G1 path-3": ([(0, 0), (1, 0), (2, 0)], [(0, 1), (1, 2)]),
    "G2 triangle": ([(0, 0), (2, 0), (1, 1.6)], [(0, 1), (1, 2), (0, 2)]),
    "G3 path-4": ([(0, 0), (1, 0), (2, 0), (3, 0)], [(0, 1), (1, 2), (2, 3)]),
    "G4 star": ([(1, 0.8), (0, 0), (1, 2), (2, 0)], [(0, 1), (0, 2), (0, 3)]),
    "G5 square": ([(0, 0), (2, 0), (2, 2), (0, 2)], [(0, 1), (1, 2), (2, 3), (3, 0)]),
    "G6 triangle+tail": ([(0, 0), (2, 0), (1, 1.6), (3, 1.6)], [(0, 1), (1, 2), (0, 2), (2, 3)]),
    "G7 diamond": ([(1, 0), (0, 1), (2, 1), (1, 2)], [(0, 1), (0, 2), (1, 3), (2, 3), (1, 2)]),
    "G8 complete-4": ([(0, 0), (2, 0), (2, 2), (0, 2)],
                      [(0, 1), (1, 2), (2, 3), (3, 0), (0, 2), (1, 3)]),
}
names = [s for s in shapes if s in per_edge.index]
fig, ax = plt.subplots(figsize=(13, 6))
x = range(len(names))
w = 0.38
ax.bar([i - w / 2 for i in x], per_edge.loc[names, "consumer"], w, color=ORANGE, label=GROUPS["consumer"])
ax.bar([i + w / 2 for i in x], per_edge.loc[names, "nonconsumer"], w, color=TEAL, label=GROUPS["nonconsumer"])
ax.set_yscale("log")
ax.set_ylabel("graphlets per edge (log scale)")
ax.set_xticks(list(x))
ax.set_xticklabels([n.split(" ", 1)[1] for n in names])
ax.spines[["top", "right"]].set_visible(False)
ax.legend(frameon=False, loc="upper right")
for i, name in enumerate(names):  # draw each shape above its bars
    pts, es = shapes[name]
    ins = ax.inset_axes([(i + 0.5) / len(names) - 0.035, 1.02, 0.07, 0.14])
    for a, b in es:
        ins.plot([pts[a][0], pts[b][0]], [pts[a][1], pts[b][1]], color=DARK, lw=1.4)
    ins.scatter(*zip(*pts), s=22, color=DARK, zorder=3)
    ins.set_xlim(-0.5, 3.5); ins.set_ylim(-0.5, 2.5); ins.axis("off")
for i, name in enumerate(names):  # mark graphlets absent from a network
    for dx, g in ((-w / 2, "consumer"), (w / 2, "nonconsumer")):
        if counts.loc[name, g] == 0:
            ax.text(i + dx, ax.get_ylim()[0], "0", ha="center", va="bottom", fontsize=12)
n_e = counts.loc["G0 edge"]
ax.set_title(f"Graphlets per positive edge (consumers {n_e['consumer']} edges, "
             f"non-consumers {n_e['nonconsumer']} edges)", pad=70)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(out / f"graphlet_counts.{ext}", dpi=300, bbox_inches="tight")
plt.close(fig)


# ---- 2 and 3. Zooms ---------------------------------------------------------
def zoom(nodes, filename, title, focus=None):
    """focus: if given, draw only edges touching these genera and fill them dark."""
    nodes = set(nodes)
    union = nx.Graph()
    union.add_nodes_from(nodes)
    for G in graphs.values():
        union.add_edges_from(e for e in G.subgraph(nodes).edges()
                             if focus is None or set(e) & focus)
    pos = packed_layout(union)
    xs, ys = zip(*pos.values())
    aspect = (max(ys) - min(ys) + 2) / (max(xs) - min(xs) + 2)
    fig, axes = plt.subplots(1, 2, figsize=(20, min(14, max(7, 10 * aspect + 2))))
    for ax, (g, name) in zip(axes, GROUPS.items()):
        G = graphs[g].subgraph(nodes)
        if focus is not None:
            G = nx.Graph([e for e in G.edges() if set(e) & focus])
            G.add_nodes_from(n for n in focus if n in graphs[g])
        r = roles[g]
        n_k4 = sum(1 for c in nx.find_cliques(G) if len(c) >= 4)
        for kind, colour, width in (("plain", GREY, 1.2), ("tri", TRI, 2.6), ("k4", K4, 3.8)):
            es = [e for e in G.edges() if r[frozenset(e)] == kind]
            nx.draw_networkx_edges(G, pos, edgelist=es, ax=ax, edge_color=colour, width=width)
        missing = [n for n in nodes if n not in G]  # genus without positive edges here
        nx.draw_networkx_nodes(union, pos, nodelist=missing, ax=ax, node_size=120,
                               node_color=BG, edgecolors=GREY, linewidths=1.2)
        nx.draw_networkx_nodes(G, pos, ax=ax, node_size=[70 + 22 * G.degree(n) for n in G],
                               node_color=[DARK if focus and n in focus else BG for n in G],
                               edgecolors=DARK, linewidths=1.6)
        for n, (px, py) in pos.items():
            ax.text(px, py - 0.28, label(n), ha="center", va="top", fontsize=10,
                    color=DARK if n in G else GREY,
                    fontweight="bold" if focus and n in focus else "normal",
                    zorder=1.5, bbox=dict(facecolor="white", edgecolor="none", alpha=0.75, pad=0.5))
        ax.set_title(f"{name}\n{G.number_of_edges()} edges shown, "
                     f"{n_k4} maximal cliques of 4+", fontsize=14)
        ax.margins(0.12)
        ax.axis("off")
    handles = [Line2D([], [], color=K4, lw=3.8, label="edge in a 4-clique"),
               Line2D([], [], color=TRI, lw=2.6, label="edge in a triangle"),
               Line2D([], [], color=GREY, lw=1.2, label="other edge"),
               Line2D([], [], marker="o", ls="", markerfacecolor=BG, markeredgecolor=GREY,
                      markersize=10, label="no edge shown in this group")]
    fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=12)
    fig.suptitle(title + "\nPositive edges only; edge colour = role in the whole network; "
                 "same layout in both panels; size = degree", fontsize=14)
    fig.tight_layout(rect=(0, 0.06, 1, 0.95))
    for ext in ("png", "pdf"):
        fig.savefig(out / f"{filename}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


core = {n for G in graphs.values() for c in nx.find_cliques(G) if len(c) >= 4 for n in c}
zoom(core, "graphlet_core", "Where the 4-cliques are: every genus in a 4-clique in either group")

sim = pd.read_csv("results/graphlets/gdv_similarity.tsv", sep="\t")
sim = sim[(sim.degree_consumer > 0) | (sim.degree_nonconsumer > 0)]
rewired = list(sim.nsmallest(N_REWIRED, "gdv_similarity").genus)
nbrs = {m for G in graphs.values() for n in rewired if n in G for m in G[n]}
zoom(set(rewired) | nbrs, "graphlet_rewired",
     f"The {N_REWIRED} most rewired genera (filled; lowest GDV similarity) and their partners",
     focus=set(rewired))

print("wrote results/figures/graphlet_counts, graphlet_core, graphlet_rewired (.png, .pdf)")
print("4-clique genera:", len(core), "| most rewired:", ", ".join(rewired))
