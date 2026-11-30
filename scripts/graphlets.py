"""Graphlet analysis of the consumer and non-consumer networks.
Graphlets are counted on positive (co-occurrence) edges only, because graphlet methods assume unsigned graphs; the negative networks are too small for graphlet analysis.

Graphlets: small connected induced subgraphs with 2-4 nodes (9 shapes, 15 orbits).
- GDV (graphlet degree vector): per genus, how often it touches each orbit.
- Graphlet counts: how many of each shape each network contains.
- GDV similarity (Milenkovic & Przulj 2008): per genus present in both networks,
  how similar its local wiring is (1 = identical). Orbit weights use the
  orbit-dependency counts, normalized for 15 orbits.
Writes results/graphlets/{group}_gdv.tsv, graphlet_counts.tsv, gdv_similarity.tsv
"""
from itertools import combinations
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd

ORBITS = 15
O_DEP = np.array([1, 2, 2, 2, 3, 4, 3, 3, 4, 3, 4, 4, 4, 4, 3])
WEIGHTS = 1 - np.log(O_DEP) / np.log(ORBITS)
GRAPHLETS = {  # graphlet name: (orbit that identifies it, nodes on that orbit per graphlet)
    "G0 edge": (0, 2), "G1 path-3": (2, 1), "G2 triangle": (3, 3),
    "G3 path-4": (5, 2), "G4 star": (7, 1), "G5 square": (8, 4),
    "G6 triangle+tail": (11, 1), "G7 diamond": (13, 2), "G8 complete-4": (14, 4),
}

out = Path("results/graphlets")
out.mkdir(parents=True, exist_ok=True)


def orbit(size, m, d, degrees):
    """Orbit of a node with degree d in a connected graphlet of `size` nodes, m edges."""
    if size == 3:
        return 3 if m == 3 else (1 if d == 1 else 2)
    if m == 3:
        if sorted(degrees) == [1, 1, 1, 3]:
            return 6 if d == 1 else 7                    # star
        return 4 if d == 1 else 5                        # path
    if m == 4:
        if set(degrees) == {2}:
            return 8                                     # square
        return {1: 9, 2: 10, 3: 11}[d]                   # triangle with tail
    if m == 5:
        return 12 if d == 2 else 13                      # diamond
    return 14                                            # complete


def gdv(g):
    adj = {n: set(g[n]) for n in g}
    counts = {n: np.zeros(ORBITS, dtype=np.int64) for n in g}
    for n in g:
        counts[n][0] = len(adj[n])
    for comp in nx.connected_components(g):
        for size in (3, 4):
            for nodes in combinations(sorted(comp), size):
                deg = {n: sum(o in adj[n] for o in nodes if o != n) for n in nodes}
                m = sum(deg.values()) // 2
                if m < size - 1 or min(deg.values()) == 0:
                    continue                             # not connected
                degrees = list(deg.values())
                for n, d in deg.items():
                    counts[n][orbit(size, m, d, degrees)] += 1
    return pd.DataFrame.from_dict(counts, orient="index", columns=[f"o{i}" for i in range(ORBITS)])


def similarity(u, v):
    d = WEIGHTS * np.abs(np.log(u + 1) - np.log(v + 1)) / np.log(np.maximum(u, v) + 2)
    return 1 - d.sum() / WEIGHTS.sum()


groups = ["consumer", "nonconsumer"]
tables = {}
for group in groups:
    full = nx.read_graphml(f"results/networks/{group}.graphml")
    g = nx.Graph((u, v) for u, v, d in full.edges(data=True) if d["weight"] > 0)  # positive edges only
    tables[group] = gdv(g)
    tables[group].to_csv(out / f"{group}_gdv.tsv", sep="\t", index_label="genus")

counts = pd.DataFrame({
    group: {name: int(tables[group][f"o{o}"].sum() // per) for name, (o, per) in GRAPHLETS.items()}
    for group in groups})
counts.to_csv(out / "graphlet_counts.tsv", sep="\t", index_label="graphlet")

shared = tables["consumer"].index.intersection(tables["nonconsumer"].index)
sim = pd.DataFrame({
    "genus": shared,
    "degree_consumer": tables["consumer"].loc[shared, "o0"].values,
    "degree_nonconsumer": tables["nonconsumer"].loc[shared, "o0"].values,
    "gdv_similarity": [similarity(tables["consumer"].loc[n].to_numpy(float),
                                  tables["nonconsumer"].loc[n].to_numpy(float)) for n in shared],
}).sort_values("gdv_similarity")
sim.to_csv(out / "gdv_similarity.tsv", sep="\t", index=False)

print("Graphlet counts:")
print(counts.to_string())
print(f"\nGDV similarity, {len(shared)} genera in both networks "
      f"(median {sim.gdv_similarity.median():.3f}). Most changed local wiring:")
print(sim.head(10).round(3).to_string(index=False))
