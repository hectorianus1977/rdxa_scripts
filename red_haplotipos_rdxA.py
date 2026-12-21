#!/usr/bin/env python3
"""red_haplotipos_rdxA.py - minimum spanning network of haplotypes (79 complete codons).
python red_haplotipos_rdxA.py --fasta rdxA_window_79codons_17seq.fasta --codon90-index 40 --q50 10306,10313 --out net_out
"""
import argparse, collections, itertools, os
import numpy as np, networkx as nx
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

def read(p):
    d, k = {}, None
    for l in open(p):
        l = l.strip()
        if l.startswith(">"): k = l[1:]; d[k] = []
        elif k: d[k].append(l)
    return {a: "".join(b).upper() for a, b in d.items()}

ap = argparse.ArgumentParser(); ap.add_argument("--fasta", required=True); ap.add_argument("--codon90-index", type=int, required=True)
ap.add_argument("--q50", default=""); ap.add_argument("--out", default="net_out"); a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
S = read(a.fasta); q50 = set(a.q50.split(",")); i0 = 3 * a.codon90_index
K = {n for n, s in S.items() if s[i0:i0+3] in ("AAA", "AAG")}
hap = collections.defaultdict(list)
for n, s in S.items(): hap[s].append(n)
hs, hn = list(hap), list(hap.values()); m = len(hs)
D = np.array([[sum(x != y for x, y in zip(p, q)) for q in hs] for p in hs])
n = len(S); p = np.array([len(v) for v in hn]) / n
print(f"sequences={n} haplotypes={m} Hd={n/(n-1)*(1-np.sum(p**2)):.3f} max_distance={D.max()}")
T = nx.minimum_spanning_tree(nx.from_numpy_array(D))
def bott(i, j):
    path = nx.shortest_path(T, i, j); return max(T[u][v]["weight"] for u, v in zip(path, path[1:]))
msn = [(i, j, int(D[i, j])) for i in range(m) for j in range(i + 1, m) if D[i, j] == bott(i, j)]
G = nx.Graph(); G.add_nodes_from(range(m)); [G.add_edge(i, j, w=d) for i, j, d in msn]
dist = dict(nx.all_pairs_dijkstra_path_length(G, weight="w")); pos = nx.kamada_kawai_layout(G, dist=dist)
Kidx = [i for i, h in enumerate(hn) if h[0] in K]; sub = G.subgraph(Kidx)
print(f"edges={len(msn)} R90K haplotypes={len(Kidx)} components_among_R90K={nx.number_connected_components(sub)}")
fig, ax = plt.subplots(figsize=(8, 6.6))
for i, j, d in msn:
    ax.plot([pos[i][0], pos[j][0]], [pos[i][1], pos[j][1]], color="#777", lw=1.2, zorder=1)
    ax.text((pos[i][0]+pos[j][0])/2, (pos[i][1]+pos[j][1])/2, str(d), fontsize=7, ha="center", va="center", bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=.85), zorder=2)
for i, h in enumerate(hn):
    nm = h[0]; col = "#1f6fb2" if nm.startswith("hp") else ("#e6a23c" if nm in K else "#bdbdbd")
    ax.scatter(*pos[i], s=260*len(h)**0.8, color=col, edgecolor="#b03a2e" if nm in q50 else "k", linewidth=2.5 if nm in q50 else .8, zorder=3)
    ax.text(pos[i][0], pos[i][1]-.085, "/".join(h), fontsize=7.5, ha="center", va="top", zorder=4)
leg = [Line2D([], [], marker="o", ls="", color="#1f6fb2", mec="k", label="H. pylori reference"), Line2D([], [], marker="o", ls="", color="#e6a23c", mec="k", label="Guerrero, R90K"), Line2D([], [], marker="o", ls="", color="#bdbdbd", mec="k", label="Guerrero, R90"), Line2D([], [], marker="o", ls="", color="w", mec="#b03a2e", mew=2.5, label="Guerrero, Q50*")]
ax.legend(handles=leg, loc="lower left", fontsize=8, frameon=False); ax.axis("off"); ax.margins(.12); plt.tight_layout()
plt.savefig(os.path.join(a.out, "Figure5_haplotype_network.png"), dpi=300); plt.savefig(os.path.join(a.out, "Figure5_haplotype_network.pdf"))
