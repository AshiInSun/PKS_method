#!/usr/bin/env python3
"""
Séquence d'edge-girth : original vs graphes générés.

Pour une arête e = (u, v) :
    g_e = 1 + d_{G-e}(u, v)       (inf si e est un pont)

Sortie JSON : {"__original__": {...}, "<nom_graphe_genere>": {...}, ...}
(même logique que distance_analysis.py)

Usage multi-modèles (dossier out_<graph>/ contenant gen_<modèle>/) :
    python edge_girth_analysis.py ORIGINAL --run-dir out/<cluster>/out_<graph> \
        --models no_constraint jdm ftr1 f3ccr1 -o eg.json --plot eg.png
Usage simple (un seul groupe de générés) :
    python edge_girth_analysis.py ORIGINAL GEN1 [GEN2 ...] -o eg.json --plot eg.png
(ORIGINAL / GEN* : .gml ou liste d'arêtes ; un dossier est expansé)
JSON : {"__original__": {...}, "<modèle>": {"<graphe généré>": {...}, ...}}
"""
import argparse
import json
import os
from collections import Counter, deque

import networkx as nx

INF_KEY = "inf"

# mêmes couleurs que plot_wasserstein_clustering.py (cohérence entre figures du pipeline)
ORIGINAL_COLOR = "black"
# dossier gen_<clé> -> (nom affiché, couleur)
MODEL_STYLE = {
    "no_constraint": ("1K", "#51ff3d"),
    "jdm": ("2K", "#2587f7"),
    "ftr1": ("T", "#E230E8"),
    "f3ccr1": ("3P", "#f72562"),
}


def label(m):
    return MODEL_STYLE.get(m, (m, None))[0]


def color(m):
    return MODEL_STYLE.get(m, (m, None))[1]


def read_graph(path):
    with open(path, "r", errors="ignore") as fh:
        head = fh.read(200).lower()
    is_gml = "graph" in head and "[" in head
    if path.endswith(".gml") or is_gml:
        G = nx.read_gml(path, label="id")
    else:
        # même lecture que graphlet_analysis.py : lignes vides et '%' ignorées, 2 premiers champs = arête
        G = nx.Graph()
        with open(path) as fh:
            for line in fh:
                line = line.strip()
                if not line or line.startswith("%"):
                    continue
                parts = line.split()
                if len(parts) >= 2 and int(parts[0]) != int(parts[1]):
                    G.add_edge(int(parts[0]), int(parts[1]))
    G = nx.Graph(G)
    G.remove_edges_from(nx.selfloop_edges(G))
    return G


def edge_girth(G, u, v):
    """BFS de u vers v dans G - (u,v). Retourne g_e, ou None si e est un pont."""
    dist = {u: 0}
    q = deque([u])
    while q:
        x = q.popleft()
        for y in G[x]:
            if x == u and y == v:
                continue  # on retire l'arête e
            if y not in dist:
                dist[y] = dist[x] + 1
                if y == v:
                    return dist[y] + 1
                q.append(y)
    return None


def analyse(G):
    girths = Counter()
    for u, v in G.edges():
        g = edge_girth(G, u, v)
        key = INF_KEY if g is None else str(g)
        girths[key] += 1
    m = G.number_of_edges()
    n_iso = sum(1 for _ in nx.isolates(G))
    return {
        "n_nodes": G.number_of_nodes(),
        "n_isolated": n_iso,
        "n_non_isolated": G.number_of_nodes() - n_iso,
        "n_edges": m,
        "edge_girth_counts": dict(sorted(girths.items(), key=lambda kv: (kv[0] == INF_KEY, int(kv[0]) if kv[0] != INF_KEY else 0))),
        "edge_girth_pct": {k: c / m if m else 0.0 for k, c in girths.items()},
    }


def expand(paths):
    out = []
    for p in paths:
        if os.path.isdir(p):
            # comme graphlet_analysis.py : tous les fichiers sauf .txt et .log (donc g, g_0, ..., g_49)
            out += sorted(os.path.join(p, f) for f in os.listdir(p)
                          if os.path.isfile(os.path.join(p, f)) and not f.endswith((".txt", ".log")))
        else:
            out.append(p)
    return out


def sortkey(k):
    return (k == INF_KEY, int(k) if k != INF_KEY else 0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("original")
    ap.add_argument("generated", nargs="*")
    ap.add_argument("--run-dir", default=None, help="dossier out_<graph> contenant gen_<modèle>/")
    ap.add_argument("--models", nargs="+", default=["no_constraint", "jdm", "ftr1", "f3ccr1"])
    ap.add_argument("--prefix", default="gen_")
    ap.add_argument("-o", "--out", default="edge_girth.json")
    ap.add_argument("--plot", default=None)
    args = ap.parse_args()

    if args.run_dir:
        groups = {}
        for m in args.models:
            d = os.path.join(args.run_dir, args.prefix + m)
            if not os.path.isdir(d):
                print(f"[warn] dossier introuvable : {d}")
                continue
            groups[m] = expand([d])
    else:
        groups = {"generated": expand(args.generated)}

    res = {"__original__": analyse(read_graph(args.original))}
    for name, paths in groups.items():
        res[name] = {}
        for p in paths:
            a = analyse(read_graph(p))
            if a["n_edges"] == 0:
                print(f"[warn] {name}: {p} -> 0 arête, ignoré (pas un graphe généré ?)")
                continue
            res[name][os.path.splitext(os.path.basename(p))[0]] = a
        if not res[name]:
            d = os.path.dirname(paths[0]) if paths else "?"
            print(f"[warn] {name}: aucun graphe exploitable. Contenu de {d} : {sorted(os.listdir(d))[:15] if os.path.isdir(d) else 'introuvable'}")
    with open(args.out, "w") as f:
        json.dump(res, f, indent=1)

    orig = res["__original__"]["edge_girth_pct"]
    models = [k for k in res if k != "__original__"]
    keys = sorted(set(orig) | {k for m in models for r in res[m].values() for k in r["edge_girth_pct"]}, key=sortkey)

    def stats(m, k):
        vals = [r["edge_girth_pct"].get(k, 0.0) for r in res[m].values()]
        return (sum(vals) / len(vals), min(vals), max(vals)) if vals else (float("nan"),) * 3

    # tableau console : fraction d'arêtes par g_e, moyenne sur les graphes générés (n entre parenthèses)
    print(f"{'g_e':>5} {'original':>9} " + " ".join(f"{label(m) + f' (n={len(res[m])})':>14}" for m in models))
    for k in keys:
        print(f"{k:>5} {orig.get(k, 0.0):9.3f} " + " ".join(f"{stats(m, k)[0]:14.3f}" for m in models))

    if args.plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np
        x = np.arange(len(keys))
        w = 0.8 / (len(models) + 1)
        fig, ax = plt.subplots(figsize=(7, 3.8))
        ax.bar(x - 0.4 + w / 2, [orig.get(k, 0) for k in keys], w, label="original", color=ORIGINAL_COLOR,
               edgecolor="black", linewidth=0.6)
        for i, m in enumerate(models, start=1):
            a = np.array([stats(m, k) for k in keys])
            ax.bar(x - 0.4 + w / 2 + i * w, a[:, 0], w, yerr=[a[:, 0] - a[:, 1], a[:, 2] - a[:, 0]],
                   capsize=2, label=label(m), color=color(m), edgecolor="black", linewidth=0.6)
        ax.set_xticks(x)
        ax.set_xticklabels([("∞" if k == INF_KEY else k) for k in keys])
        ax.set_xlabel("edge-girth $g_e$")
        ax.set_ylabel("fraction d'arêtes")
        ax.legend()
        fig.tight_layout()
        fig.savefig(args.plot, dpi=150, bbox_inches="tight", facecolor="white")


if __name__ == "__main__":
    main()