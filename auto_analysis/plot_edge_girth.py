#!/usr/bin/env python3
"""
Trace la distribution d'edge-girth à partir du JSON de edge_girth_analysis.py.

    python plot_edge_girth.py edge_girth.json -o edge_girth.png
"""
import argparse
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from edge_girth_analysis import INF_KEY, ORIGINAL_COLOR, color, label, sortkey


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("json")
    ap.add_argument("-o", "--out", default="edge_girth.png")
    args = ap.parse_args()

    with open(args.json) as f:
        res = json.load(f)

    orig = res["__original__"]["edge_girth_pct"]
    models = [k for k in res if k != "__original__"]
    keys = sorted(set(orig) | {k for m in models for r in res[m].values() for k in r["edge_girth_pct"]}, key=sortkey)

    x = np.arange(len(keys))
    w = 0.8 / (len(models) + 1)
    fig, ax = plt.subplots(figsize=(7, 3.8))
    ax.bar(x - 0.4 + w / 2, [orig.get(k, 0) for k in keys], w, label="original",
           color=ORIGINAL_COLOR, edgecolor="black", linewidth=0.6)

    for i, m in enumerate(models, start=1):
        if not res[m]:
            print(f"[warn] {m}: aucun graphe, modèle absent de la figure")
            continue
        vals = np.array([[r["edge_girth_pct"].get(k, 0.0) for k in keys] for r in res[m].values()])
        mean = vals.mean(axis=0)
        # L'arrondi flottant peut rendre mean - min ou max - mean très légèrement négatif,
        # ce que matplotlib refuse pour yerr.
        yerr = np.clip([mean - vals.min(axis=0), vals.max(axis=0) - mean], 0, None)
        ax.bar(x - 0.4 + w / 2 + i * w, mean, w, yerr=yerr, capsize=2, label=label(m),
               color=color(m), edgecolor="black", linewidth=0.6)

    ax.set_xticks(x)
    ax.set_xticklabels(["∞" if k == INF_KEY else k for k in keys])
    ax.set_xlabel("edge-girth $g_e$")
    ax.set_ylabel("fraction d'arêtes")
    ax.legend()
    fig.tight_layout()
    fig.savefig(args.out, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()