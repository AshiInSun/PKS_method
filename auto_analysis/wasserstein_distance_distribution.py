"""
Distance de Wasserstein entre distributions de distances (histogrammes des
longueurs de plus courts chemins).

Lit les fichiers distance_distribution.json presents dans chaque sous-dossier
gen_{model}/, au format (celui que tu as colle) :
    {
      "__original__": {"distribution": [...], "diameter": ..., "disconnected_fraction": ...},
      "g": {"distribution": [...], "diameter": ..., "disconnected_fraction": ...},
      "g_0": {"distribution": [...], ...},
      ...
      "g_49": {"distribution": [...], ...}
    }

Contrairement au script clustering (qui recevait des vecteurs de valeurs
brutes), ici "distribution" est deja un histogramme (probabilites/frequences
indexees par distance 0, 1, 2, ...). On calcule donc la distance de
Wasserstein entre l'histogramme original et celui de chaque graphe genere,
en ponderant le support [0, len(distribution)-1] par ces frequences
(u_weights / v_weights de scipy.stats.wasserstein_distance).

Usage:
    python wasserstein_distance_distribution.py <root_dir> [out.json]

<root_dir> doit contenir des sous-dossiers gen_<model>/distance_distribution.json
    ex: root_dir/gen_jdm/distance_distribution.json
        root_dir/gen_ftr1/distance_distribution.json
        root_dir/gen_no_constraint/distance_distribution.json

Sortie (out.json):
    {
      "gen_jdm": {
        "per_graph": {"g": 0.0123, "g_0": 0.0098, ...},
        "mean": 0.0110,
        "std": 0.0015
      },
      "gen_ftr1": { ... },
      ...
    }
"""

import sys
import json
import glob
import os
import numpy as np
from scipy.stats import wasserstein_distance


def compute_model_distances(original_dist, model_graphs):
    """
    original_dist : histogramme (liste) des distances de l'original
    model_graphs  : dict {nom_graphe: {"distribution": [...], ...}} pour un modele donne
    """
    per_graph = {}
    for name, content in model_graphs.items():
        vec = content["distribution"]
        orig = original_dist

        if len(vec) != len(orig):
            # supports de tailles differentes -> on les aligne (padding de zeros)
            n = max(len(vec), len(orig))
            vec = vec + [0.0] * (n - len(vec))
            orig = orig + [0.0] * (n - len(orig))

        support = np.arange(len(orig))
        d = wasserstein_distance(support, support, u_weights=orig, v_weights=vec)
        per_graph[name] = d

    values = list(per_graph.values())
    mean = float(np.mean(values)) if values else None
    std = float(np.std(values)) if values else None

    return {
        "per_graph": per_graph,
        "mean": mean,
        "std": std,
    }


def main():
    if len(sys.argv) < 2:
        print("Usage: python wasserstein_distance_distribution.py <root_dir> [out.json]")
        sys.exit(1)

    root_dir = sys.argv[1]
    out_path = sys.argv[2] if len(sys.argv) > 2 else "wasserstein_distance_distribution.json"

    ALLOWED_MODELS = {"gen_ftr1", "gen_f3ccr1", "gen_no_constraint", "gen_jdm"}

    pattern = os.path.join(root_dir, "gen_*", "distance_distribution.json")
    files = sorted(glob.glob(pattern))
    files = [f for f in files if os.path.basename(os.path.dirname(f)) in ALLOWED_MODELS]

    if not files:
        print(f"ERROR: aucun fichier trouve avec le pattern {pattern}")
        sys.exit(1)

    results = {}
    for filepath in files:
        model_name = os.path.basename(os.path.dirname(filepath))

        with open(filepath) as f:
            data = json.load(f)

        original_content = data.get("__original__")
        if original_content is None:
            print(f"  [SKIP] {filepath}: pas de cle '__original__'")
            continue
        original_dist = original_content["distribution"]

        model_graphs = {k: v for k, v in data.items() if k != "__original__"}

        print(f"Model: {model_name} ({len(model_graphs)} graphs) [{filepath}]")
        results[model_name] = compute_model_distances(original_dist, model_graphs)
        mean = results[model_name]['mean']
        std = results[model_name]['std']
        if mean is None:
            print(f"  [SKIP] {model_name}: aucun graphe genere, mean/std = None")
        else:
            print(f"  mean Wasserstein = {mean:.4f} (std={std:.4f})")

    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)

    print(f"\nDone. Results saved to {out_path}")
    return results


if __name__ == "__main__":
    main()