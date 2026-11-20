"""
Distance distribution pipeline:
- Reads SSV/GML files (edge lists)
- Computes the shortest-path-length distribution (proportion of pairs per distance)
- Outputs a JSON with one vector per file, same structure as graphlet_analysis.py
  (__original__ + one entry per generated graph)
"""

import sys
import json
import glob
import os
from igraph import Graph as IGraph
from collections import defaultdict

MAX_DIST = 20  # distances 1..MAX_DIST are kept individually, tail goes in overflow bin


def ssv_to_igraph(filepath):
    """Read SSV edge list and return igraph Graph"""
    edges = []
    nodes = set()
    with open(filepath) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('%'):
                continue
            parts = line.split()
            if len(parts) >= 2:
                u, v = int(parts[0]), int(parts[1])
                if u != v:
                    edges.append((u, v))
                    nodes.add(u)
                    nodes.add(v)

    node_list = sorted(nodes)
    node_map = {n: i for i, n in enumerate(node_list)}
    remapped = [(node_map[u], node_map[v]) for u, v in edges]

    g = IGraph(n=len(node_list), edges=remapped)
    g.simplify()
    for i, v in enumerate(g.vs):
        v['name'] = str(node_list[i])
    return g


def gml_to_igraph(filepath):
    g = IGraph.Read_GML(filepath)
    g = g.as_undirected()
    g.simplify()

    for v in g.vs:
        if 'name' not in v.attributes() or v['name'] is None:
            v['name'] = str(v.index)
        else:
            v['name'] = str(v['name'])

    return g


def load_graph(filepath):
    if filepath.endswith('.gml'):
        return gml_to_igraph(filepath)
    return ssv_to_igraph(filepath)


def distance_distribution(g, max_dist=MAX_DIST):
    """
    Returns a vector of length max_dist + 2:
      - index d (0-indexed, d in [0, max_dist-1]) -> proportion of connected pairs at distance d+1
      - last index -> proportion of connected pairs at distance > max_dist
    Also returns the fraction of disconnected pairs and the largest observed distance,
    stored alongside under separate keys by the caller.
    """
    h = g.path_length_hist(directed=False)

    dist_counts = defaultdict(int)
    for left, right, count in h.bins():
        d = int(left)
        dist_counts[d] += count

    connected_pairs = sum(dist_counts.values())
    total_pairs = connected_pairs + h.unconnected

    vec = [0.0] * (max_dist + 1)
    for d, c in dist_counts.items():
        idx = d - 1 if d <= max_dist else max_dist
        vec[idx] += c

    if connected_pairs > 0:
        vec = [c / connected_pairs for c in vec]

    max_observed = max(dist_counts.keys()) if dist_counts else 0
    disconnected_fraction = h.unconnected / total_pairs if total_pairs > 0 else 0.0

    return {
        "distribution": vec,          # proportions among connected pairs, index 0 = distance 1, last = ">max_dist"
        "diameter": max_observed,
        "disconnected_fraction": disconnected_fraction,
    }


def main():
    """
    Usage:
      python distance_analysis.py <generated_folder> [original_file.gml|.ssv] [out.json]
    """
    folder = sys.argv[1] if len(sys.argv) > 1 else '.'
    original_file = sys.argv[2] if len(sys.argv) > 2 else None
    out = sys.argv[3] if len(sys.argv) > 3 else "distance_distribution.json"

    results = {}

    if original_file and os.path.exists(original_file):
        print(f"Processing original: {original_file}")
        g = load_graph(original_file)
        results['__original__'] = distance_distribution(g)
    elif original_file:
        print(f"Warning: original file not found: {original_file}")

    files = sorted(glob.glob(os.path.join(folder, '*')))
    files = [f for f in files if os.path.isfile(f)
             and not os.path.basename(f).endswith('.txt')
             and not os.path.basename(f).endswith('.log')]

    for i, fpath in enumerate(files):
        name = os.path.basename(fpath)
        print(f"[{i+1}/{len(files)}] {name}")
        try:
            g = load_graph(fpath)
            results[name] = distance_distribution(g)
        except Exception as e:
            print(f"  ERROR: {e}")

    with open(out, 'w') as f:
        json.dump(results, f)

    print(f"\nDone. Results saved to {out}")
    return results


if __name__ == '__main__':
    main()