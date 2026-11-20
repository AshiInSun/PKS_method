"""
clustering_analysis.py

Calcule le coefficient de clustering local pour chaque noeud de chaque graphe
(original + modeles generes), regroupe les resultats par ego-network, et
produit une figure de comparaison de distributions (original vs modeles)
pour chaque ego.

Usage typique (adapte les chemins/patterns a ta structure Snakemake) :

    python clustering_analysis.py \
        --network-list network_to_handle.txt \
        --out-dir out/clustering

Structure reelle (Windows/PKS_method) :
    out/<cluster_name>_cluster/out_<ego_id>/<ego_id>.gml          -> original
    out/<cluster_name>_cluster/out_<ego_id>/<model_name>/*.gml    -> replications du modele

    avec cluster_name dans {stars, bowtie, dense, holes, sparse}
    et model_name dans MODEL_NAMES ci-dessous (gen_ft exclu volontairement).
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import seaborn as sns
from scipy.stats import gaussian_kde


MODEL_NAMES = ["gen_ftr1", "gen_f3ccr1", "gen_no_constraint", "gen_jdm"]
COLORS = {"gen_no_constraint": "#51ff3d", "gen_ftr1": "#E230E8", "gen_jdm": "#2587f7", "gen_f3ccr1": "#F72C25"}
LABELS = {"gen_ftr1": "T", "gen_no_constraint": "1K", "gen_jdm": "2K", "gen_f3ccr1": "3P"}


# ---------------------------------------------------------------------------
# 1. Calcul du clustering local
# ---------------------------------------------------------------------------

def compute_local_clustering(G):
    """
    Coefficient de clustering local pour chaque noeud d'un graphe.

    Les node id sont convertis en str, pour pouvoir aligner les noeuds
    entre l'original (lu en .gml) et les modeles (lus en edgelist),
    meme si les types d'id different au depart (int vs str).

    Retourne un dict {node_id_str: clustering_coeff}.
    """
    return {str(n): c for n, c in nx.clustering(G).items()}


def load_ego_ids(network_list_path):
    """
    Lit la liste des ego a traiter depuis network_to_handle.txt
    (un ego_id par ligne). Retourne None si le fichier n'existe pas,
    auquel cas tous les ego trouves sur disque seront traites.
    """
    path = Path(network_list_path)
    if not path.exists():
        return None
    with open(path, "r") as f:
        return {line.strip() for line in f if line.strip()}


def find_ego_dirs(data_dir):
    """
    Parcourt out/<cluster>_cluster/out_<ego_id>/ pour tous les clusters,
    et retourne un dict {ego_id: (cluster_name, ego_dir_path)}.
    """
    ego_dirs = {}
    for ego_dir in Path(data_dir).glob("*_cluster/out_*"):
        if not ego_dir.is_dir():
            continue
        ego_id = ego_dir.name[len("out_"):]  # retire le prefixe "out_"
        cluster_name = ego_dir.parent.name  # ex: "dense_cluster", garde le suffixe tel quel
        ego_dirs[ego_id] = (cluster_name, ego_dir)
    return ego_dirs


def find_model_paths(ego_dir, model_name):
    """
    Retourne la liste des .gml generes pour un modele donne, pour un ego donne.
    """
    model_dir = ego_dir / model_name
    if not model_dir.exists():
        return []
    return sorted(
        p for p in model_dir.iterdir()
        if p.is_file() and (p.name == "g" or p.name.startswith("g_"))
    )


def compute_clustering_per_ego(ego_id, ego_dir, model_names=MODEL_NAMES):
    """
    Calcule les coefficients de clustering local pour un ego.

    L'original renvoie un dict {node_id: coeff} (un seul graphe).
    Chaque modele renvoie une LISTE DE DICTS : un dict {node_id: coeff}
    par replication (pas de pooling), pour permettre de moyenner les KDE/CDF
    par replication plutot que par noeud (evite la pseudo-replication), et
    pour aligner les noeuds entre original et modele (calcul de MAE).

    Retourne un dict :
        {
            "original": {node_id: coeff, ...},
            "gen_ftr1": [{node_id: coeff, ...}, ...],  # un dict par replication
            "gen_f3ccr1": [...],
            "gen_no_constraint": [...],
            "gen_jdm": [...],
        }
    Une entree de modele absente (pas encore generee) est simplement omise.
    """
    result = {}

    original_path = ego_dir / f"{ego_id}.gml"
    if not original_path.exists():
        raise FileNotFoundError(f"Original manquant pour l'ego {ego_id} : {original_path}")

    G_orig = nx.read_gml(original_path, label="id")
    result["original"] = compute_local_clustering(G_orig)

    for model_name in model_names:
        paths = find_model_paths(ego_dir, model_name)
        if not paths:
            continue
        per_replication = []
        for p in paths:
            G = nx.read_edgelist(p)
            per_replication.append(compute_local_clustering(G))
        result[model_name] = per_replication

    return result


# ---------------------------------------------------------------------------
# 2. Figures par ego
# ---------------------------------------------------------------------------

def compute_mae_for_ego(clustering_dict, model_names=MODEL_NAMES):
    """
    Calcule le Mean Absolute Error (MAE) entre le clustering local de
    l'original et celui de chaque replication de chaque modele, noeud
    par noeud (alignes par node_id, communs aux deux graphes).

    Retourne un dict {model_name: [mae_rep0, mae_rep1, ...]} (une valeur
    de MAE par replication, pas de moyenne faite ici).
    """
    original_dict = clustering_dict.get("original", {})
    mae_per_model = {}

    for model_name in model_names:
        per_replication = clustering_dict.get(model_name)
        if not per_replication:
            continue

        mae_values = []
        for rep_dict in per_replication:
            common_nodes = set(original_dict) & set(rep_dict)
            if not common_nodes:
                continue
            diffs = [abs(original_dict[n] - rep_dict[n]) for n in common_nodes]
            mae_values.append(sum(diffs) / len(diffs))

        if mae_values:
            mae_per_model[model_name] = mae_values

    return mae_per_model


def plot_mae_bar_for_ego(ego_id, mae_dict, output_path):
    """
    Une figure = comparaison simple, en barres, du Mean Absolute Error (MAE)
    entre le clustering local de l'original et celui de chaque modele, un
    noeud par noeud (aligne par node_id), moyenne sur les replications.
    """
    fig, ax = plt.subplots(figsize=(6, 5))

    models = [m for m in MODEL_NAMES if m in mae_dict]
    means = [np.mean(mae_dict[m]) for m in models]
    stds = [np.std(mae_dict[m]) for m in models]
    colors = [COLORS.get(m) for m in models]
    labels = [LABELS.get(m, m) for m in models]

    x = np.arange(len(models))
    ax.bar(x, means, yerr=stds, color=colors, capsize=4)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=20, ha="right")
    ax.set_ylabel("Mean absolute error (local clustering)")

    fig.tight_layout()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=150)
    plt.close(fig)


def _ecdf(values, x_grid):
    """
    Fonction de repartition empirique (CDF) d'un vecteur de valeurs,
    evaluee sur x_grid : pour chaque x, fraction de values <= x.
    """
    values = np.sort(np.asarray(values))
    return np.searchsorted(values, x_grid, side="right") / len(values)


def plot_clustering_cdf_for_ego(ego_id, clustering_dict, output_path, grid_size=400):
    """
    Une figure = comparaison des distributions cumulatives (CDF) de
    clustering local (original vs modeles) pour UN ego.

    Meme logique d'agregation que plot_clustering_for_ego : une CDF par
    replication, puis moyenne +/- 1 ecart-type entre replications, pour
    eviter la pseudo-replication.
    """
    fig, ax = plt.subplots(figsize=(8, 5))
    x_grid = np.linspace(0, 1, grid_size)

    # --- Original : CDF simple, un seul graphe ---
    original_values = list(clustering_dict.get("original", {}).values())
    if len(original_values) >= 1:
        ax.plot(
            x_grid,
            _ecdf(original_values, x_grid),
            label="Original",
            color="black",
            linewidth=2,
        )

    # --- Modeles : moyenne des CDF par replication ---
    for model_name in MODEL_NAMES:
        per_replication = clustering_dict.get(model_name)
        if not per_replication:
            continue

        curves = [
            _ecdf(list(rep_dict.values()), x_grid)
            for rep_dict in per_replication
            if len(rep_dict) >= 1
        ]
        if not curves:
            continue

        curves = np.array(curves)
        mean_curve = curves.mean(axis=0)
        std_curve = curves.std(axis=0)

        color = COLORS.get(model_name)
        label = LABELS.get(model_name, model_name)

        ax.plot(x_grid, mean_curve, label=label, color=color, linewidth=1.5)
        ax.fill_between(
            x_grid,
            np.clip(mean_curve - std_curve, a_min=0, a_max=1),
            np.clip(mean_curve + std_curve, a_min=0, a_max=1),
            color=color,
            alpha=0.2,
        )

    ax.set_xlabel("Local clustering coefficient", fontsize=18)
    ax.set_ylabel("Cumulative proportion", fontsize=18)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.tick_params(axis="both", labelsize=16)
    ax.legend(fontsize=18)

    fig.tight_layout()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=150)
    plt.close(fig)


def plot_clustering_for_ego(ego_id, clustering_dict, output_path, grid_size=200):
    """
    Une figure = comparaison des distributions de clustering local
    (original vs modeles) pour UN ego.

    L'original est trace comme une KDE classique (un seul graphe).
    Chaque modele est trace comme la MOYENNE des KDE calculees separement
    sur chaque replication (une KDE par graphe genere), avec une bande
    +/- 1 ecart-type entre replications. Ca evite de pooler tous les
    noeuds de toutes les replications dans une seule KDE, ce qui
    surponderait les replications atypiques (pseudo-replication).
    """
    fig, ax = plt.subplots(figsize=(8, 5))
    x_grid = np.linspace(0, 1, grid_size)

    # --- Original : KDE simple, un seul graphe, sans remplissage ---
    original_values = list(clustering_dict.get("original", {}).values())
    if len(original_values) >= 2:
        sns.kdeplot(
            original_values,
            label="Original",
            ax=ax,
            fill=False,
            color="black",
            linewidth=2,
            clip=(0, 1),
        )

    # --- Modeles : moyenne des KDE par replication ---
    for model_name in MODEL_NAMES:
        per_replication = clustering_dict.get(model_name)
        if not per_replication:
            continue

        curves = []
        for rep_dict in per_replication:
            values = list(rep_dict.values())
            if len(values) < 2:
                continue
            kde = gaussian_kde(values)
            curves.append(kde(x_grid))

        if not curves:
            continue

        curves = np.array(curves)
        mean_curve = curves.mean(axis=0)
        std_curve = curves.std(axis=0)

        color = COLORS.get(model_name)
        label = LABELS.get(model_name, model_name)

        ax.plot(x_grid, mean_curve, label=label, color=color, linewidth=1.5)
        ax.fill_between(
            x_grid,
            np.clip(mean_curve - std_curve, a_min=0, a_max=None),
            mean_curve + std_curve,
            color=color,
            alpha=0.2,
        )

    ax.set_xlabel("Local clustering coefficient")
    ax.set_ylabel("Density")
    ax.set_xlim(0, 1)
    ax.legend()

    fig.tight_layout()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------------------
# 3. Boucle principale
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--network-list",
        default="network_to_handle.txt",
        help="Fichier listant les ego_id a filtrer (un par ligne). Optionnel : "
             "si absent, tous les ego trouves sous --data-dir sont traites.",
    )
    parser.add_argument(
        "--data-dir",
        default="out",
        help="Repertoire racine contenant les sous-dossiers <cluster>_cluster/out_<ego_id>/.",
    )
    parser.add_argument(
        "--out-dir",
        default="results",
        help="Repertoire racine de sortie ; les figures vont dans <out-dir>/<cluster>/<ego_id>/.",
    )
    args = parser.parse_args()

    data_dir = Path(args.data_dir)
    out_dir = Path(args.out_dir)

    ego_dirs = find_ego_dirs(data_dir)
    print(f"{len(ego_dirs)} ego(s) trouve(s) sous {data_dir}.")

    allowed_ids = load_ego_ids(args.network_list)
    if allowed_ids is not None:
        ego_dirs = {k: v for k, v in ego_dirs.items() if k in allowed_ids}
        print(f"{len(ego_dirs)} ego(s) apres filtrage par {args.network_list}.")

    for ego_id, (cluster_name, ego_dir) in ego_dirs.items():
        if not (ego_dir / "gen_ftr1").exists():
            print(f"[SKIP] {ego_id} : pas de dossier gen_ftr1")
            continue

        try:
            clustering_dict = compute_clustering_per_ego(ego_id, ego_dir)
        except FileNotFoundError as e:
            print(f"[SKIP] {ego_id} : {e}")
            continue

        output_path_cdf = out_dir / cluster_name / ego_id / "clustering_cdf.png"
        plot_clustering_cdf_for_ego(ego_id, clustering_dict, output_path_cdf)
        print(f"[OK] {ego_id} -> {output_path_cdf}")

        output_path = out_dir / cluster_name / ego_id / "clustering.png"
        plot_clustering_for_ego(ego_id, clustering_dict, output_path)
        print(f"[OK] {ego_id} -> {output_path}")

        mae_dict = compute_mae_for_ego(clustering_dict)
        output_path_mae = out_dir / cluster_name / ego_id / "clustering_mae.png"
        plot_mae_bar_for_ego(ego_id, mae_dict, output_path_mae)
        print(f"[OK] {ego_id} -> {output_path_mae}")


if __name__ == "__main__":
    main()