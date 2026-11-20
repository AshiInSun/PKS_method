import json
import os
import sys
import numpy as np
import matplotlib.pyplot as plt
import matplotlib as mpl
import matplotlib.image as mpimg
from matplotlib.offsetbox import OffsetImage, AnnotationBbox, TextArea, VPacker

mpl.rcParams["figure.facecolor"] = "white"
mpl.rcParams["axes.facecolor"] = "white"
mpl.rcParams["savefig.facecolor"] = "white"

# -----------------------------
# SLICES
# -----------------------------
SLICE_4 = slice(3, 9)
SLICE_5 = slice(9, 30)

MODELS = ["gen_no_constraint", "gen_ftr1", "gen_jdm", "gen_f3ccr1"]
COLORS = {"gen_no_constraint": "#51ff3d", "gen_ftr1": "#E230E8", "gen_jdm":"#2587f7", "gen_f3ccr1": "#F72C25"}
LABELS = {"gen_ftr1": "T", "gen_no_constraint": "1K", "gen_jdm":"2K", "gen_f3ccr1": "3P"}

TILES_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "auto_analysis/graphlet_files")
IMAGE_CACHE = {}

def _format_order_magnitude(value):
    if value == 0:
        return "0"
    exponent = int(np.floor(np.log10(abs(value))))
    mantissa = value / (10 ** exponent)
    sign = "-" if value < 0 else ""
    return f"${sign}{mantissa:.0f}\\times10^{{{exponent}}}$"

def load_tile(graphlet_1indexed, zoom=0.03):
    if graphlet_1indexed not in IMAGE_CACHE:
        path = os.path.join(TILES_DIR, f"graphlet_{graphlet_1indexed:02d}.png")
        IMAGE_CACHE[graphlet_1indexed] = mpimg.imread(path)
    # resample=True force un rééchantillonnage de meilleure qualité lors de la
    # réduction (au lieu d'un sous-échantillonnage naïf qui peut faire
    # disparaître des traits fins, ex: une arête sur un petit graphlet).
    return OffsetImage(IMAGE_CACHE[graphlet_1indexed], zoom=zoom, resample=True)

def draw_internal_break(ax, bar, value):
    x0 = bar.get_x()
    x1 = x0 + bar.get_width()

    # positions des cassures
    ys = [19.2, 18.7, 18.2]

    for y in ys:
        ax.plot(
            [x0 + 0.15 * bar.get_width(), x1 - 0.15 * bar.get_width()],
            [y, y],
            color="white",
            linewidth=3,
            solid_capstyle="round",
            zorder=20,
        )

    ax.text(
        (x0 + x1) / 2,
        19.55,
        f"{value:.1f}",
        ha="center",
        va="center",
        fontsize=8,
        fontweight="bold",
        zorder=21,
    )

def set_graphlet_xticks(ax, graphlet_ids, zoom=0.03, start_number=None):
    """
    start_number : si fourni, un numéro est affiché sous chaque tuile,
    commençant à start_number et incrémenté de 1 par tuile (dans l'ordre
    de graphlet_ids). Ces numéros correspondent aux indices dans le
    vecteur de données original (ex: taille 4 -> 3, 4, 5... ; taille 5
    -> 9, 10, 11...), pas aux noms de fichiers des tuiles.

    Image et numéro sont empilés dans un VPacker (au lieu d'un décalage
    fixe en points), donc la position du numéro s'adapte automatiquement
    à la taille réelle de la tuile, quel que soit le zoom.
    """
    ax.set_xticks([])
    ax.set_xticklabels([])
    for x_pos, g_idx in enumerate(graphlet_ids):
        img_box = load_tile(g_idx, zoom=zoom)

        if start_number is not None:
            text_box = TextArea(str(start_number + x_pos), textprops=dict(ha="center", fontsize=12))
            packed = VPacker(children=[img_box, text_box], align="center", pad=0, sep=4)
        else:
            packed = img_box

        ab = AnnotationBbox(
            packed,
            xy=(x_pos, 0),
            xycoords=("data", "axes fraction"),
            xybox=(0, -25),
            boxcoords="offset points",
            box_alignment=(0.5, 1.0),
            frameon=False,
            annotation_clip=False,
        )
        ax.add_artist(ab)


# -----------------------------
# DATA LOADING
# -----------------------------
def load_json(path):
    with open(path) as f:
        return json.load(f)


def split_data(data):
    original = np.array(data["__original__"])
    randoms = np.array([v for k, v in data.items() if k != "__original__"])
    return original, randoms


def compute_zscores(original, randoms, sl):
    orig = original[sl]
    rand = randoms[:, sl]
    mean = rand.mean(axis=0)
    std = rand.std(axis=0) + 1e-9
    z = (orig - mean) / std
    z[orig == 0] = np.nan
    return z


# -----------------------------
# COLLECT Z-SCORES PAR CLUSTER + GLOBAL
# -----------------------------
def collect_zscores(results_dir, exclude_dirs=None, cluster_suffix="_cluster"):
    """
    Retourne :
      collected_global : { model: { "size4": [...], "size5": [...] } }
      collected_cluster: { cluster_name: { model: { "size4": [...], "size5": [...] } } }

    exclude_dirs : liste de chemins à ignorer lors du scan (typiquement out_dir,
    au cas où il se trouve sous results_dir et se ferait ramasser comme un
    faux cluster).
    cluster_suffix : si non-None, seuls les dossiers dont le nom se termine par
    ce suffixe (ex: "_cluster") sont traités comme des clusters ; tout autre
    dossier présent dans results_dir (logs, .snakemake, sorties d'un run
    précédent, etc.) est ignoré.
    """
    exclude_abs = {os.path.normpath(os.path.abspath(p)) for p in (exclude_dirs or [])}

    collected_global = {m: {"size4": [], "size5": []} for m in MODELS}
    collected_cluster = {}

    for cluster in sorted(os.listdir(results_dir)):
        cluster_path = os.path.join(results_dir, cluster)
        if not os.path.isdir(cluster_path):
            continue
        if os.path.normpath(os.path.abspath(cluster_path)) in exclude_abs:
            continue
        if cluster_suffix and not cluster.endswith(cluster_suffix):
            print(f"  (ignoré, ne ressemble pas à un cluster : {cluster})")
            continue

        collected_cluster[cluster] = {m: {"size4": [], "size5": []} for m in MODELS}

        for graph_id in sorted(os.listdir(cluster_path)):
            graph_path = os.path.join(cluster_path, graph_id)
            if not os.path.isdir(graph_path):
                continue

            paths = {}
            for model in MODELS:
                p = os.path.join(graph_path, model, "graphlet_counts.json")
                if os.path.exists(p):
                    paths[model] = p

            if len(paths) < len(MODELS):
                continue

            for model, p in paths.items():
                data = load_json(p)
                original, randoms = split_data(data)
                if randoms.shape[0] == 0:
                    continue

                z4 = compute_zscores(original, randoms, SLICE_4)
                z5 = compute_zscores(original, randoms, SLICE_5)
                collected_global[model]["size4"].append(z4)
                collected_global[model]["size5"].append(z5)
                collected_cluster[cluster][model]["size4"].append(z4)
                collected_cluster[cluster][model]["size5"].append(z5)

    return collected_global, collected_cluster


# -----------------------------
# AGGREGATE : mean ± std par graphlet
# -----------------------------
def aggregate(collected):
    agg = {}
    for model in MODELS:
        agg[model] = {}
        for size_key in ("size4", "size5"):
            vecs = np.array(collected[model][size_key], dtype=float)
            if vecs.shape[0] == 0:
                agg[model][size_key] = {
                    "mean": None, "std": None,
                    "median": None, "q25": None, "q75": None,
                    "n": 0,
                }
            else:
                abs_vecs = np.abs(vecs)
                agg[model][size_key] = {
                    "mean":   np.nanmean(vecs, axis=0),
                    "std":    np.nanstd(vecs, axis=0),
                    "median": np.nanmedian(abs_vecs, axis=0),
                    "q25":    np.nanpercentile(abs_vecs, 25, axis=0),
                    "q75":    np.nanpercentile(abs_vecs, 75, axis=0),
                    "n":      vecs.shape[0],
                }
    return agg


# -----------------------------
# COMPUTE PROXIMITY INDEX
# Scalaire = nanmean(|z-score|) sur tous les graphlets et tous les graphes
# -----------------------------
def compute_proximity_index(collected):
    """
    Pour un dict { model: { "size4": [...], "size5": [...] } },
    retourne { model: {"index": float, "std": float, "n": int} }
    """
    result = {}
    for model in MODELS:
        all_abs_z = []
        for size_key in ("size4", "size5"):
            vecs = np.array(collected[model][size_key], dtype=float)
            if vecs.shape[0] > 0:
                all_abs_z.append(np.abs(vecs))
        if not all_abs_z:
            result[model] = {"index": np.nan, "std": np.nan, "n": 0}
        else:
            combined = np.concatenate(all_abs_z, axis=1)  # (N_graphs, n_graphlets_total)
            per_graph = np.nanmean(combined, axis=1)       # (N_graphs,)
            result[model] = {
                "index": np.nanmean(per_graph),
                "std": np.nanstd(per_graph),
                "n": combined.shape[0],
            }
    return result

def _per_graph_median_abs_z(collected, model):
    """
    Construit, pour un modèle donné, un score scalaire par ego-network :
    la médiane de |z| sur l'ensemble des graphlets (tailles 4 et 5
    combinées) *pour ce graphe*. L'axe des graphes reste intact — c'est
    l'axe naturel des unités d'échantillonnage indépendantes, sur lequel
    on peut ensuite légitimement calculer une moyenne/médiane + IQR ou
    std comme mesure de dispersion.
    """
    all_abs_z = []
    for size_key in ("size4", "size5"):
        vecs = np.array(collected[model][size_key], dtype=float)
        if vecs.shape[0] > 0:
            all_abs_z.append(np.abs(vecs))
    if not all_abs_z:
        return None
    combined = np.concatenate(all_abs_z, axis=1)  # (n_graphs, n_graphlets_total)
    return np.nanmedian(combined, axis=1)          # (n_graphs,) — un score par graphe


def compute_median_proximity_index(collected):
    """
    P = mean_e( median_i(|z_i^(e)|) )

    Pour chaque ego-network e, on prend la médiane de |z| sur ses
    graphlets (tailles 4 et 5 combinées) : c'est le score de proximité de
    ce graphe. L'indice de proximité du modèle est la moyenne de ces
    scores sur les graphes, et std/q25/q75 sont calculés sur cette même
    distribution de scores par graphe — donc une vraie mesure de
    dispersion entre ego-networks, cohérente avec "n".
    """
    result = {}
    for model in MODELS:
        per_graph = _per_graph_median_abs_z(collected, model)
        n_graphs = len(collected[model]["size4"])
        if per_graph is None:
            result[model] = {"index": np.nan, "std": np.nan, "q25": np.nan, "q75": np.nan, "n": n_graphs}
        else:
            result[model] = {
                "index": np.nanmean(per_graph),
                "std": np.nanstd(per_graph),
                "q25": np.nanpercentile(per_graph, 25),
                "q75": np.nanpercentile(per_graph, 75),
                "n": per_graph.shape[0],
            }
    return result


def compute_median_of_median_proximity_index(collected):
    """
    P = median_e( median_i(|z_i^(e)|) )

    Même score par graphe que compute_median_proximity_index (médiane de
    |z| sur les graphlets, pour chaque ego-network), mais l'agrégation
    finale sur l'axe des graphes utilise la médiane plutôt que la
    moyenne — plus robuste si quelques graphes ont un score de proximité
    très élevé. std/q25/q75 restent calculés sur la distribution des
    scores par graphe.
    """
    result = {}
    for model in MODELS:
        per_graph = _per_graph_median_abs_z(collected, model)
        n_graphs = len(collected[model]["size4"])
        if per_graph is None:
            result[model] = {"index": np.nan, "std": np.nan, "q25": np.nan, "q75": np.nan, "n": n_graphs}
        else:
            result[model] = {
                "index": np.nanmedian(per_graph),
                "std": np.nanstd(per_graph),
                "q25": np.nanpercentile(per_graph, 25),
                "q75": np.nanpercentile(per_graph, 75),
                "n": per_graph.shape[0],
            }
    return result

# -----------------------------
# PLOT HELPERS
# -----------------------------
YMIN, YMAX = -20, 20
YMAX_ABS = 15


def _annotate_overflow(ax, x_pos, raw, ymin, ymax, color, rank=0, step=0.9):
    """rank : position du modèle parmi ceux qui dépassent sur ce graphlet, pour
    empiler les valeurs verticalement au lieu de les superposer."""
    if np.isnan(raw):
        return
    if raw > ymax:
        ax.text(x_pos, ymax + 0.4 + rank * step, _format_order_magnitude(raw), ha="center",
                va="bottom", fontsize=9, color=color, fontweight="bold", clip_on=False)
    elif raw < ymin:
        ax.text(x_pos, ymax + 0.4 + rank * step, _format_order_magnitude(raw), ha="center",
                va="bottom", fontsize=9, color=color, fontweight="bold", clip_on=False)


def _annotate_overflow_stacked(ax, per_model_values, ymin, ymax, colors):
    """
    per_model_values : { model: array de valeurs (une par graphlet affiché) }
    Pour chaque graphlet, empile les annotations des modèles qui dépassent
    ymax (ou passent sous ymin), triées par valeur croissante, pour
    qu'elles ne se superposent jamais.
    """
    if not per_model_values:
        return
    n = len(next(iter(per_model_values.values())))
    for j in range(n):
        over = [(model, v[j]) for model, v in per_model_values.items()
                if not np.isnan(v[j]) and v[j] > ymax]
        over.sort(key=lambda t: t[1])
        for rank, (model, raw) in enumerate(over):
            _annotate_overflow(ax, j, raw, ymin, ymax, colors[model], rank=rank)

        under = [(model, v[j]) for model, v in per_model_values.items()
                 if not np.isnan(v[j]) and v[j] < ymin]
        under.sort(key=lambda t: -t[1])
        for rank, (model, raw) in enumerate(under):
            _annotate_overflow(ax, j, raw, ymin, ymax, colors[model], rank=rank)


def _add_graphlet_ticks(ax, graphlet_ids, label):
    # Tuiles de taille 4 volontairement plus petites que celles de taille 5.
    zoom = 0.06 if label == "4" else 0.032
    # Numérotation = index dans le vecteur de données d'origine (SLICE_4
    # commence à 3, SLICE_5 commence à 9), pas le nom de fichier de la tuile.
    start_number = 3 if label == "4" else 9
    set_graphlet_xticks(ax, graphlet_ids, zoom=zoom, start_number=start_number)


# -----------------------------
# PLOT : line |z| par graphlet
# -----------------------------
def plot_mean_abszscore_line(agg, graphlet_ids, label, size_key, title_suffix=""):
    n = len(graphlet_ids)
    x = np.arange(n)

    fig, ax = plt.subplots(figsize=(14, 6))
    fig.subplots_adjust(bottom=0.22, top=0.82)

    per_model_abs_mean = {}

    for model in MODELS:
        d = agg[model][size_key]
        if d["mean"] is None:
            continue
        color = COLORS[model]
        lbl = f"{LABELS[model]} (n={d['n']})"

        abs_mean = np.abs(d["mean"])
        abs_mean_clamped = np.clip(abs_mean, 0, YMAX_ABS)

        valid = ~np.isnan(abs_mean)
        ax.plot(x[valid], abs_mean_clamped[valid], marker="o", linewidth=1.8,
                markersize=5, color=color, label=lbl)
        ax.fill_between(x[valid],
                        np.clip(abs_mean[valid] - d["std"][valid], 0, YMAX_ABS),
                        np.clip(abs_mean[valid] + d["std"][valid], 0, YMAX_ABS),
                        alpha=0.15, color=color)

        per_model_abs_mean[model] = abs_mean

    if not per_model_abs_mean:
        plt.close(fig)
        return None

    _annotate_overflow_stacked(ax, per_model_abs_mean, 0, YMAX_ABS, COLORS)

    ax.axhline(2, linestyle="--", color="gray", linewidth=0.8)
    ax.set_ylim(0, YMAX_ABS)
    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylabel("Mean |Z-score| (± std over graphs)", fontsize=12)
    ax.legend(fontsize=14)
    _add_graphlet_ticks(ax, graphlet_ids, label)

    return fig


def _plot_proximity_bar_chart(proximity_per_cluster, proximity_global, ylabel):
    """
    Factorisation commune à plot_median_proximity_index et
    plot_median_of_median_proximity_index (et réutilisable pour
    plot_proximity_index si besoin) : même mise en page, seul
    l'étiquette d'axe change. Pas de titre (retiré intentionnellement).
    y_local_max est la borne réellement utilisée par ax.set_ylim, gardée
    cohérente avec la position des annotations de dépassement (avant, ce
    n'était pas le cas : les annotations utilisaient YMAX_ABS=15 alors
    que l'axe s'arrêtait à 7, ce qui plaçait le texte hors cadre).
    """
    cluster_names = sorted(proximity_per_cluster.keys())
    x_labels = [c.removesuffix("_cluster").capitalize() for c in cluster_names] + ["GLOBAL"]
    x = np.arange(len(x_labels))

    n_models = len(MODELS)
    group_width = 0.8
    bar_width = group_width / n_models

    y_local_max = 7

    fig, ax = plt.subplots(figsize=(max(8, len(x_labels) * 1.2 + 2), 5))
    fig.subplots_adjust(bottom=0.15)

    for i, model in enumerate(MODELS):
        offset = (i - (n_models - 1) / 2) * bar_width
        color = COLORS[model]

        indices = []
        q25s = []
        q75s = []

        for cluster in cluster_names:
            d = proximity_per_cluster[cluster][model]
            indices.append(d["index"])
            q25s.append(d["q25"])
            q75s.append(d["q75"])

        d_global = proximity_global[model]
        indices.append(d_global["index"])
        q25s.append(d_global["q25"])
        q75s.append(d_global["q75"])

        indices = np.array(indices)
        q25s = np.array(q25s)
        q75s = np.array(q75s)

        # barres asymétriques [index - q25, q75 - index] ; clip à 0 au cas où
        # index tomberait hors de [q25, q75] (possible si l'indice est une
        # moyenne alors que q25/q75 sont pris sur la même courbe médiane).
        err_low = np.clip(indices - q25s, 0, None)
        err_high = np.clip(q75s - indices, 0, None)
        yerr = np.vstack([err_low, err_high])

        displayed = np.minimum(indices, y_local_max)

        bars = ax.bar(
            x + offset, displayed,
            width=bar_width * 0.95,
            color=color, alpha=0.6, label=LABELS[model]
        )

        for bar, true_val in zip(bars, indices):
            if true_val > y_local_max:
                txt = f"{true_val:.1e}" if true_val >= 1000 else f"{true_val:.1f}"
                ax.text(
                    bar.get_x() + bar.get_width() / 2,
                    y_local_max + 0.3, txt,
                    ha="center", va="bottom", fontsize=8, rotation=90, clip_on=False,
                )

        ax.errorbar(
            x + offset, indices,
            yerr=yerr,
            fmt="none", color="black", capsize=4, linewidth=1,
        )

    ax.set_xticks(x)
    ax.set_xticklabels(x_labels, rotation=30, ha="right", fontsize=9)
    ax.set_ylabel(ylabel)
    ax.axhline(2, linestyle="--", color="gray", linewidth=0.8)
    ax.set_ylim(0, y_local_max)
    ax.legend(fontsize=9)

    return fig


def plot_median_proximity_index(proximity_per_cluster, proximity_global):
    return _plot_proximity_bar_chart(
        proximity_per_cluster, proximity_global,
        ylabel="Proximity Index"
    )


def plot_median_of_median_proximity_index(proximity_per_cluster, proximity_global):
    return _plot_proximity_bar_chart(
        proximity_per_cluster, proximity_global,
        ylabel="Proximity Index"
    )

# -----------------------------
# PLOT : indice de proximité par cluster + global
# -----------------------------
def plot_proximity_index(proximity_per_cluster, proximity_global):
    """
    proximity_per_cluster : { cluster_name: { model: {index, std, n} } }
    proximity_global      : { model: {index, std, n} }
    """
    cluster_names = sorted(proximity_per_cluster.keys())
    x_labels = [c.removesuffix("_cluster").capitalize() for c in cluster_names] + ["GLOBAL"]
    x = np.arange(len(x_labels))

    n_models = len(MODELS)

    # largeur totale occupée par les barres d'un cluster
    group_width = 0.8
    bar_width = group_width / n_models

    fig, ax = plt.subplots(
        figsize=(max(8, len(x_labels) * 1.2 + 2), 5)
    )
    fig.subplots_adjust(bottom=0.15)

    for i, model in enumerate(MODELS):

        # centre les barres autour de x
        offset = (i - (n_models - 1) / 2) * bar_width

        color = COLORS[model]

        indices = []
        stds = []

        for cluster in cluster_names:
            d = proximity_per_cluster[cluster][model]
            indices.append(d["index"])
            stds.append(d["std"])

        d_global = proximity_global[model]
        indices.append(d_global["index"])
        stds.append(d_global["std"])

        indices = np.array(indices)
        stds = np.array(stds)

        displayed = np.minimum(indices, YMAX_ABS)

        bars = ax.bar(
            x + offset,
            displayed,
            width=bar_width * 0.95,  # quasi collées
            color=color,
            alpha=0.6,
            label=LABELS[model]
        )

        for bar, true_val in zip(bars, indices):

            if true_val > YMAX_ABS:

                txt = _format_order_magnitude(true_val)

                ax.text(
                    bar.get_x() + bar.get_width() / 2,
                    YMAX_ABS + 0.3,
                    txt,
                    ha="center",
                    va="bottom",
                    fontsize=8,
                    rotation=90,
                    clip_on=False,
                )

        ax.errorbar(
            x + offset,
            indices,
            yerr=stds,
            fmt="none",
            color="black",
            capsize=4,
            linewidth=1,
        )

    ax.set_xticks(x)
    ax.set_xticklabels(
        x_labels,
        rotation=30,
        ha="right",
        fontsize=9
    )

    ax.set_ylabel("Proximity Index")

    ax.axhline(
        2,
        linestyle="--",
        color="gray",
        linewidth=0.8
    )

    ax.set_ylim(0, YMAX_ABS)

    ax.legend(fontsize=9)

    return fig

def plot_median_abszscore_line(agg, graphlet_ids, label, size_key, title_suffix=""):
    n = len(graphlet_ids)
    x = np.arange(n)

    fig, ax = plt.subplots(figsize=(14, 6))
    fig.subplots_adjust(bottom=0.22, top=0.82)

    per_model_abs_median = {}

    for model in MODELS:
        d = agg[model][size_key]
        if d["median"] is None:
            continue
        color = COLORS[model]
        lbl = f"{LABELS[model]} (n={d['n']})"

        abs_median = np.abs(d["median"])
        abs_median_clamped = np.clip(abs_median, 0, YMAX_ABS)

        valid = ~np.isnan(abs_median)
        ax.plot(x[valid], abs_median_clamped[valid], marker="o", linewidth=1.8,
                markersize=5, color=color, label=lbl)
        ax.fill_between(x[valid],
                        np.clip(d["q25"][valid], 0, YMAX_ABS),
                        np.clip(d["q75"][valid], 0, YMAX_ABS),
                        alpha=0.15, color=color)

        per_model_abs_median[model] = abs_median

    if not per_model_abs_median:
        plt.close(fig)
        return None

    _annotate_overflow_stacked(ax, per_model_abs_median, 0, YMAX_ABS, COLORS)

    ax.axhline(2, linestyle="--", color="gray", linewidth=0.8)
    ax.set_ylim(0, YMAX_ABS)
    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylabel("Median |Z-score| (IQR over graphs)", fontsize=12)
    ax.legend(fontsize=14)
    _add_graphlet_ticks(ax, graphlet_ids, label)

    return fig


def save_line_figures(agg, out_dir, ids_4, ids_5, title_suffix="", prefix=""):
    """Sauve les 4 figures (mean/median × size4/size5) pour un agg donné
    (global ou un cluster). prefix est préfixé au nom de fichier (ex: "stars_")
    pour éviter les collisions quand tout va dans le même dossier."""
    os.makedirs(out_dir, exist_ok=True)
    for label, size_key, gids in [("4", "size4", ids_4), ("5", "size5", ids_5)]:
        out = os.path.join(out_dir, f"{prefix}mean_abszscore_line_size{label}.png")
        fig = plot_mean_abszscore_line(agg, gids, label, size_key, title_suffix=title_suffix)
        if fig is None:
            print(f"Skipped (no data): {out}")
            continue
        fig.savefig(out, dpi=150, bbox_inches="tight", facecolor="white")
        plt.close(fig)
        print(f"Saved: {out}")

    for label, size_key, gids in [("4", "size4", ids_4), ("5", "size5", ids_5)]:
        out = os.path.join(out_dir, f"{prefix}median_abszscore_line_size{label}.png")
        fig = plot_median_abszscore_line(agg, gids, label, size_key, title_suffix=title_suffix)
        if fig is None:
            print(f"Skipped (no data): {out}")
            continue
        fig.savefig(out, dpi=150, bbox_inches="tight", facecolor="white")
        plt.close(fig)
        print(f"Saved: {out}")


# -----------------------------
# MAIN
# -----------------------------
def main(results_dir, out_dir=None):
    if out_dir is None:
        out_dir = results_dir

    print("Collecting z-scores...")
    collected_global, collected_cluster = collect_zscores(results_dir, exclude_dirs=[out_dir])

    os.makedirs(out_dir, exist_ok=True)

    for model in MODELS:
        for size_key in ("size4", "size5"):
            n = len(collected_global[model][size_key])
            print(f"  {model} / {size_key} : {n} graphes (global)")

    print("Aggregating...")
    agg_global = aggregate(collected_global)

    ids_4 = list(range(4, 10))
    ids_5 = list(range(10, 31))

    # --- Plots line |z| (global) ---
    save_line_figures(agg_global, out_dir, ids_4, ids_5)

    # --- Plots line |z| (par cluster) ---
    print("Aggregating per cluster...")
    for cluster, cdata in collected_cluster.items():
        agg_cluster = aggregate(cdata)
        save_line_figures(agg_cluster, out_dir, ids_4, ids_5,
                           title_suffix=f" — {cluster}", prefix=f"{cluster}_")

    # --- Indice de proximité : mean of median |z| ---
    print("Computing median proximity indices (mean of median)...")
    proximity_global = compute_median_proximity_index(collected_global)
    proximity_per_cluster = {}
    for cluster, cdata in collected_cluster.items():
        proximity_per_cluster[cluster] = compute_median_proximity_index(cdata)
        for model in MODELS:
            d = proximity_per_cluster[cluster][model]
            print(f"  {cluster} / {model} : index={d['index']:.3f} [{d['q25']:.3f}, {d['q75']:.3f}] (n={d['n']})")

    for model in MODELS:
        d = proximity_global[model]
        print(f"  GLOBAL / {model} : index={d['index']:.3f} [{d['q25']:.3f}, {d['q75']:.3f}] (n={d['n']})")

    out = os.path.join(out_dir, "proximity_median_index_per_cluster.png")
    fig = plot_median_proximity_index(proximity_per_cluster, proximity_global)
    fig.savefig(out, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved: {out}")

    # --- Indice de proximité : median of median |z| ---
    print("Computing median-of-median proximity indices...")
    proximity_global_mom = compute_median_of_median_proximity_index(collected_global)
    proximity_per_cluster_mom = {}
    for cluster, cdata in collected_cluster.items():
        proximity_per_cluster_mom[cluster] = compute_median_of_median_proximity_index(cdata)
        for model in MODELS:
            d = proximity_per_cluster_mom[cluster][model]
            print(f"  {cluster} / {model} : index={d['index']:.3f} [{d['q25']:.3f}, {d['q75']:.3f}] (n={d['n']})")

    for model in MODELS:
        d = proximity_global_mom[model]
        print(f"  GLOBAL / {model} : index={d['index']:.3f} [{d['q25']:.3f}, {d['q75']:.3f}] (n={d['n']})")

    out = os.path.join(out_dir, "proximity_median_of_median_index_per_cluster.png")
    fig = plot_median_of_median_proximity_index(proximity_per_cluster_mom, proximity_global_mom)
    fig.savefig(out, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved: {out}")

    print("Computing proximity indices...")
    proximity_global = compute_proximity_index(collected_global)
    proximity_per_cluster = {}
    for cluster, cdata in collected_cluster.items():
        proximity_per_cluster[cluster] = compute_proximity_index(cdata)
        for model in MODELS:
            d = proximity_per_cluster[cluster][model]
            print(f"  {cluster} / {model} : index={d['index']:.3f} ± {d['std']:.3f} (n={d['n']})")

    for model in MODELS:
        d = proximity_global[model]
        print(f"  GLOBAL / {model} : index={d['index']:.3f} ± {d['std']:.3f} (n={d['n']})")

    out = os.path.join(out_dir, "proximity_index_per_cluster.png")
    fig = plot_proximity_index(proximity_per_cluster, proximity_global)
    fig.savefig(out, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved: {out}")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python compare_models.py results_dir [out_dir]")
        sys.exit(1)
    results_dir = sys.argv[1]
    out_dir = sys.argv[2] if len(sys.argv) > 2 else None
    main(results_dir, out_dir)