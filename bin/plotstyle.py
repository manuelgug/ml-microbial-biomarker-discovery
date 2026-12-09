"""Shared figure style: one palette for every figure in the pipeline.
Target = blue, its closest food-relevant neighbour (L. innocua) = orange, other Listeria = mid grey,
non-Listeria food flora = light grey. Models and CV schemes have their own fixed categorical slots."""
import matplotlib as mpl

TARGET, INNOCUA, OTHER_LIST, BACKGROUND = "#257de0", "#f47230", "#9c9c9c", "#d0d0d0"
AQUA, VIOLET, TEXT, TEXT2 = "#00b894", "#6a4ce2", "#191919", "#666666"
MODEL_COLORS = {"l1_logreg": TARGET, "random_forest": INNOCUA, "xgboost": AQUA, "linear_svm": VIOLET}
MODEL_NAMES = {"l1_logreg": "L1 logistic regression", "random_forest": "Random forest",
               "xgboost": "XGBoost", "linear_svm": "Linear SVM"}
SCHEME_NAMES = {"random": "Random\n5-fold", "clonal_group": "Clonal-\ngroup", "leave_taxon_out": "Leave-\ntaxon-out",
                "external": "External\nset"}
SET_COLORS = {"discovery": "#3d3d3d", "external": AQUA}


def apply_style():
    mpl.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 10.5,
        "axes.titleweight": "bold", "axes.titlelocation": "left", "axes.labelcolor": TEXT2,
        "axes.edgecolor": "#bbbbbb", "axes.spines.top": False, "axes.spines.right": False,
        "axes.grid": False, "xtick.color": TEXT2, "ytick.color": TEXT2, "legend.frameon": False,
        "figure.facecolor": "white", "savefig.bbox": "tight", "savefig.facecolor": "white", "savefig.dpi": 220,
    })


def label_fmt(label):
    """L_monocytogenes -> L. monocytogenes ; Bacillus_cereus -> B. cereus"""
    g, _, s = label.partition("_")
    return (f"{g[0]}. {s}" if len(g) > 1 else f"{g}. {s}") if s else label


def taxon_color(label, role=None):
    if role == "target" or label == "L_monocytogenes":
        return TARGET
    if label == "L_innocua":
        return INNOCUA
    return OTHER_LIST if (role == "near_neighbour" or str(label).startswith("L_")) else BACKGROUND
