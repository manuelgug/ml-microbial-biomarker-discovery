#!/usr/bin/env python3
"""Figures and summary table for the ML step (both feature types).

ml_performance.png   pooled out-of-fold metrics per CV scheme + external set, 4 models x 2 feature types
single_marker.png    the PCR analogue: top-1 feature of each ranking used alone on unseen taxa
shap_summary.png     XGBoost TreeSHAP for the top k-mer and gene patterns, labelled with reference loci
"""
import argparse, glob, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
sys.path.insert(0, os.path.dirname(__file__))
from plotstyle import (apply_style, MODEL_COLORS, MODEL_NAMES, SCHEME_NAMES, TARGET, INNOCUA, TEXT, TEXT2,
                       label_fmt)

KIND_MARK = {"kmer": "o", "gene": "s"}
SCHEMES = ["random", "clonal_group", "leave_taxon_out"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genomes", required=True)
    a = ap.parse_args()
    apply_style()
    cv = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(glob.glob("*_cv_metrics.tsv"))])
    ex = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(glob.glob("*_external_metrics.tsv"))])
    exm = ex[ex.held_out.isna()].assign(scheme="external")
    summ = pd.concat([cv, exm.drop(columns=["held_out", "n_positive"], errors="ignore")])
    cols = ["kind", "scheme", "model", "n", "n_target", "roc_auc", "pr_auc", "sensitivity", "specificity",
            "false_pos", "false_neg", "fp_listeria_nontarget"]
    summ[[c for c in cols if c in summ]].round(4).to_csv("ml_summary.tsv", sep="\t", index=False)

    # ---- performance
    xs = SCHEMES + ["external"]
    fig, axes = plt.subplots(1, 4, figsize=(15, 4.6), sharex=True)
    for ax, met, title in zip(axes, ["roc_auc", "pr_auc", "sensitivity", "specificity"],
                              ["ROC AUC", "PR AUC", "Sensitivity", "Specificity"]):
        for mi, (m, col) in enumerate(MODEL_COLORS.items()):
            for kind, mk in KIND_MARK.items():
                d = summ[(summ.model == m) & (summ.kind == kind)].set_index("scheme").reindex(xs)
                off = (mi - 1.5) * 0.12 + (0.03 if kind == "gene" else -0.03)
                ax.scatter(np.arange(len(xs)) + off, d[met], c=col, marker=mk, s=34, ec="white", lw=0.5, zorder=3)
        ax.set_title(title)
        ax.set_xticks(range(len(xs)), [SCHEME_NAMES[x] for x in xs], fontsize=8)
        ax.axvline(2.5, c="#dddddd", lw=1, zorder=0)
        lo = np.nanmin(summ[met].values)
        ax.set_ylim(min(0.9, lo - 0.02), 1.005)
    hs = [Line2D([], [], ls="", marker="o", c=c, label=MODEL_NAMES[m]) for m, c in MODEL_COLORS.items()]
    hs += [Line2D([], [], ls="", marker=mk, c="#777", label="k-mer features" if k == "kmer" else "gene features")
           for k, mk in KIND_MARK.items()]
    fig.legend(handles=hs, loc="lower center", ncol=6, bbox_to_anchor=(0.5, -0.07))
    fig.suptitle("Genome classification: L. monocytogenes vs. 22 non-target taxa (pooled out-of-fold predictions)",
                 x=0.01, ha="left", fontweight="bold", fontsize=11)
    fig.tight_layout()
    fig.savefig("ml_performance.png")

    # ---- single-marker transfer to unseen taxa (leave-taxon-out)
    sm = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(glob.glob("*_single_marker.tsv.gz"))])
    lto = sm[sm.scheme == "leave_taxon_out"]
    lto = lto.assign(method=lto.kind + ":" + lto.ranking)
    M = lto.groupby(["held_out", "method"]).pred.mean().unstack()
    meth = [f"{k}:{r}" for k in ("kmer", "gene") for r in ["rule_based"] + list(MODEL_COLORS)]
    M = M.reindex(columns=[m for m in meth if m in M.columns])
    g = pd.read_csv(a.genomes, sep="\t")
    order = sorted([x for x in M.index if x.startswith("Lm")]) + \
        [x for x in g.drop_duplicates("label").label if x in M.index]
    M = M.loc[order]
    # non-target taxa never called positive by any ranking are collapsed into one summary row
    zero = [h for h in M.index if not h.startswith("Lm") and np.nansum(M.loc[h].values) == 0]
    if zero:
        M = M.drop(index=zero)
        M.loc[f"{len(zero)} other taxa"] = 0.0
    n = lto.drop_duplicates(["held_out", "accession"]).groupby("held_out").size()
    if zero:
        n[f"{len(zero)} other taxa"] = int(n.reindex(zero).sum())
    fig, ax = plt.subplots(figsize=(9.5, 0.36 * len(M) + 2.2))
    for i, h in enumerate(M.index):
        is_t = h.startswith("Lm")
        for j, c in enumerate(M.columns):
            v = M.at[h, c]
            if np.isnan(v):
                continue
            good = v if is_t else 1 - v
            col = plt.get_cmap("Blues")(0.15 + 0.75 * v) if is_t else plt.get_cmap("Oranges")(0.1 + 0.8 * v if v > 0 else 0.0)
            ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fc=col if (is_t or v > 0) else "#f4f4f4", ec="white", lw=1.5))
            ax.text(j, i, f"{v * 100:.0f}", ha="center", va="center", fontsize=7.5,
                    color="white" if (v > 0.55) else TEXT)
    ax.set_xlim(-0.5, len(M.columns) - 0.5); ax.set_ylim(len(M) - 0.5, -0.5)
    ax.set_yticks(range(len(M)), [f"{label_fmt(h) if h.startswith('L_') else h} (n={n.get(h, 0)})" for h in M.index],
                  fontsize=8)
    ax.set_xticks(range(len(M.columns)), [("rule-based" if c.split(":")[1] == "rule_based" else
                                           MODEL_NAMES[c.split(":")[1]]) for c in M.columns], rotation=35, ha="right",
                  fontsize=8)
    ax.axvline(len([c for c in M.columns if c.startswith("kmer")]) - 0.5, c=TEXT, lw=1.2)
    nt = len([h for h in M.index if h.startswith("Lm")])
    ax.axhline(nt - 0.5, c=TEXT, lw=1.2)
    ax.text(len([c for c in M.columns if c.startswith("kmer")]) / 2 - 0.5, -1.0, "k-mer features", ha="center",
            fontweight="bold", fontsize=9)
    ax.text(len([c for c in M.columns if c.startswith("kmer")]) + len([c for c in M.columns if c.startswith("gene")]) / 2 - 0.5,
            -1.0, "gene features", ha="center", fontweight="bold", fontsize=9)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_title("Top-ranked single marker on a taxon the ranking never saw (% genomes called positive)\n"
                 "blue rows: unseen Lm lineage (want 100) · orange rows: unseen non-target species (want 0)\n"
                 "each held-out taxon is one leave-taxon-out fold; 'other taxa' = 0 % for every method",
                 fontsize=9.5, pad=30)
    fig.savefig("single_marker.png")

    # ---- SHAP summary (XGBoost TreeSHAP), both feature types
    rk = pd.read_csv("biomarker_ranking.tsv", sep="\t") if os.path.exists("biomarker_ranking.tsv") else pd.DataFrame()
    loc = rk.set_index("pattern").ref_locus.to_dict() if len(rk) else {}
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.6))
    for ax, kind in zip(axes, ("kmer", "gene")):
        f = f"{kind}_xgb_shap.npz"
        if not os.path.exists(f):
            continue
        d = np.load(f, allow_pickle=True)
        S, X, pats = d["shap"], d["X"], d["patterns"]
        k = min(12, S.shape[1])
        rng = np.random.default_rng(0)
        for i in range(k):
            y = k - 1 - i + rng.uniform(-0.28, 0.28, len(S))
            ax.scatter(S[:, i], y, c=np.where(X[:, i] > 0, TARGET, "#c4c4c4"), s=7, lw=0, alpha=0.8, rasterized=True)
        ax.set_yticks(range(k)[::-1], [f"{p} · {loc.get(p) if isinstance(loc.get(p), str) else 'unmapped'}"
                                       for p in pats[:k]], fontsize=7.8)
        ax.axvline(0, c="#999", lw=0.8)
        ax.set_xlabel("SHAP value (log-odds contribution towards L. monocytogenes)")
        ax.set_title(f"XGBoost · {'k-mer' if kind == 'kmer' else 'gene'} patterns")
    hs = [Line2D([], [], ls="", marker="o", c=TARGET, label="feature present"),
          Line2D([], [], ls="", marker="o", c="#c4c4c4", label="feature absent")]
    fig.legend(handles=hs, loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.04))
    fig.tight_layout()
    fig.savefig("shap_summary.png")


if __name__ == "__main__":
    main()
