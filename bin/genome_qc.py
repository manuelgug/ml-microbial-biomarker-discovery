#!/usr/bin/env python3
"""Species QC, phylogenetic grouping and leakage-aware partitioning of the genome set.

1. Species QC: a genome passes if its closest same-label genome is >= --min_ani ANI AND most
   of its 5 nearest neighbours (by ANI) carry its own label. (A median-ANI rule would wrongly
   drop whole L. monocytogenes lineages: lineage I vs II is only ~94-95 % ANI.)
2. Clonal groups: single-linkage clusters at ANI >= --clonal_ani (~ clonal complexes in
   L. monocytogenes). Near-identical genomes always share a group, so no CV fold can put
   a strain in training and its sibling in testing.
3. Target lineages: average-linkage clustering at --lineage_ani; clusters are named by
   the reference strain they contain (EGD-e = II, F2365 = I, HCC23 = III).
4. External validation set, never seen by the ML or by marker ranking:
   all genomes of --holdout_species (unseen near-neighbour species), every target genome
   outside lineages I/II (unseen lineages), and --holdout_frac of the clonal groups of the
   target and of L. innocua (unseen clones). Everything else is the discovery set.
"""
import argparse, json, os, sys
import numpy as np, pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial.distance import squareform
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from plotstyle import apply_style, label_fmt, taxon_color, SET_COLORS, TEXT2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--assemblies", required=True); ap.add_argument("--skani", required=True)
    ap.add_argument("--mlst", required=True)
    ap.add_argument("--min_ani", type=float, default=95.0)
    ap.add_argument("--clonal_ani", type=float, default=99.9)
    ap.add_argument("--lineage_ani", type=float, default=96.0)
    ap.add_argument("--lineage_refs", default='{"GCF_000008285.1":"I","GCF_000196035.1":"II","GCF_000021185.1":"III"}')
    ap.add_argument("--holdout_species", default="L_marthii,L_cossartiae")
    ap.add_argument("--holdout_frac", type=float, default=0.2)
    ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()
    apply_style()

    meta = pd.read_csv(a.assemblies, sep="\t")
    e = pd.read_csv(a.skani, sep="\t")
    acc = lambda p: os.path.basename(p).replace(".fna", "")
    e["q"] = e.Ref_file.map(acc); e["r"] = e.Query_file.map(acc)
    e = pd.concat([e[["q", "r", "ANI"]], e[["r", "q", "ANI"]].rename(columns={"r": "q", "q": "r"})])
    lab = meta.set_index("accession").label
    e["lq"] = e.q.map(lab); e["lr"] = e.r.map(lab)

    # 1. species QC
    e = e[e.q != e.r].reset_index(drop=True)
    same = e[e.lq == e.lr].groupby("q").ANI
    meta["median_ani_same_label"] = meta.accession.map(same.median()).round(2)
    meta["max_ani_same_label"] = meta.accession.map(same.max()).round(2)
    # k nearest neighbours, k = min(5, other genomes with the same label) so small species can pass
    k_nn = (meta.label.map(meta.label.value_counts()) - 1).clip(1, 5)
    e["rk"] = e.sort_values("ANI", ascending=False).groupby("q").cumcount() + 1
    e["k"] = e.q.map(dict(zip(meta.accession, k_nn)))
    top = e[e.rk <= e.k]
    meta["nn5_same_label"] = meta.accession.map((top.lq == top.lr).groupby(top.q).mean()).round(2)
    n_lab = meta.label.map(meta.label.value_counts())
    meta["qc_pass"] = ((meta.max_ani_same_label >= a.min_ani) & (meta.nn5_same_label > 0.5)) | (n_lab < 3)
    meta.to_csv("genome_qc.tsv", sep="\t", index=False)
    g = meta[meta.qc_pass].reset_index(drop=True)
    print(f"QC: {len(g)}/{len(meta)} genomes pass", file=sys.stderr)
    idx = {x: i for i, x in enumerate(g.accession)}
    ee = e[e.q.isin(idx) & e.r.isin(idx)]

    # 2. clonal groups (single linkage = connected components of the >= clonal_ani graph)
    hi = ee[ee.ANI >= a.clonal_ani]
    adj = coo_matrix((np.ones(len(hi)), (hi.q.map(idx), hi.r.map(idx))), shape=(len(g), len(g)))
    _, comp = connected_components(adj, directed=False)
    g["clonal_group"] = [f"CG{c:03d}" for c in pd.factorize(comp)[0]]

    # 3. target lineages
    refs = json.loads(a.lineage_refs)
    t = g[g.role == "target"].accession.tolist()
    ti = {x: i for i, x in enumerate(t)}
    D = np.full((len(t), len(t)), 100.0 - 80.0)   # pairs below skani floor -> 20 % distance
    sub = ee[ee.q.isin(ti) & ee.r.isin(ti)]
    D[sub.q.map(ti), sub.r.map(ti)] = 100.0 - sub.ANI
    np.fill_diagonal(D, 0); D = np.minimum(D, D.T)
    cl = fcluster(linkage(squareform(D, checks=False), "average"), t=100 - a.lineage_ani, criterion="distance")
    names = {}
    for accn, ln in refs.items():
        if accn in ti:
            names[cl[ti[accn]]] = ln
    other = iter(["IV", "V", "VI", "VII"])
    for c in pd.Series(cl).value_counts().index:
        names.setdefault(c, next(other))
    g["lineage"] = g.accession.map(dict(zip(t, [names[c] for c in cl]))).fillna("")

    mlst = pd.read_csv(a.mlst, sep="\t", dtype=str)
    g["ST"] = g.accession.map(mlst.set_index("accession").ST).where(g.role == "target", "")
    g["ST"] = g.ST.fillna("").replace("-", "novel")

    # 4. discovery / external partition
    rng = np.random.default_rng(a.seed)
    hold_sp = set(a.holdout_species.split(","))
    ext = g.label.isin(hold_sp) | ((g.role == "target") & ~g.lineage.isin(["I", "II"]))
    strata = [g.label.eq("L_innocua")] + [(g.role == "target") & (g.lineage == ln) for ln in ("I", "II")]
    for st in strata:
        pool = g[st & ~ext]
        cgs = sorted(pool.clonal_group.unique())
        n = int(round(a.holdout_frac * len(pool)))
        picked, size = [], 0
        for c in rng.permutation(cgs):           # whole clonal groups until ~holdout_frac of genomes
            if size >= n:
                break
            k = (pool.clonal_group == c).sum()
            if size + k <= 1.3 * n:
                picked.append(c); size += k
        ext |= st & g.clonal_group.isin(picked)
    g["set"] = np.where(ext, "external", "discovery")
    # CV group for leave-taxon-out: lineage for targets, species for non-targets
    g["taxon_group"] = np.where(g.role == "target", "Lm lineage " + g.lineage, g.label)
    g["y"] = (g.role == "target").astype(int)
    cols = ["accession", "label", "role", "y", "set", "lineage", "ST", "clonal_group", "taxon_group", "organism",
            "strain", "country", "isolation_source", "collection_date", "genome_size", "n_contigs",
            "median_ani_same_label"]
    g[cols].to_csv("genomes.tsv", sep="\t", index=False)
    s = g.groupby(["label", "set"]).size().unstack(fill_value=0)
    print(s.to_string(), file=sys.stderr)
    print(g[g.role == "target"].groupby(["lineage", "set"]).size().to_string(), file=sys.stderr)
    print(f"clonal groups: Lm {g[g.role=='target'].clonal_group.nunique()}, "
          f"Li {g[g.label=='L_innocua'].clonal_group.nunique()}", file=sys.stderr)

    # figure: dataset composition by taxon and partition + target lineage structure
    order = g.drop_duplicates("label").label.tolist()
    s = s.reindex(order).fillna(0)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(11, 6.2), gridspec_kw=dict(width_ratios=[2.2, 1], wspace=0.45))
    y = np.arange(len(order))[::-1]
    ax.barh(y, s.get("discovery", 0), color=[taxon_color(l) for l in order], height=0.72)
    ax.barh(y, s.get("external", 0), left=s.get("discovery", 0), color=[taxon_color(l) for l in order],
            height=0.72, hatch="////", edgecolor="white", lw=0)
    for yi, l in zip(y, order):
        tot = s.loc[l].sum()
        ax.text(tot + 1.5, yi, f"{int(tot)}", va="center", fontsize=8, color=TEXT2)
    ax.set_yticks(y, [label_fmt(l) for l in order], fontstyle="italic"); ax.set_xlabel("genomes")
    ax.set_title(f"{len(g)} QC-passed genomes · {g.label.nunique()} taxa")
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(fc="#888", label="discovery set (ML + marker ranking)"),
                       Patch(fc="#888", hatch="////", ec="white", label="external validation set")],
              loc="lower right")
    tg = g[g.role == "target"]
    lt = tg.groupby(["lineage", "set"]).size().unstack(fill_value=0)
    xl = np.arange(len(lt))
    bx.bar(xl, lt.get("discovery", 0), color=SET_COLORS["discovery"], width=0.65, label="discovery")
    bx.bar(xl, lt.get("external", 0), bottom=lt.get("discovery", 0), color=SET_COLORS["external"], width=0.65,
           label="external")
    bx.set_xticks(xl, [f"lineage {l}" for l in lt.index]); bx.set_ylabel("L. monocytogenes genomes")
    bx.set_title(f"Target diversity\n{tg.clonal_group.nunique()} clonal groups · {tg.ST.nunique()} STs")
    bx.legend(loc="upper left")
    fig.savefig("dataset_overview.png")


if __name__ == "__main__":
    main()
