#!/usr/bin/env python3
"""In-silico inclusivity/exclusivity of the ML-derived assays and of published reference
assays, on the discovery genomes AND on the external genomes that neither the models nor the
marker ranking ever saw (held-out clones, unseen lineages III/IV, unseen species).

Positive call (default): convergent F/R product <= --max_amplicon bp, <= --max_mm mismatches
per primer, <= --max_3p_mm in the 3'-terminal 5 nt, probe site inside with <= --max_probe_mm.
"""
import argparse, os, sys
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
sys.path.insert(0, os.path.dirname(__file__))
from plotstyle import apply_style, TARGET, INNOCUA, AQUA, TEXT, TEXT2, label_fmt


def column_groups(g):
    """Evaluation columns: target sub-populations, then non-target groups, split by set."""
    lm = g.y == 1
    cols = []
    for ln in sorted(g[lm].lineage.unique()):
        for st in ("discovery", "external"):
            m = lm & (g.lineage == ln) & (g.set == st)
            if m.any():
                cols.append((f"Lm lin. {ln}\n{st[:4] if st == 'discovery' else 'ext'}.", m, 1))
    for lb in ["L_innocua", "L_marthii", "L_cossartiae"]:
        for st in ("discovery", "external"):
            m = (g.label == lb) & (g.set == st)
            if m.any():
                cols.append((f"{label_fmt(lb)}\n{st[:4] if st == 'discovery' else 'ext'}.", m, 0))
    other = (g.y == 0) & g.label.str.startswith("L_") & ~g.label.isin(["L_innocua", "L_marthii", "L_cossartiae"])
    cols.append(("other\nListeria", other, 0))
    cols.append(("food\nflora", (g.y == 0) & ~g.label.str.startswith("L_"), 0))
    return cols


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genomes", required=True); ap.add_argument("--assays", required=True)
    ap.add_argument("--products", required=True); ap.add_argument("--loci", required=True)
    ap.add_argument("--max_mm", type=int, default=2); ap.add_argument("--max_3p_mm", type=int, default=0)
    ap.add_argument("--max_probe_mm", type=int, default=2); ap.add_argument("--max_amplicon", type=int, default=500)
    a = ap.parse_args()
    apply_style()

    g = pd.read_csv(a.genomes, sep="\t")
    A = pd.read_csv(a.assays, sep="\t")
    A["source"] = A.get("source", pd.Series(index=A.index, dtype=str)).fillna("ML-ranked locus")
    loci = pd.read_csv(a.loci, sep="\t")
    P = pd.read_csv(a.products, sep="\t")
    ok = (P.F_mm <= a.max_mm) & (P.R_mm <= a.max_mm) & (P.F_3p_mm <= a.max_3p_mm) & (P.R_3p_mm <= a.max_3p_mm) \
         & (P.P_mm <= a.max_probe_mm) & (P.length <= a.max_amplicon)
    P["tot_mm"] = P.F_mm + P.R_mm + P.P_mm
    best = P[ok].sort_values("tot_mm").drop_duplicates(["assay_id", "genome"])
    calls = pd.DataFrame(0, index=A.assay_id, columns=g.accession)
    mm = pd.DataFrame(np.nan, index=A.assay_id, columns=g.accession)
    for _, r in best.iterrows():
        if r.genome in calls.columns:
            calls.at[r.assay_id, r.genome] = 1; mm.at[r.assay_id, r.genome] = r.tot_mm
    calls.to_csv("assay_calls.tsv", sep="\t")

    acc = g.accession.values
    sets = {"disc": g.set == "discovery", "ext": g.set == "external"}
    rows = []
    for _, r in A.iterrows():
        c = calls.loc[r.assay_id].reindex(acc).values
        m = mm.loc[r.assay_id].reindex(acc).values
        row = dict(assay_id=r.assay_id, marker_id=r.marker_id, source=r.source)
        for s, msk in sets.items():
            t = (g.y == 1) & msk; n = (g.y == 0) & msk
            row[f"incl_{s}"] = f"{int(c[t].sum())}/{int(t.sum())}"
            row[f"excl_{s}"] = f"{int((c[n] == 0).sum())}/{int(n.sum())}"
        t = (g.y == 1).values
        d = sets["disc"].values
        row["incl_disc_frac"] = round(c[t & d].mean(), 4)
        row["fp_disc"] = int(c[~t & d].sum())
        row["perfect_match_disc"] = round(np.mean(m[t & d] == 0), 4)
        row["incl_ext_frac"] = round(c[t & ~d].mean(), 4)
        row["fp_ext"] = int(c[~t & ~d].sum())
        row["inclusivity"] = round(c[t].mean(), 4)
        row["false_pos"] = int(c[~t].sum())
        row["fp_taxa"] = ",".join(sorted(g[(~t) & (c == 1)].label.unique()))
        row["perfect_match_targets"] = round(np.mean(m[t] == 0), 4)
        for k in ("F", "R", "P"):
            row[k] = r[k]
        for k in ("amplicon_len", "F_tm", "R_tm", "P_tm", "primer3_penalty", "FR_dimer_dg"):
            row[k] = r.get(k, np.nan)
        rows.append(row)
    E = pd.DataFrame(rows)
    E["is_ml"] = E.source == "ML-ranked locus"
    # selection uses DISCOVERY genomes only; the external set is reported, never used to choose
    E = E.sort_values(["fp_disc", "incl_disc_frac", "perfect_match_disc", "primer3_penalty"],
                      ascending=[True, False, False, True]).reset_index(drop=True)
    E["rank"] = np.arange(1, len(E) + 1)
    E["passes_discovery"] = (E.fp_disc == 0) & (E.incl_disc_frac == 1.0)
    E = E.merge(loci[["locus_id", "locus_score", "gene", "old_locus_tag", "product"]].rename(columns={"locus_id": "marker_id"}),
                on="marker_id", how="left")
    E.drop(columns="is_ml").to_csv("assay_performance.tsv", sep="\t", index=False)
    print(E[["rank", "assay_id", "source", "incl_disc", "incl_ext", "excl_disc", "excl_ext", "false_pos",
             "perfect_match_targets"]].to_string(), file=sys.stderr)
    E.drop_duplicates("marker_id").drop(columns="is_ml").to_csv("selected_assays.tsv", sep="\t", index=False)

    # one best assay per locus for the figure, references kept
    F = E.drop_duplicates("marker_id").reset_index(drop=True)
    cols = column_groups(g)
    M = np.array([[calls.loc[aid, acc[msk.values]].mean() for _, msk, _ in cols] for aid in F.assay_id])
    N = [int(msk.sum()) for _, msk, _ in cols]
    fig, ax = plt.subplots(figsize=(12.5, 0.4 * len(F) + 2.6))
    cmap = LinearSegmentedColormap.from_list("w2b", ["#ffffff", TARGET])
    # targets: blue = detected (good); non-targets: orange = detected (bad)
    for j, (_, _, is_t) in enumerate(cols):
        cm = cmap if is_t else LinearSegmentedColormap.from_list("w2o", ["#fde3d3", INNOCUA])
        col = M[:, [j]].astype(float)
        if not is_t:
            col = np.where(col > 0, np.maximum(col, 0.08), np.nan)   # any false positive stays visible
        ax.imshow(np.ma.masked_invalid(col), cmap=cm, vmin=0, vmax=1, aspect="auto",
                  extent=(j - 0.5, j + 0.5, len(F) - 0.5, -0.5))
        for i in range(len(F)):
            v = M[i, j]
            ax.text(j, i, f"{v * 100:.0f}" if v not in (0, 1) else ("100" if v == 1 else "0"), ha="center", va="center",
                    fontsize=7.5, color="white" if v > 0.6 else TEXT)
    ax.set_xlim(-0.5, len(cols) - 0.5); ax.set_ylim(len(F) - 0.5, -0.5)
    ax.set_xticks(range(len(cols)), [f"{c[0]}\n(n={n})" for c, n in zip(cols, N)], fontsize=7.5)
    ax.xaxis.tick_top()
    ylab = []
    for _, r in F.iterrows():
        nm = r.marker_id if r.source != "ML-ranked locus" else f"{r.marker_id}  ({r['product'][:38]})"
        ylab.append(nm)
    ax.set_yticks(range(len(F)), ylab, fontsize=7.8)
    for t, (_, r) in zip(ax.get_yticklabels(), F.iterrows()):
        if r.source != "ML-ranked locus":
            t.set_color(AQUA); t.set_fontweight("bold")
    ntgt = sum(1 for c in cols if c[2])
    ax.axvline(ntgt - 0.5, c=TEXT, lw=1.2)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_title("Predicted detection (% of genomes amplified in silico)  ·  blue = target, should be 100  ·  "
                 "orange = non-target, should be 0\nbest assay per locus, chosen on discovery genomes only; green = published reference assays",
                 fontsize=9.5, pad=62)
    fig.savefig("assay_performance.png")


if __name__ == "__main__":
    main()
