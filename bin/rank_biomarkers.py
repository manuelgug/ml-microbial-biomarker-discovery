#!/usr/bin/env python3
"""Turn model importances into PCR-ready genomic loci.

1. Consensus ML score per pattern: mean over the 4 models of the percentile rank among
   target-associated features (0 if a model ignores the feature), plus clonal-group CV
   selection frequency as a stability measure.
2. Diagnostic filter: a PCR target must be PRESENT in the target (prevalence >= --min_target_prev)
   and absent from every non-target discovery genome (prevalence <= --max_nontarget_prev).
   Absence-type features help a classifier but cannot be amplified, so they are reported but not used.
3. Map to the reference genome (EGD-e): k-mer patterns via the reference sketch positions, gene
   patterns via the pan-genome CDS table. Hits are assigned to reference CDSs (PGAP GFF).
4. Loci (reference CDSs) are ranked gene-level-specific first, then by the ML-weighted number of
   PCR-compatible k-mers they contain; the top --n_loci at least --merge_bp apart are written out
   (reference CDS sequence) for primer/probe design.
"""
import argparse, os, re, sys
import numpy as np, pandas as pd
from Bio import SeqIO
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from plotstyle import apply_style, TARGET, INNOCUA, TEXT, TEXT2, MODEL_COLORS, MODEL_NAMES

MODELS = ["l1_logreg", "random_forest", "xgboost", "linear_svm"]


def consensus(imp, stab, pats):
    w = imp.pivot(index="pattern", columns="model", values="rank_pos")
    n = w.notna().sum()                       # features each model ranks
    pct = 1 - (w - 1) / n.clip(lower=1)
    pct = pct.fillna(0)[MODELS]
    out = pct.add_prefix("pct_")
    out["ml_score"] = pct.mean(1)
    out["n_models"] = (pct > 0).sum(1)
    for m in MODELS:
        out[f"rank_{m}"] = w[m]
    if len(stab):
        sf = stab.pivot(index="pattern", columns="model", values="selection_freq").reindex(columns=MODELS)
        out["stability"] = sf.reindex(out.index).fillna(0).mean(1)
    else:
        out["stability"] = 0.0
    return out.join(pats.set_index("pattern"), how="left").reset_index()


def parse_gff(path):
    rows = []
    for line in open(path):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "CDS":
            continue
        at = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        rows.append(dict(contig=f[0], start=int(f[3]), end=int(f[4]), strand=f[6],
                         locus_tag=at.get("locus_tag", ""), old_locus_tag=at.get("old_locus_tag", ""),
                         gene=at.get("gene", ""), product=at.get("product", "").replace("%2C", ",")))
    return pd.DataFrame(rows).drop_duplicates(["contig", "start", "end"]).reset_index(drop=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kmer_importance", required=True); ap.add_argument("--gene_importance", required=True)
    ap.add_argument("--kmer_stability", required=True); ap.add_argument("--gene_stability", required=True)
    ap.add_argument("--kmer_patterns", required=True); ap.add_argument("--gene_patterns", required=True)
    ap.add_argument("--kmer_members", required=True); ap.add_argument("--gene_members", required=True)
    ap.add_argument("--ref_sketch", required=True); ap.add_argument("--ref_gff", required=True)
    ap.add_argument("--ref_fna", required=True); ap.add_argument("--genes", required=True)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--min_target_prev", type=float, default=0.95)
    ap.add_argument("--max_nontarget_prev", type=float, default=0.0)
    ap.add_argument("--n_loci", type=int, default=10); ap.add_argument("--merge_bp", type=int, default=500)
    a = ap.parse_args()
    apply_style()

    tabs = []
    for kind in ("kmer", "gene"):
        imp = pd.read_csv(getattr(a, f"{kind}_importance"), sep="\t")
        stab = pd.read_csv(getattr(a, f"{kind}_stability"), sep="\t")
        pats = pd.read_csv(getattr(a, f"{kind}_patterns"), sep="\t")
        c = consensus(imp, stab, pats); c["kind"] = kind
        tabs.append(c)
    R = pd.concat(tabs, ignore_index=True)
    R["pcr_compatible"] = (R.direction == "target+") & (R.target_prev >= a.min_target_prev) & \
                          (R.nontarget_prev <= a.max_nontarget_prev)
    R = R.sort_values(["ml_score", "stability", "target_prev"], ascending=False).reset_index(drop=True)
    R["ml_rank"] = np.arange(1, len(R) + 1)

    # --- map patterns to reference coordinates
    cds = parse_gff(a.ref_gff)
    hits = []
    km = np.load(a.kmer_members); rs = np.load(a.ref_sketch)
    rpos = pd.DataFrame({"kmer": rs["kmer"], "contig": rs["contigs"][rs["contig"]], "pos": rs["pos"]})
    kp = pd.DataFrame({"kmer": km["member"], "pidx": km["pattern"]})
    kp["pattern"] = [f"KP{i:06d}" for i in kp.pidx]
    h = kp.merge(rpos, on="kmer")
    hits.append(pd.DataFrame(dict(pattern=h.pattern, contig=h.contig, start=h.pos + 1, end=h.pos + 31)))
    gm = np.load(a.gene_members, allow_pickle=True)
    gp = pd.DataFrame({"cluster": gm["member"].astype(str), "pattern": [f"GP{i:06d}" for i in gm["pattern"]]})
    genes = pd.read_csv(a.genes, sep="\t", usecols=["genome", "contig", "start", "end", "cluster"])
    genes = genes[genes.genome == a.reference]
    g = gp.merge(genes, on="cluster")
    hits.append(g[["pattern", "contig", "start", "end"]])
    H = pd.concat(hits, ignore_index=True)
    mid = (H.start + H.end) // 2
    # assign each hit to the reference CDS containing its midpoint
    H["cds"] = -1
    for ctg, idx in H.groupby("contig").groups.items():
        c = cds[cds.contig == ctg].sort_values("start")
        if c.empty:
            continue
        m = mid.loc[idx].values
        j = np.searchsorted(c.start.values, m, side="right") - 1
        ok = (j >= 0) & (m <= c.end.values[np.clip(j, 0, None)])
        H.loc[idx, "cds"] = np.where(ok, c.index.values[np.clip(j, 0, None)], -1)
    H = H.merge(R[["pattern", "kind", "ml_score", "stability", "pcr_compatible", "target_prev", "nontarget_prev"]],
                on="pattern")
    H.to_csv("pattern_reference_hits.tsv.gz", sep="\t", index=False)

    # pattern -> best locus label for the ranking table
    lab = cds.assign(label=np.where(cds.gene != "", cds.gene, cds.old_locus_tag.where(cds.old_locus_tag != "", cds.locus_tag)))
    first = H[H.cds >= 0].groupby("pattern").cds.agg(lambda s: s.value_counts().index[0])
    R["ref_locus"] = R.pattern.map(first).map(lab.label)
    R["ref_product"] = R.pattern.map(first).map(lab["product"])
    R["mapped_to_reference"] = R.pattern.isin(H.pattern)
    R.head(2000).to_csv("biomarker_ranking.tsv", sep="\t", index=False)

    # --- loci
    # Perfectly specific features collapse into ONE pattern (identical presence vectors), so the
    # pattern score cannot separate loci. Loci are ranked by
    #  1. gene-level specificity: the whole gene is absent from non-targets (gene pattern is
    #     PCR-compatible), so no homologous template exists to mis-prime on; allelic k-mer
    #     differences inside a shared core gene come second;
    #  2. ML-weighted count of PCR-compatible k-mers inside the CDS (each sampled k-mer stands for
    #     ~scaled bp of target-specific sequence, i.e. room for two primers and a probe).
    P = H[H.pcr_compatible & (H.cds >= 0)]
    Pk, Pg = P[P.kind == "kmer"], P[P.kind == "gene"]
    L = pd.DataFrame({"locus_score": Pk.groupby("cds").ml_score.sum().round(3),
                      "n_specific_kmers": Pk.groupby("cds").size(),
                      "best_kmer_score": Pk.groupby("cds").ml_score.max(),
                      "gene_score": Pg.groupby("cds").ml_score.max(),
                      "stability": P.groupby("cds").stability.max(),
                      "target_prev": P.groupby("cds").target_prev.min()})
    L["n_specific_kmers"] = L.n_specific_kmers.fillna(0).astype(int)
    L["locus_score"] = L.locus_score.fillna(0)
    L["gene_level_specific"] = L.gene_score.notna()
    L = L.join(cds).sort_values(["gene_level_specific", "locus_score", "stability"], ascending=False)
    L = L[(L.end - L.start + 1) >= 250]          # room for a 70-180 bp amplicon + flanks
    sel = []
    for i, r in L.iterrows():
        if any(r.contig == s.contig and abs(r.start - s.start) < a.merge_bp + (s.end - s.start) for s in sel):
            continue
        sel.append(r)
        if len(sel) >= a.n_loci:
            break
    S = pd.DataFrame(sel)
    S["locus_id"] = [f"L{i + 1:02d}_{(r.gene or r.old_locus_tag or r.locus_tag)}" for i, (_, r) in enumerate(S.iterrows())]
    S["locus_id"] = S.locus_id.str.replace(r"[^A-Za-z0-9_]", "", regex=True)
    L.reset_index(drop=True).to_csv("ranked_loci.tsv", sep="\t", index=False)
    cols = ["locus_id", "locus_score", "n_specific_kmers", "best_kmer_score", "gene_level_specific", "stability",
            "target_prev",
            "contig", "start", "end", "strand", "locus_tag", "old_locus_tag", "gene", "product"]
    S[cols].round(4).to_csv("candidate_loci.tsv", sep="\t", index=False)
    seqs = {r.id: r.seq for r in SeqIO.parse(a.ref_fna, "fasta")}
    with open("candidate_loci.fna", "w") as fh:
        for _, r in S.iterrows():
            s = seqs[r.contig][r.start - 1:r.end]
            fh.write(f">{r.locus_id}\n{s.reverse_complement() if r.strand == '-' else s}\n")
    print(f"{R.pcr_compatible.sum():,} PCR-compatible patterns; {len(L)} loci; {len(S)} selected", file=sys.stderr)
    print(S[cols[:6] + ["gene", "product"]].to_string(), file=sys.stderr)

    # --- figure: genome map of ML importance on EGD-e
    Hk = H[(H.kind == "kmer")].copy()
    contig_len = {k: len(v) for k, v in seqs.items()}
    main_ctg = max(contig_len, key=contig_len.get)
    Hk = Hk[Hk.contig == main_ctg]
    fig, ax = plt.subplots(figsize=(13, 4.4))
    bg = Hk[~Hk.pcr_compatible]; fg = Hk[Hk.pcr_compatible]
    ax.scatter(bg.start / 1e6, bg.ml_score, s=5, c="#c9c9c9", lw=0, rasterized=True,
               label="target-associated k-mer, fails diagnostic filter")
    ax.scatter(fg.start / 1e6, fg.ml_score, s=9, c=TARGET, lw=0, rasterized=True,
               label=f"PCR-compatible k-mer (≥ {a.min_target_prev:.0%} Lm, 0 % non-target)")
    last = -1.0
    for _, r in S[S.contig == main_ctg].sort_values("start").iterrows():
        x = (r.start + r.end) / 2e6
        ax.axvline(x, c=TARGET, lw=0.6, alpha=0.35, zorder=0)
        xt = max(x, last + 0.045); last = xt
        ax.text(xt, 1.03, r.locus_id.split("_", 1)[0] + " " + (r.gene if isinstance(r.gene, str) and r.gene else r.old_locus_tag),
                rotation=90, fontsize=7.2, ha="center", va="bottom", color=TEXT)
    for gname, lab_ in (("prfA", "prfA / hly"), ("inlA", "inlA"), ("iap", "iap")):
        c = cds[(cds.gene == gname) & (cds.contig == main_ctg)]
        if len(c):
            ax.plot((c.start.iloc[0]) / 1e6, -0.06, marker="^", c=INNOCUA, ms=6, clip_on=False)
            ax.text(c.start.iloc[0] / 1e6, -0.12, lab_, fontsize=7, ha="center", va="top", color=INNOCUA,
                    style="italic")
    ax.set_xlim(0, contig_len[main_ctg] / 1e6); ax.set_ylim(-0.02, 1.0)
    ax.set_xlabel("position on L. monocytogenes EGD-e chromosome (Mb)", labelpad=14)
    ax.set_ylabel("ML consensus score\n(mean percentile rank, 4 models)")
    ax.set_title("Where the models look: discriminative k-mers on the EGD-e chromosome  "
                 "(orange = classical Lm PCR targets)", pad=48)
    ax.legend(loc="upper left", bbox_to_anchor=(0, -0.2), ncol=2, markerscale=2.5)
    fig.savefig("genome_map.png")

    # --- figure: agreement of the 4 models on the top PCR-compatible patterns
    T = R[R.pcr_compatible].head(25)
    M = T[[f"pct_{m}" for m in MODELS]].values
    fig, ax = plt.subplots(figsize=(7.8, 8))
    im = ax.imshow(M, cmap="Blues", vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(4), [MODEL_NAMES[m] for m in MODELS], rotation=30, ha="right")
    ax.set_yticks(range(len(T)), [f"{p} · {l if isinstance(l, str) else 'unmapped'}" for p, l in zip(T.pattern, T.ref_locus)],
                  fontsize=7.5)
    for i, (_, r) in enumerate(T.iterrows()):
        ax.text(4.0, i, f"  stab {r.stability:.2f} · Lm {r.target_prev:.0%}", va="center", fontsize=7, color=TEXT2)
    ax.set_xlim(-0.5, 5.6)
    for sp in ax.spines.values():
        sp.set_visible(False)
    cb = fig.colorbar(im, ax=ax, shrink=0.4, pad=0.02); cb.set_label("percentile rank within model")
    ax.set_title("Top 25 PCR-compatible features: do the models agree?")
    fig.savefig("model_agreement.png")


if __name__ == "__main__":
    main()
