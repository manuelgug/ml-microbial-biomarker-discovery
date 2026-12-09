#!/usr/bin/env python3
"""Genome x feature presence/absence matrix, compressed into unique presence patterns.

--kind kmer : FracMinHash k-mer sketches (<acc>.sketch.npz) -> k-mer presence
--kind gene : pan-genome presence table (genome, cluster, copies) -> gene-cluster presence

Features are defined on the DISCOVERY genomes only. Features present in < --min_genomes or
absent from < --min_genomes discovery genomes carry no information and are dropped. Features
with an identical discovery presence vector are collapsed into one 'pattern' (as in bacterial
GWAS tools): models see one column per pattern, and every member k-mer / gene is kept for
mapping back to the genome. External genomes are scored per pattern as present when >= 50 %
of the pattern's members are present (no external information enters feature definition).
"""
import argparse, glob, os, sys
import numpy as np, pandas as pd
from scipy import sparse


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--kind", choices=["kmer", "gene"], required=True)
    ap.add_argument("--genomes", required=True)
    ap.add_argument("--presence", help="gene presence table (kind=gene)")
    ap.add_argument("--min_genomes", type=int, default=3)
    a = ap.parse_args()

    meta = pd.read_csv(a.genomes, sep="\t")
    accs = meta.accession.tolist(); ai = {x: i for i, x in enumerate(accs)}
    if a.kind == "kmer":
        rows, feats = [], []
        for acc in accs:
            k = np.unique(np.load(f"{acc}.sketch.npz")["kmer"])
            rows.append(np.full(len(k), ai[acc], np.int32)); feats.append(k)
        allk = np.concatenate(feats)
        uniq, col = np.unique(allk, return_inverse=True)
        names = uniq                                  # uint64 k-mer codes
        r = np.concatenate(rows)
    else:
        p = pd.read_csv(a.presence, sep="\t")
        p = p[p.genome.isin(ai)]
        names, col = np.unique(p.cluster.values, return_inverse=True)
        r = p.genome.map(ai).values
    X = sparse.csc_matrix((np.ones(len(r), np.uint8), (r, col)), shape=(len(accs), len(names)))
    X.data[:] = 1
    print(f"{a.kind}: {X.shape[1]:,} distinct features", file=sys.stderr)

    disc = (meta.set == "discovery").values
    Xd = X[disc]
    cnt = np.asarray(Xd.sum(0)).ravel()
    nd = disc.sum()
    keep = np.nonzero((cnt >= a.min_genomes) & (cnt <= nd - a.min_genomes))[0]
    Xd = Xd[:, keep].tocsc()
    print(f"{len(keep):,} informative on {nd} discovery genomes", file=sys.stderr)

    # collapse identical presence vectors: two random projections -> near-collision-free key
    rng = np.random.default_rng(0)
    w1, w2 = rng.random(nd), rng.random(nd)
    key = pd.DataFrame({"a": np.round(Xd.T @ w1, 9), "b": np.round(Xd.T @ w2, 9)})
    pat = key.groupby(["a", "b"], sort=False).ngroup().values
    npat = pat.max() + 1
    first = pd.Series(np.arange(len(pat))).groupby(pat).first().values
    Pd = Xd[:, first].toarray().astype(np.uint8)
    n_members = np.bincount(pat, minlength=npat)

    # external genomes: pattern present if >= 50 % of its members are present
    Xe = X[~disc][:, keep].tocsr().astype(np.float32)
    M = sparse.csr_matrix((np.ones(len(pat), np.float32), (np.arange(len(pat)), pat)), shape=(len(pat), npat))
    Pe = ((Xe @ M).toarray() / n_members >= 0.5).astype(np.uint8)
    P = np.zeros((len(accs), npat), np.uint8); P[disc] = Pd; P[~disc] = Pe

    y = meta.y.values
    pid = np.array([f"{a.kind[0].upper()}P{i:06d}" for i in range(npat)])
    td, nd_ = Pd[y[disc] == 1], Pd[y[disc] == 0]
    stats = pd.DataFrame({"pattern": pid, "n_members": n_members,
                          "target_prev": td.mean(0).round(4), "nontarget_prev": nd_.mean(0).round(4)})
    stats["direction"] = np.where(stats.target_prev > stats.nontarget_prev, "target+", "target-")
    stats.to_csv(f"{a.kind}_patterns.tsv", sep="\t", index=False)
    np.savez_compressed(f"{a.kind}_features.npz", X=P, genomes=np.array(accs), patterns=pid)
    members = names[keep]
    np.savez_compressed(f"{a.kind}_members.npz", member=members, pattern=pat.astype(np.int32))
    print(f"{npat:,} unique patterns ({(stats.direction=='target+').sum():,} target-associated)", file=sys.stderr)


if __name__ == "__main__":
    main()
