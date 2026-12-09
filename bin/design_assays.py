#!/usr/bin/env python3
"""Align one marker across its target genomes, build a masked consensus and design
TaqMan-style hydrolysis-probe assays with Primer3.

Consensus: a column keeps its base only if >= --cons_threshold of the (non-gap)
target sequences agree and gaps are rare; otherwise it becomes 'N'. Primer3 is
forbidden to place any oligo over an N, so every designed primer/probe sits on a
region that is invariant across the target diversity sampled.
"""
import argparse, collections, subprocess, sys, random
import pandas as pd, primer3
from Bio import SeqIO

ASSAY_COLS = ["assay_id", "marker_id", "F", "R", "P", "F_tm", "R_tm", "P_tm", "F_gc", "R_gc", "P_gc",
              "amplicon_len", "amplicon_start", "design_consensus", "primer3_penalty", "amplicon",
              "F_hairpin_dg", "F_selfdimer_dg", "R_hairpin_dg", "R_selfdimer_dg", "P_hairpin_dg", "P_selfdimer_dg",
              "FR_dimer_dg", "FP_dimer_dg", "RP_dimer_dg", "design_scope"]
THERMO = dict(mv_conc=50, dv_conc=3.0, dntp_conc=0.8, dna_conc=250)


def rc(s):
    return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def consensus(aln, thr, max_gap):
    """Masked consensus. Leading/trailing gaps (genes truncated at contig edges in draft
    assemblies) are treated as missing data; internal gaps count as variation."""
    n = len(aln); L = len(aln[0])
    span = []
    for s in aln:
        st = len(s) - len(s.lstrip("-")); en = len(s.rstrip("-"))
        span.append((st, en))
    cons, cols = [], []
    for i in range(L):
        col = [s[i] for s, (st, en) in zip(aln, span) if st <= i < en]
        if not col:
            continue
        m = len(col)
        gaps = col.count("-") / m
        if gaps > 0.5:
            continue  # insertion present in a minority of sequences -> drop column
        cnt = collections.Counter(c for c in col if c in "ACGT")
        base, k = cnt.most_common(1)[0] if cnt else ("N", 0)
        frac = k / m
        cols.append(frac)
        cons.append(base if (frac >= thr and gaps <= max_gap) else "N")
    return "".join(cons), cols


def thermo(f, r, p):
    t = {}
    for name, s in (("F", f), ("R", r), ("P", p)):
        t[f"{name}_hairpin_dg"] = primer3.calc_hairpin(s, **THERMO).dg / 1000
        t[f"{name}_selfdimer_dg"] = primer3.calc_homodimer(s, **THERMO).dg / 1000
    t["FR_dimer_dg"] = primer3.calc_heterodimer(f, r, **THERMO).dg / 1000
    t["FP_dimer_dg"] = primer3.calc_heterodimer(f, p, **THERMO).dg / 1000
    t["RP_dimer_dg"] = primer3.calc_heterodimer(r, p, **THERMO).dg / 1000
    return t


def identity(x, y):
    pairs = [(i, j) for i, j in zip(x, y) if i != "-" and j != "-"]
    return sum(i == j for i, j in pairs) / max(len(pairs), 1)


def allele_groups(aln, min_id=0.95):
    """Greedy allele partition: medoid of the remaining sequences + everything within min_id."""
    left, groups = list(range(len(aln))), []
    while left:
        sub = left if len(left) <= 60 else left[:60]
        med = max(sub, key=lambda i: sum(identity(aln[i], aln[j]) for j in sub))
        grp = [j for j in left if identity(aln[med], aln[j]) >= min_id]
        groups.append(grp)
        left = [j for j in left if j not in grp]
    return groups


def design(cons, m, a, thr):
    glob = {
        "PRIMER_TASK": "generic", "PRIMER_PICK_LEFT_PRIMER": 1, "PRIMER_PICK_RIGHT_PRIMER": 1,
        "PRIMER_PICK_INTERNAL_OLIGO": 1, "PRIMER_NUM_RETURN": 40,
        "PRIMER_OPT_SIZE": 20, "PRIMER_MIN_SIZE": 18, "PRIMER_MAX_SIZE": 26,
        "PRIMER_OPT_TM": 60.0, "PRIMER_MIN_TM": 58.0, "PRIMER_MAX_TM": 62.5, "PRIMER_PAIR_MAX_DIFF_TM": 2.0,
        "PRIMER_MIN_GC": 35.0, "PRIMER_MAX_GC": 65.0, "PRIMER_MAX_POLY_X": 4, "PRIMER_MAX_END_GC": 3,
        "PRIMER_INTERNAL_OPT_TM": 68.0, "PRIMER_INTERNAL_MIN_TM": 66.0, "PRIMER_INTERNAL_MAX_TM": 72.0,
        "PRIMER_INTERNAL_OPT_SIZE": 24, "PRIMER_INTERNAL_MIN_SIZE": 18, "PRIMER_INTERNAL_MAX_SIZE": 30,
        "PRIMER_INTERNAL_MIN_GC": 30.0, "PRIMER_INTERNAL_MAX_GC": 65.0, "PRIMER_INTERNAL_MAX_POLY_X": 4,
        "PRIMER_PRODUCT_SIZE_RANGE": [[a.amplicon_min, a.amplicon_max]],
        "PRIMER_MAX_NS_ACCEPTED": 0, "PRIMER_INTERNAL_MAX_NS_ACCEPTED": 0,
        "PRIMER_SALT_MONOVALENT": 50.0, "PRIMER_SALT_DIVALENT": 3.0, "PRIMER_DNTP_CONC": 0.8,
        "PRIMER_DNA_CONC": 250.0, "PRIMER_INTERNAL_SALT_MONOVALENT": 50.0, "PRIMER_INTERNAL_SALT_DIVALENT": 3.0,
        "PRIMER_INTERNAL_DNTP_CONC": 0.8, "PRIMER_INTERNAL_DNA_CONC": 250.0,
    }
    res = primer3.design_primers({"SEQUENCE_ID": m, "SEQUENCE_TEMPLATE": cons}, glob)
    rows, used = [], []
    for i in range(res.get("PRIMER_PAIR_NUM_RETURNED", 0)):
        f, r = res[f"PRIMER_LEFT_{i}_SEQUENCE"], res[f"PRIMER_RIGHT_{i}_SEQUENCE"]
        p = res[f"PRIMER_INTERNAL_{i}_SEQUENCE"]
        tf, tr, tp = (res[f"PRIMER_{k}_{i}_TM"] for k in ("LEFT", "RIGHT", "INTERNAL"))
        if p[0] == "G":                       # 5'-G quenches FAM-type reporters
            p = rc(p)
            if p[0] == "G":
                continue
        if tp - max(tf, tr) < 6:              # probe must melt well above primers
            continue
        start = res[f"PRIMER_LEFT_{i}"][0]
        if any(abs(start - u) < 40 for u in used):   # keep designs in distinct regions
            continue
        used.append(start)
        size = res[f"PRIMER_PAIR_{i}_PRODUCT_SIZE"]
        row = dict(assay_id=f"{m}__A{len(rows) + 1}", marker_id=m, F=f, R=r, P=p,
                   F_tm=round(tf, 2), R_tm=round(tr, 2), P_tm=round(tp, 2),
                   F_gc=res[f"PRIMER_LEFT_{i}_GC_PERCENT"], R_gc=res[f"PRIMER_RIGHT_{i}_GC_PERCENT"],
                   P_gc=res[f"PRIMER_INTERNAL_{i}_GC_PERCENT"], amplicon_len=size,
                   amplicon_start=start, design_consensus=thr, primer3_penalty=round(res[f"PRIMER_PAIR_{i}_PENALTY"], 3),
                   amplicon=cons[start:start + size])
        row.update({k: round(v, 2) for k, v in thermo(f, r, p).items()})
        rows.append(row)
        if len(rows) >= a.n_assays:
            break
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", required=True); ap.add_argument("--marker_id", required=True)
    ap.add_argument("--cons_threshold", type=float, default=0.99)
    ap.add_argument("--max_gap", type=float, default=0.01)
    ap.add_argument("--max_seqs", type=int, default=200)
    ap.add_argument("--n_assays", type=int, default=2)
    ap.add_argument("--amplicon_min", type=int, default=70); ap.add_argument("--amplicon_max", type=int, default=180)
    ap.add_argument("--threads", type=int, default=2); ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()
    m = a.marker_id

    recs = list(SeqIO.parse(a.fasta, "fasta"))
    random.Random(a.seed).shuffle(recs)
    recs = recs[: a.max_seqs]
    SeqIO.write(recs, f"{m}.in.fna", "fasta")
    if len(recs) > 1:
        aln_txt = subprocess.run(["mafft", "--auto", "--thread", str(a.threads), "--quiet", f"{m}.in.fna"],
                                 check=True, capture_output=True, text=True).stdout
        open(f"{m}.aln.fna", "w").write(aln_txt)
        aln = [str(r.seq).upper() for r in SeqIO.parse(f"{m}.aln.fna", "fasta")]
    else:
        aln = [str(recs[0].seq).upper()]
        open(f"{m}.aln.fna", "w").write(f">{recs[0].id}\n{aln[0]}\n")
    cons, cols = consensus(aln, a.cons_threshold, a.max_gap)
    open(f"{m}.consensus.fna", "w").write(f">{m}\n{cons}\n")
    cons_frac = 1 - cons.count("N") / len(cons)
    longest = max((len(x) for x in cons.split("N")), default=0)
    pd.DataFrame([dict(marker_id=m, n_seqs_aligned=len(aln), consensus_len=len(cons),
                       conserved_fraction=round(cons_frac, 4), longest_invariant_block=longest,
                       mean_column_identity=round(sum(cols) / len(cols), 4))]
                 ).to_csv(f"{m}.conservation.tsv", sep="\t", index=False)

    rows = []
    for thr in [t for t in (a.cons_threshold, 0.95, 0.90, 0.85) if t <= a.cons_threshold]:
        tcons = consensus(aln, thr, max(a.max_gap, 1 - thr))[0]
        rows = design(tcons, m, a, thr)
        for r in rows:
            r["design_scope"] = f"all sequences ({len(aln)})"
        if rows:
            break
    if not rows and len(aln) > 1:
        # no single invariant design: split into allele groups and design per allele
        groups = [g for g in allele_groups(aln) if len(g) >= max(2, 0.1 * len(aln))]
        for k, grp in enumerate(groups[:3], 1):
            sub = [aln[i] for i in grp]
            for thr in (a.cons_threshold, 0.95):
                got = design(consensus(sub, thr, max(a.max_gap, 1 - thr))[0], f"{m}", a, thr)
                if got:
                    break
            for r in got[: max(1, a.n_assays - len(groups) + 1)]:
                r["assay_id"] = f"{m}__allele{k}_A{len([x for x in rows if f'allele{k}_' in x['assay_id']]) + 1}"
                r["design_scope"] = f"allele group {k} ({len(grp)}/{len(aln)})"
                rows.append(r)
    pd.DataFrame(rows, columns=ASSAY_COLS).to_csv(f"{m}.assays.tsv", sep="\t", index=False)
    print(f"{m}: {len(aln)} seqs, conserved {cons_frac:.2%}, {len(rows)} assays", file=sys.stderr)


if __name__ == "__main__":
    main()
