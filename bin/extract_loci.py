#!/usr/bin/env python3
"""Collect every discovery-set target copy of each candidate locus (BLAST of the reference
CDS against all genomes; best hit per genome, >= --min_id identity, >= --min_cov query
coverage), in reference orientation -> <locus_id>.fna for consensus-based assay design."""
import argparse, subprocess
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq

ap = argparse.ArgumentParser()
ap.add_argument("--loci", required=True); ap.add_argument("--db", required=True)
ap.add_argument("--fasta", required=True); ap.add_argument("--genomes", required=True)
ap.add_argument("--min_id", type=float, default=85); ap.add_argument("--min_cov", type=float, default=80)
ap.add_argument("--threads", type=int, default=4)
a = ap.parse_args()

meta = pd.read_csv(a.genomes, sep="\t")
keep = set(meta[(meta.set == "discovery") & (meta.y == 1)].accession)
out = subprocess.run(["blastn", "-query", a.loci, "-db", a.db, "-outfmt",
                      "6 qseqid sseqid pident qstart qend sstart send qlen bitscore", "-perc_identity", str(a.min_id),
                      "-max_target_seqs", "100000", "-max_hsps", "1", "-num_threads", str(a.threads)],
                     check=True, capture_output=True, text=True).stdout
B = pd.DataFrame([l.split("\t") for l in out.strip().split("\n") if l],
                 columns=["q", "s", "pid", "qs", "qe", "ss", "se", "qlen", "bits"])
for c in ["pid", "qs", "qe", "ss", "se", "qlen", "bits"]:
    B[c] = pd.to_numeric(B[c])
B["s"] = B.s.str.replace("lcl|", "", regex=False)
B["genome"] = B.s.str.split("__").str[0]
B = B[B.genome.isin(keep) & ((B.qe - B.qs + 1) / B.qlen * 100 >= a.min_cov)]
B = B.sort_values("bits", ascending=False).drop_duplicates(["q", "genome"])
idx = SeqIO.index(a.fasta, "fasta")
for q, d in B.groupby("q"):
    with open(f"{q}.fna", "w") as fh:
        for _, r in d.iterrows():
            seq = idx[r.s].seq
            if r.ss <= r.se:
                sub = seq[r.ss - 1:r.se]
            else:
                sub = seq[r.se - 1:r.ss].reverse_complement()
            fh.write(f">{r.genome}\n{sub}\n")
print(B.groupby("q").genome.nunique().to_string())
