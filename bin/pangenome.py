#!/usr/bin/env python3
"""Build a protein-cluster pan-genome from NCBI PGAP annotations.

Every CDS (GFF3) is linked to its protein (protein.faa). Unique proteins are
clustered with MMseqs2 (default 80 % identity / 80 % coverage), giving a
genome x cluster copy-number table plus a per-cluster consensus annotation.

Outputs
  genes.tsv.gz      one row per CDS: genome, contig, start, end, strand, protein, cluster, gene, product
  clusters.tsv      cluster, n_genomes, gene, product, mean_len_nt
  presence.tsv.gz   long format genome, cluster, copies
"""
import argparse, collections, gzip, os, subprocess, sys
import pandas as pd
from Bio import SeqIO


def parse_gff(path, genome):
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "CDS":
                continue
            attr = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            pid = attr.get("protein_id")
            if not pid or attr.get("pseudo") == "true":
                continue
            rows.append((genome, f[0], int(f[3]), int(f[4]), f[6], pid,
                         attr.get("gene", ""), attr.get("product", "").replace("%2C", ",")))
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genomes", required=True, help="TSV with accession column (QC-passed)")
    ap.add_argument("--annot_dir", required=True, help="dir with <acc>.gff and <acc>.faa")
    ap.add_argument("--min_id", type=float, default=0.8)
    ap.add_argument("--min_cov", type=float, default=0.8)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()

    accs = pd.read_csv(a.genomes, sep="\t").accession.tolist()
    rows, seqs = [], {}
    for acc in accs:
        rows += parse_gff(os.path.join(a.annot_dir, f"{acc}.gff"), acc)
        for rec in SeqIO.parse(os.path.join(a.annot_dir, f"{acc}.faa"), "fasta"):
            seqs.setdefault(rec.id, str(rec.seq))
    genes = pd.DataFrame(rows, columns=["genome", "contig", "start", "end", "strand", "protein", "gene", "product"])
    genes = genes[genes.protein.isin(seqs)]
    print(f"{len(accs)} genomes, {len(genes)} CDS, {len(seqs)} unique proteins", file=sys.stderr)

    with open("proteins.faa", "w") as out:
        for pid in genes.protein.unique():
            out.write(f">{pid}\n{seqs[pid]}\n")
    subprocess.run(["mmseqs", "easy-cluster", "proteins.faa", "mmseqs", "mmseqs_tmp",
                    "--min-seq-id", str(a.min_id), "-c", str(a.min_cov), "--cov-mode", "0",
                    "--threads", str(a.threads), "-v", "1"], check=True)
    clu = pd.read_csv("mmseqs_cluster.tsv", sep="\t", header=None, names=["rep", "protein"])
    reps = sorted(clu.rep.unique())
    cid = {r: f"C{i:06d}" for i, r in enumerate(reps)}
    clu["cluster"] = clu.rep.map(cid)
    genes = genes.merge(clu[["protein", "cluster"]], on="protein")
    genes.to_csv("genes.tsv.gz", sep="\t", index=False)

    pres = genes.groupby(["genome", "cluster"]).size().rename("copies").reset_index()
    pres.to_csv("presence.tsv.gz", sep="\t", index=False)

    def mode(s):
        s = s[s != ""]
        return collections.Counter(s).most_common(1)[0][0] if len(s) else ""
    genes["len_nt"] = genes.end - genes.start + 1
    ann = genes.groupby("cluster").agg(n_genomes=("genome", "nunique"), gene=("gene", mode),
                                       product=("product", mode), mean_len_nt=("len_nt", "mean"))
    ann.mean_len_nt = ann.mean_len_nt.round(0).astype(int)
    ann.reset_index().to_csv("clusters.tsv", sep="\t", index=False)
    print(f"{len(ann)} clusters", file=sys.stderr)


if __name__ == "__main__":
    main()
