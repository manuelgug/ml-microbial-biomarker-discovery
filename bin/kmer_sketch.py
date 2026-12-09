#!/usr/bin/env python3
"""FracMinHash k-mer sketch of one genome (numpy, no external k-mer counter).

Every canonical k-mer (2-bit encoded, k <= 32) is hashed with splitmix64 and kept if
hash < 2^64 / scaled. This is an unbiased, deterministic 1/scaled subsample of the
k-mer space (same k-mer -> same decision in every genome), so presence/absence across
genomes stays comparable while the matrix shrinks ~scaled-fold. Positions are kept so
discriminative k-mers can later be mapped back to genomic loci.
Output: <acc>.sketch.npz with kmer (uint64), contig (int32), pos (int32, 0-based), contigs.
"""
import argparse, os
import numpy as np
from Bio import SeqIO

LUT = np.full(256, 4, dtype=np.uint8)
for i, c in enumerate(b"ACGT"):
    LUT[c] = i; LUT[c + 32] = i
M64 = np.uint64(0xFFFFFFFFFFFFFFFF)


def splitmix64(x):
    with np.errstate(over="ignore"):
        z = x + np.uint64(0x9E3779B97F4A7C15)
        z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
        return z ^ (z >> np.uint64(31))


def canonical_kmers(seq, k):
    c = LUT[np.frombuffer(seq.encode(), dtype=np.uint8)]
    n = len(c) - k + 1
    if n <= 0:
        return np.empty(0, np.uint64), np.empty(0, np.int64)
    bad = np.concatenate([[0], np.cumsum(c == 4)])
    ok = (bad[k:] - bad[:-k]) == 0
    cc = np.where(c == 4, 0, c).astype(np.uint64)
    f = np.zeros(n, np.uint64); r = np.zeros(n, np.uint64)
    for i in range(k):
        f = (f << np.uint64(2)) | cc[i:i + n]
        r = r | ((np.uint64(3) - cc[i:i + n]) << np.uint64(2 * i))
    if k < 32:
        mask = np.uint64((1 << (2 * k)) - 1); f &= mask; r &= mask
    can = np.minimum(f, r)
    pos = np.nonzero(ok)[0]
    return can[ok], pos


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", required=True); ap.add_argument("--k", type=int, default=31)
    ap.add_argument("--scaled", type=int, default=100)
    a = ap.parse_args()
    thr = np.uint64((2 ** 64 - 1) // a.scaled)
    acc = os.path.basename(a.fasta).replace(".fna", "")
    K, C, P, names = [], [], [], []
    for i, rec in enumerate(SeqIO.parse(a.fasta, "fasta")):
        names.append(rec.id)
        km, pos = canonical_kmers(str(rec.seq), a.k)
        keep = splitmix64(km) < thr
        K.append(km[keep]); P.append(pos[keep].astype(np.int32)); C.append(np.full(keep.sum(), i, np.int32))
    np.savez_compressed(f"{acc}.sketch.npz", kmer=np.concatenate(K), contig=np.concatenate(C),
                        pos=np.concatenate(P), contigs=np.array(names))


if __name__ == "__main__":
    main()
