#!/usr/bin/env python3
"""Workflow metro map -> docs/img/metro_map.{png,svg}. Stations mirror the processes in main.nf."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from metro import Metro  # noqa: E402

m = Metro({
    "main": ("#2470d8", "discovery set → biomarkers → assays"),
    "kmer": ("#7048e8", "k-mer features"),
    "gene": ("#0ca678", "gene features"),
    "ext":  ("#f2711c", "external hold-out (84 genomes)"),
    "ref":  ("#868e96", "published assays"),
})
YK, YM, YG, YE = 0.0, 1.3, 2.6, 3.9
YT = (YK + YE) / 2

m.input("in", 0.0, YT, "assemblies.tsv", "358 genomes, 23 taxa\nNCBI Datasets")
m.stop("qc", 2.7, YT, "QC & partition", "skani ANI · MLST\nclonal groups", fan_pad=1.0)
m.stop("kmat", 6.4, YK, "k-mer matrix", "FracMinHash 31-mers\n54,818 patterns")
m.stop("gmat", 6.4, YG, "Gene matrix", "MMseqs2 clusters\n4,020 patterns")
m.hub("ml", 8.8, (YK, YE), "Leakage-aware ML", "4 models × 3 CV schemes\nclonal + leave-taxon-out")
m.stop("rank", 11.2, YM, "Biomarker loci", "consensus SHAP rank\nmapped to EGD-e")
m.stop("design", 13.6, YM, "qPCR design", "MAFFT consensus\nprimer3 TaqMan")
m.input("refin", 13.6, YK, "reference_assays.tsv", "published hly · prfA", label="left")
m.hub("pcr", 16.0, (YK, YE), "In-silico PCR", "BLAST + primer3 Tm\nall 358 genomes")
m.hub("ev", 18.8, (YK, YE), "Evaluation", "discovery vs external\nsensitivity · FP")
m.output("out", 21.0, YM, "selected_assays.tsv", "+ tables & figures")

m.route("kmer", ["in", "qc", "kmat", "ml"], YK)
m.route("main", ["in", "qc", "ml", "rank", "design", "pcr", "ev", "out"], YM)
m.route("gene", ["in", "qc", "gmat", "ml"], YG)
m.route("ext", ["in", "qc", "ml", "pcr", "ev"], YE)
m.route("ref", ["refin", "pcr", "ev"], YK)

m.note(12.4, YE - 0.38, "held out: never used to train, rank or select", color="#c4520c")

m.phase(-1.3, 4.3, "1 · Genomes")
m.phase(4.3, 10.0, "2 · Features & ML")
m.phase(10.0, 14.8, "3 · Biomarker → assay")
m.phase(14.8, 22.4, "4 · In-silico validation")

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "img")
os.makedirs(out, exist_ok=True)
m.render(os.path.join(out, "metro_map"))
