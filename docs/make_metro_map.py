#!/usr/bin/env python3
"""Draw the workflow as a metro map -> docs/img/metro_map.{png,svg}"""
import os
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

BLUE, ORANGE, AQUA, VIOLET, GREY, TEXT, TEXT2 = "#257de0", "#f47230", "#00b894", "#6a4ce2", "#9c9c9c", "#191919", "#666666"
LW = 7
Y_K, Y_MAIN, Y_G, Y_EXT = 1.75, 0.0, -1.35, -2.6

fig, ax = plt.subplots(figsize=(20, 6.8))
ax.set_xlim(-1.2, 18.2); ax.set_ylim(-4.5, 3.5); ax.axis("off")


def line(x0, x1, y, c, ls="-"):
    ax.plot([x0, x1], [y, y], c=c, lw=LW, solid_capstyle="round", ls=ls, zorder=1)


def station(x, y):
    ax.add_patch(plt.Circle((x, y), 0.13, fc="white", ec=TEXT, lw=2, zorder=3))


def pill(x, y0, y1, w=0.34):
    ax.add_patch(FancyBboxPatch((x - w / 2, y0 - w / 2), w, (y1 - y0) + w, boxstyle=f"round,pad=0,rounding_size={w/2}",
                                fc="white", ec=TEXT, lw=2, zorder=3))


def label(x, y, title, tool, where="above"):
    s = 1 if where == "above" else -1
    va = "bottom" if where == "above" else "top"
    ax.text(x, y + s * 0.72 if where == "above" else y - 0.32, title, ha="center", va=va, fontsize=10,
            fontweight="bold", color=TEXT, zorder=4)
    ax.text(x, y + 0.32 if where == "above" else y - 0.72, tool, ha="center", va=va, fontsize=8.3, color=TEXT2,
            style="italic", zorder=4)


X = dict(gen=0, qc=2.0, ml=8.0, rank=9.9, loci=11.7, design=13.5, pcr=15.3, ev=17.3)
line(X["qc"], X["ml"], Y_K, VIOLET)
line(X["gen"], X["ev"], Y_MAIN, BLUE)
line(X["qc"], X["ml"], Y_G, AQUA)
line(X["qc"], X["ev"], Y_EXT, ORANGE)

station(X["gen"], Y_MAIN); label(X["gen"], Y_MAIN, "Genome collection", "NCBI Datasets · 358 genomes")
pill(X["qc"], Y_EXT, Y_K); label(X["qc"], Y_EXT, "QC + partition", "skani ANI · clonal groups · lineages", "below")
pill(X["ml"], Y_G, Y_K); label(X["ml"], Y_K, "Leakage-aware ML", "4 models × 3 CV schemes")
for k, t, tool, w in [("rank", "Consensus ranking", "percentile rank · stability", "below"),
                      ("loci", "Map to loci", "EGD-e · PCR-compatible filter", "above"),
                      ("design", "qPCR design", "MAFFT consensus · primer3", "below")]:
    station(X[k], Y_MAIN); label(X[k], Y_MAIN, t, tool, w)
pill(X["pcr"], Y_EXT, Y_MAIN); label(X["pcr"], Y_MAIN, "In-silico PCR", "BLAST · NN Tm")
pill(X["ev"], Y_EXT, Y_MAIN); label(X["ev"], Y_MAIN, "Evaluation", "discovery vs. external")
for x, t, tool in [(3.9, "FracMinHash 31-mers", "1/100 of k-mer space"), (6.0, "Pattern collapse", "identical columns merged")]:
    station(x, Y_K); label(x, Y_K, t, tool)
for x, t, tool in [(3.9, "Pan-genome", "MMseqs2 on PGAP CDS"), (6.0, "Gene presence", "pattern collapse")]:
    station(x, Y_G); label(x, Y_G, t, tool, "below")
station(9.9, Y_EXT); label(9.9, Y_EXT, "External set — never seen by models or ranking",
                           "held-out clones · unseen lineages III/IV · unseen species", "below")

for x0, x1, name in [(-1.0, 2.9, "1 · Genomes & partition"), (3.1, 8.6, "2 · Features & ML"),
                     (9.0, 12.4, "3 · Biomarker → locus"), (12.7, 16.1, "4 · Assay design & in-silico PCR"),
                     (16.4, 18.0, "5 · Validation")]:
    ax.plot([x0, x1], [-3.85, -3.85], c="#cccccc", lw=1.2)
    ax.text((x0 + x1) / 2, -3.98, name, ha="center", va="top", fontsize=9, color=TEXT2, fontweight="bold")

for i, (c, t) in enumerate([(BLUE, "discovery path"), (VIOLET, "k-mer features"), (AQUA, "gene features"),
                            (ORANGE, "external validation")]):
    ax.plot([9.2 + i * 2.2, 9.6 + i * 2.2], [3.2, 3.2], c=c, lw=LW, solid_capstyle="round")
    ax.text(9.75 + i * 2.2, 3.2, t, va="center", fontsize=9, color=TEXT)

out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "img")
os.makedirs(out, exist_ok=True)
for ext in ("png", "svg"):
    fig.savefig(os.path.join(out, f"metro_map.{ext}"), dpi=200, bbox_inches="tight", facecolor="white")
