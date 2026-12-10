# ml-microbial-biomarker-discovery

[![CI](https://github.com/manuelgug/ml-microbial-biomarker-discovery/actions/workflows/ci.yml/badge.svg)](https://github.com/manuelgug/ml-microbial-biomarker-discovery/actions/workflows/ci.yml)
![Nextflow](https://img.shields.io/badge/nextflow-%E2%89%A525.04-23aa62)
![License](https://img.shields.io/badge/license-MIT-blue)

**Machine learning on 358 public genomes to find genomic regions that separate *Listeria monocytogenes* from its
closest relatives, and turn them into real-time PCR targets that still work on lineages and species the models
never saw.** One reproducible Nextflow workflow covers genome retrieval, species QC, phylogeny-aware data splits,
k-mer and gene presence/absence features, 4 classifiers × 3 cross-validation schemes, consensus biomarker ranking,
mapping to genomic loci, TaqMan primer/probe design and in-silico PCR on an untouched external genome set.

## The problem

*L. monocytogenes* (Lm) causes listeriosis, which has one of the highest case-fatality rates of any food-borne
infection. EU Regulation (EC) 2073/2005 sets Lm criteria for ready-to-eat foods, and food-plant environmental
monitoring runs on fast, specific PCR. The hard part is specificity: *L. innocua* lives in the same niches, is far
more common in food plants, and shares most of the Lm genome. *L. marthii* and *L. cossartiae* are even closer
relatives. Most commercial targets (*hly*, *prfA*, *iap*) come from the pre-genomic era.

Thousands of genomes now let a classifier find discriminating sequence. A classifier that is 99 % accurate is still
not a diagnostic target, though. Two questions matter for assay development:

1. **Does a discriminating feature still work on a lineage or species the model has never seen?** Closely related
   strains share nearly identical features, so a random train/test split leaks information and inflates accuracy.
2. **Can the feature be amplified?** A PCR target must be *present* in the target and *absent* (or divergent
   enough) in non-targets, and it needs room for two primers and a probe.

## Results at a glance

| | |
|---|---|
| **Genomes** | 358 QC-passed RefSeq genomes from 23 taxa: 160 Lm (lineages I/II/III, 61 STs, 51 clonal groups), 50 *L. innocua*, 13 other *Listeria* spp., 8 food-flora genera |
| **Partition** | 274 **discovery** genomes for ML and ranking. 84 **external** genomes the models never see: held-out Lm and *L. innocua* clonal groups, all lineage III, and all *L. marthii* / *L. cossartiae* (unseen species) |
| **Features** | 1.39 M FracMinHash 31-mers → 54,818 presence patterns; 63,430 MMseqs2 gene clusters → 4,020 patterns |
| **Classification** | Every model reaches ROC AUC 1.000 with random **and** clonal-group CV. Leave-taxon-out CV breaks 4 of 8 model × feature combinations (see below) |
| **Biomarkers** | 257 PCR-compatible patterns (≥ 95 % of Lm, 0 % of non-targets) → 1,279 reference loci, 72 of them gene-level specific → top 10 to assay design |
| **Assays** | 23 TaqMan designs on 9 loci; 20 pass the discovery screen. On the external set, 7 of those 20 cross-react with unseen species and most miss lineage III |
| **Best candidates** | **lmo0412** and **lmo0824** assays: **160/160** Lm (incl. 9/9 unseen lineage III) and **0/198** non-targets, versus *prfA* (159/160, 0 FP) and *hly* (160/160, but 5/50 *L. innocua*) |

![workflow](docs/img/metro_map.png)
*How to read it: left to right, coloured lines are data streams and white stations are pipeline steps (tool or key setting underneath). Tall stations are where streams merge or split; grey and green boxes are input and output files.*

## 1 · What the models learned, and where they fail

![ml performance](results/plot_ml/ml_performance.png)

*Pooled out-of-fold predictions on the 274 discovery genomes, plus final models on the 84 external genomes.*

* **Random and clonal-group CV cannot tell the models apart.** All 8 model × feature combinations score ROC AUC 1.000.
  For a species boundary this wide, grouping by clone does not change the answer. It only matters when a whole
  lineage or species is missing from training.
* **Leave-taxon-out CV holds out one Lm lineage or one non-target species per fold.** That is where models diverge:
  * k-mer **XGBoost** detects **0 %** of an unseen Lm lineage (AUC 0.62), and k-mer **linear SVM** detects 0.9 %
    even though its AUC is still 0.999. The ranking survives but the decision threshold does not transfer. This is
    the textbook failure that random CV hides.
  * **L1 logistic regression** picks a handful of features. On unseen species it calls 20 (k-mer) and 26 (gene)
    false positives, almost all *L. innocua* (20/40 and 24/40 when *L. innocua* is the held-out species).
  * **Random forest** is the most robust (k-mer: sensitivity 0.966, specificity 1.000; genes: 1.000 / 1.000).
* **The external set confirms it.** k-mer XGBoost misses all 9 lineage III genomes. Gene XGBoost and gene L1 call
  13/15 and 9/15 unseen *L. marthii* as Lm.

![single marker](results/plot_ml/single_marker.png)

**The PCR analogue.** A PCR assay is a one-feature classifier. In each leave-taxon-out fold the top-ranked feature of
each method was used *alone* on the held-out taxon. The classical comparative-genomics rule (max target prevalence
minus worst non-target) picks a k-mer that detects **0 %** of an unseen Lm lineage and **100 %** of *L. welshimeri*
when *L. welshimeri* is not in the screen. A marker is only as specific as the near-neighbour collection it was
screened against.

## 2 · From features to genomic loci

![genome map](results/rank_biomarkers/genome_map.png)

Each model ranks features differently (|coefficient| for the linear models, Gini importance for the random forest,
mean |SHAP| for XGBoost; see [`shap_summary.png`](results/plot_ml/shap_summary.png) and
[`model_agreement.png`](results/rank_biomarkers/model_agreement.png)). The consensus score is the mean percentile rank
over the 4 models. Two filters turn features into targets:

* **PCR-compatible:** the feature is present in ≥ 95 % of Lm and absent from every discovery non-target genome.
  *Absence* features (present in *L. innocua*, absent in Lm) help a classifier but cannot be amplified. 39 of the
  top-50 ML features pass.
* **Mapped to a locus:** k-mers map to EGD-e through their sketch positions and gene clusters through their
  annotation. The 2,430 perfectly specific sampled 31-mers (≈ 243 kb of Lm-specific sequence at 1/100 sampling)
  collapse into a single presence pattern. The 49 perfectly specific genes collapse into another.

Identical patterns all get the same score, so loci are ranked by **gene-level specificity first** (the whole gene is
absent from non-targets, so there is no homologous template to mis-prime on), then by the ML-weighted number of
specific k-mers they contain (room for three oligos). An earlier run that ranked SNP-rich core genes (*polC*, *valS*,
*fruA*) first gave assays whose primers fell in conserved stretches and cross-reacted. That is why gene-level
specificity now comes first.

## 3 · From loci to assays, judged on genomes nobody looked at

![assay performance](results/evaluate_assays/assay_performance.png)

*Best assay per locus, chosen on discovery genomes only. In-silico PCR: ≤ 2 mismatches per primer, none in the
3′-terminal 5 nt, probe ≤ 2 mismatches, amplicon ≤ 500 bp.*

* **Discovery-set screening is necessary but not sufficient.** 20 of 23 designs detect 116/116 Lm with 0/158 false
  positives on the discovery set. On the external set:
  * **lmo0017** (capsule biosynthesis CapA) amplifies 3/15 *L. marthii* and 11/15 *L. cossartiae*, the two species
    held out of discovery.
  * **lmo0333** (internalin) amplifies 1/10 held-out *L. innocua*.
  * Five loci detect **0/9 lineage III** genomes. They are specific to lineages I + II, the only lineages in
    discovery.
* **Held-out clones are easy.** Every selected assay except *inlB* detects 35/35 external lineage I/II genomes. Clonal hold-out
  alone would have overstated generalisation.
* **Published references, same genomes, same rules.** *prfA* (Rossmanith 2006) gives 159/160, 0 FP, and matches
  perfectly in only 86 % of discovery targets. *hly* (Rodríguez-Lázaro 2004) gives 160/160 but amplifies **5/50
  *L. innocua*** genomes that carry an *hly*-matching sequence.

### Candidate assays

| Assay | Locus (EGD-e) | Forward 5′→3′ | Reverse 5′→3′ | Probe 5′→3′ | bp | Lm detected | Non-targets |
|---|---|---|---|---|---|---|---|
| **L09_lmo0412__A2** | lmo0412, hypothetical protein | `GAAGCCTCAACTGAAGAACC` | `ACGAAATCAAGCGTTACTTCT` | `AGCAGAAACGACTTTTACAACAGATGATGA` | 161 | 160/160 | 0/198 |
| **L06_lmo0824__A1** | lmo0824, hypothetical protein | `TGTTGGGAGTAGAATGACGA` | `AGGCGCAATTAAATCCATCA` | `ACTTGTTTTCAGCCAAAGATTATCACTGGA` | 148 | 160/160 | 0/198 |
| REF_prfA | *prfA* | `GATACAGAAACATCGGTTGGC` | `GTGTAATCTTGATGCCATCAGG` | `CAGGATTAAAAGTTGACCGCA` | | 159/160 | 0/198 |
| REF_hly | *hly* | `CATGGCACCACCAGCATCT` | `ATCCGCGTGTTTCTTTTCGA` | `CGCCTGCAAGTCCTAAGACGCCA` | | 160/160 | 5/198 |

Primer Tm 59.7–60.3 °C, probe Tm 66.9 °C, F × R heterodimer ΔG ≥ −4.2 kcal/mol. Full table, all 25 assays:
[`assay_performance.tsv`](results/evaluate_assays/assay_performance.tsv). Per-genome calls:
[`assay_calls.tsv`](results/evaluate_assays/assay_calls.tsv).

## R&D conclusion

Ten ML-ranked, gene-level-specific loci went to assay design. Nine gave 23 TaqMan candidates (lmo0834 has no
invariant 70 bp window), and 20 of those detected all 116 discovery Lm genomes with no false positives among 158
discovery non-targets. The 84-genome external set, which never entered model training or ranking, cut that list to
**3 designs on 2 loci (lmo0412, lmo0824)**. These detect all 160 Lm genomes, including the 9 lineage III genomes that
were absent from discovery, and no genome from 22 non-target taxa, including the unseen *L. marthii* and
*L. cossartiae*. **L09_lmo0412__A2** is recommended for wet-lab evaluation (100 % perfect primer/probe match in
discovery Lm, 161 bp). **L06_lmo0824__A1** is the backup, or a second Lm target in a duplex. In silico, both beat the
*hly* reference on specificity and match or beat *prfA* on inclusivity. No lineage IV genome was in the sampled set,
so lineage IV coverage remains an open risk.

The broader lesson for diagnostic ML: **all four classifiers looked perfect under random and clone-aware CV. Only
leave-lineage/species-out validation and a truly external genome set showed which features and which assays would
survive.**

## Experimental validation plan

| Stage | What | Acceptance criterion (proposed) |
|---|---|---|
| 1 · Oligo QC | Order L09_lmo0412__A2, L06_lmo0824__A1 (FAM/BHQ1) and *prfA* as comparator. Primer-BLAST against core_nt | No unexpected perfect off-target hits |
| 2 · Efficiency & LoD | 10-fold gDNA dilution series of EGD-e (10⁶–10⁰ GE/reaction), 3 runs × 3 replicates | Efficiency 90–110 %, R² ≥ 0.98, LoD95 ≤ 10 GE |
| 3 · Inclusivity | ≥ 50 Lm strains covering lineages I–IV, major CCs (CC1, CC2, CC4, CC6, CC9, CC121) and serotypes 1/2a, 1/2b, 1/2c, 4b, including **lineage III/IV isolates** | 100 % detected at 10× LoD |
| 4 · Exclusivity | ≥ 30 non-target strains: *L. innocua* (including *hly*-positive atypical strains), *L. marthii*, *L. cossartiae*, *L. welshimeri*, *L. seeligeri*, *L. ivanovii*, *Brochothrix*, *Carnobacterium*, *Enterococcus* at 10⁶ GE | No signal before cycle 40 |
| 5 · Matrix | Spiked RTE foods (smoked salmon, soft cheese, deli meat) and environmental swabs after standard enrichment, compared with ISO 11290-1 culture | ≥ 95 % agreement with culture |
| 6 · Robustness | Two instruments, two operators, ± 1 °C annealing, ± 20 % primer concentration | Ct shift ≤ 1 cycle |
| 7 · Feedback | Discordant strains sequenced and added to `assets/assemblies.tsv`, then the pipeline is re-run | Model and assay ranking updated |

## Quick start

```bash
git clone https://github.com/manuelgug/ml-microbial-biomarker-discovery && cd ml-microbial-biomarker-discovery

# full analysis (358 genomes, ~20 min on 16 CPUs), with conda or docker
nextflow run main.nf -profile conda
docker build -t ml-biomarker:1.0.0 . && nextflow run main.nf -profile docker

# 38-genome smoke test (also run by GitHub Actions on every push)
nextflow run main.nf -profile test,conda

# redraw the workflow figure
python docs/make_metro_map.py
```

The genome set is frozen in [`assets/assemblies.tsv`](assets/assemblies.tsv), so a re-run reproduces these results
(all models are seeded). `--refresh_assemblies` re-queries NCBI with the same filters and seed. Every parameter
(hold-out species, clonal-group ANI, k-mer sampling, diagnostic filter, number of loci, PCR stringency…) is set in
[`nextflow.config`](nextflow.config). To run another target, edit [`assets/taxa.tsv`](assets/taxa.tsv) and set
`--reference`, `--lineage_refs` and `--holdout_species`.

## Method

| Step | What | Tools |
|---|---|---|
| Genomes | RefSeq, NCBI-ANI species match, CheckM ≥ 95 % / ≤ 5 % (relaxed per taxon for *Listeria sensu lato*, where CheckM markers are miscalibrated), ≤ 300 contigs; seeded random sample. EGD-e, F2365, HCC23 and Clip11262 forced in | NCBI Datasets API |
| Species QC | Closest same-label genome ≥ 95 % ANI **and** most of the 5 nearest neighbours share the label. A median-ANI rule would drop all of lineage I, which is only ~94.5 % ANI to lineage II | skani |
| Grouping | Clonal groups = single linkage at ≥ 99.9 % ANI. Lm lineages = average linkage at 96 %, named by reference strain. 7-locus MLST | scipy, mlst |
| Partition | External set = all *L. marthii* + *L. cossartiae*, all non-I/II Lm, ~20 % of Lm (per lineage) and *L. innocua* clonal groups | — |
| k-mer features | Canonical 31-mers, FracMinHash 1/100 (splitmix64), positions kept; informative = present in ≥ 3 and absent from ≥ 3 discovery genomes; identical columns collapsed into patterns | numpy |
| Gene features | PGAP proteins clustered at 80 % identity / 80 % coverage, presence/absence, patterns as above | MMseqs2 |
| Models | L1 logistic regression (C = 0.1), random forest (500 trees), XGBoost (300 trees, depth 3), linear SVM (C = 0.01); class-balanced | scikit-learn, XGBoost |
| Validation | Random stratified 5-fold; stratified group 5-fold on clonal groups; leave-one-taxon-out (Lm lineage or non-target species); final models on the external set. Single-feature transfer test per fold | scikit-learn |
| Interpretation | \|coef\|, Gini, TreeSHAP (XGBoost `pred_contribs`); consensus = mean percentile rank; stability = top-20 frequency across clonal-group folds | — |
| Loci | PCR-compatible filter, then mapping to EGD-e CDSs; ranking by gene-level specificity, then ML-weighted specific k-mer count; top 10 at least 500 bp apart | pandas |
| Assay design | BLAST each locus in all discovery Lm → MAFFT → masked consensus (≥ 99 % identity) → primer3 TaqMan rules (primer Tm 58–62.5 °C, probe +6–10 °C, no 5′-G probe, 70–180 bp), 4 designs per locus | BLAST+, MAFFT, primer3-py |
| In-silico PCR | Every oligo vs every genome; mismatches overall and in the 3′-terminal 5 nt; NN duplex Tm; convergent pairs with the probe inside become products. Same engine as [vibrio-diagnostic-assay-design](https://github.com/manuelgug/vibrio-diagnostic-assay-design) | BLAST+, primer3-py |
| Selection | Rank on discovery genomes only (FP, inclusivity, perfect-match fraction, primer3 penalty), then report external performance | — |

## Software versions

Pinned in [`environment.yml`](environment.yml) (also used by the [`Dockerfile`](Dockerfile)): Nextflow ≥ 25.04,
Python 3.11, scikit-learn 1.5.2, XGBoost 2.1.4, numpy 1.26, pandas 2.2, scipy 1.14, Biopython 1.84, primer3-py
2.0.3, skani 0.2.2, MMseqs2 15-6f452, BLAST+ 2.16.0, MAFFT 7.526, mlst 2.23, NCBI datasets CLI 18.

## Repository layout

```
main.nf, nextflow.config     workflow + all parameters/profiles
modules/local/*.nf           processes (genomes, features, ml, assays)
bin/*.py                     analysis scripts (Nextflow adds bin/ to PATH)
assets/                      frozen genome list, taxa sheet, test subset, published reference assays
results/                     curated outputs of the full run (tables + figures)
docs/                        metro map and the script that draws it
```

## Limitations

* In-silico PCR predicts *which* genomes amplify, not Ct, efficiency or LoD. The validation plan above is required
  before any claim of performance.
* Exclusivity is bounded by the 198 non-target genomes screened (22 taxa). Screen the final oligos against NCBI
  core_nt (Primer-BLAST) before ordering.
* Lineage III has 9 genomes and lineage IV none, because public RefSeq is dominated by lineages I and II. Rare-lineage
  inclusivity is the largest remaining uncertainty.
* FracMinHash keeps 1/100 of k-mers. Discriminative regions are located at ~100 bp resolution, and the final assay
  region comes from the consensus of the whole locus, not from the sampled k-mers.
* The two recommended loci encode hypothetical proteins. Their function, and so the selective pressure on them, is
  unknown, so their stability across future lineages is an assumption.
* Gene features rely on NCBI PGAP annotation. For in-house assemblies, annotate with PGAP or Bakta first.

## References

* Rodríguez-Lázaro D. et al. (2004) Quantitative detection of *Listeria monocytogenes* and *Listeria innocua* by
  real-time PCR: assessment of *hly*, *iap*, and *lin02483* targets and AmpliFluor technology. *Appl Environ
  Microbiol* 70:1366–1377.
* Rossmanith P. et al. (2006) Detection of *Listeria monocytogenes* in food using a combined enrichment/real-time PCR
  method targeting the *prfA* gene. *Res Microbiol* 157:763–771.
* Orsi R.H., den Bakker H.C., Wiedmann M. (2011) *Listeria monocytogenes* lineages: genomics, evolution, ecology,
  and phenotypic characteristics. *Int J Med Microbiol* 301:79–96.
* Moura A. et al. (2016) Whole genome-based population biology and epidemiological surveillance of *Listeria
  monocytogenes*. *Nat Microbiol* 2:16185.
* Irber L. et al. (2022) Lightweight compositional analysis of metagenomes with FracMinHash and minimum metagenome
  covers. *bioRxiv* 2022.01.11.475838.
* Shaw J., Yu Y.W. (2023) Fast and robust metagenomic sequence comparison through sparse chaining with skani. *Nat
  Methods* 20:1661–1665.
* Lundberg S.M. et al. (2020) From local explanations to global understanding with explainable AI for trees. *Nat
  Mach Intell* 2:56–67.
* Roberts D.R. et al. (2017) Cross-validation strategies for data with temporal, spatial, hierarchical, or
  phylogenetic structure. *Ecography* 40:913–929.
* Commission Regulation (EC) No 2073/2005 on microbiological criteria for foodstuffs.

## License

MIT
