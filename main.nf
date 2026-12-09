#!/usr/bin/env nextflow
/*
 * ml-microbial-biomarker-discovery
 * NCBI genomes -> species QC + phylogenetic grouping -> k-mer & gene presence features ->
 * leakage-aware ML (4 models x 3 CV schemes) -> consensus biomarker ranking -> genomic loci ->
 * qPCR primer/probe design -> in-silico PCR on discovery + external genomes
 */

include { SELECT_ASSEMBLIES; DOWNLOAD_GENOMES; SKANI_ANI; MLST; GENOME_QC } from './modules/local/genomes'
include { KMER_SKETCH; PANGENOME; FEATURE_MATRIX } from './modules/local/features'
include { TRAIN_MODELS; PLOT_ML; RANK_BIOMARKERS } from './modules/local/ml'
include { BLAST_DB; EXTRACT_LOCI; DESIGN_ASSAYS; COMBINE_ASSAYS; INSILICO_PCR; EVALUATE_ASSAYS } from './modules/local/assays'

workflow {
    main:
    // 1. Genome collection (frozen accession list, or a fresh seeded NCBI query)
    assemblies = params.refresh_assemblies
        ? SELECT_ASSEMBLIES(file(params.taxa)).assemblies
        : channel.value(file(params.assemblies))
    chunks = assemblies.splitCsv(header: true, sep: '\t').map { row -> row.accession }.collate(params.download_chunk)
    dl = DOWNLOAD_GENOMES(chunks)
    fna = dl.fna.collect()
    annot = dl.annot.collect()

    // 2. Species QC, clonal groups, lineages, discovery/external partition
    ani = SKANI_ANI(fna)
    mlst = MLST(fna)
    qc = GENOME_QC(assemblies, ani.edges, mlst.mlst)

    // 3. Features: FracMinHash k-mers (one task per genome) + pan-genome gene clusters
    sketches = KMER_SKETCH(dl.fna.flatten()).sketch.collect()
    pan = PANGENOME(qc.genomes, annot)
    feats = FEATURE_MATRIX(channel.of('kmer').combine(sketches.map { s -> [s] })
                               .mix(channel.of('gene').combine(pan.presence)), qc.genomes)

    // 4. Leakage-aware ML: 4 models x 3 CV schemes, per feature type; external set untouched
    ml = TRAIN_MODELS(feats.features, qc.genomes)

    // 5. Consensus ranking -> PCR-compatible features -> loci on the reference genome
    ref = params.reference
    ref_files = sketches.flatten().filter { f -> f.name.startsWith(ref) }
        .mix(dl.fna.flatten().filter { f -> f.name.startsWith(ref) }, dl.annot.flatten().filter { f -> f.name == "${ref}.gff" })
        .collect()
    feature_files = feats.features.map { k, f, m, p -> [m, p] }.flatten().collect()
    rank = RANK_BIOMARKERS(ml.importance.mix(ml.stability).collect(), feature_files, pan.genes, ref_files)
    PLOT_ML(ml.metrics.mix(ml.predictions, ml.shap, rank.tables).collect(), qc.genomes)

    // 6. Assay design on each locus (consensus of all discovery target copies) + published references
    db = BLAST_DB(qc.genomes, fna)
    loci = EXTRACT_LOCI(rank.fasta, qc.genomes, db.db)
    design = DESIGN_ASSAYS(loci.fasta.flatten())
    assays = COMBINE_ASSAYS(design.assays.collect(), file(params.reference_assays)).assays

    // 7. In-silico PCR against every genome; discovery vs. external validation
    pcr = INSILICO_PCR(assays, db.db)
    EVALUATE_ASSAYS(qc.genomes, assays, pcr.products, rank.loci)
}
