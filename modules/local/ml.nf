// Leakage-aware machine learning and biomarker ranking

process TRAIN_MODELS {
    tag "${kind}"
    input:
    tuple val(kind), path(features), path(members), path(patterns)
    path genomes
    output:
    path "${kind}_importance.tsv.gz", emit: importance
    path "${kind}_stability.tsv", emit: stability
    path "${kind}_{cv_metrics,external_metrics}.tsv", emit: metrics
    path "${kind}_{cv_predictions,single_marker}.tsv.gz", emit: predictions
    path "${kind}_xgb_shap.npz", emit: shap
    script:
    """
    train_models.py --features ${features} --patterns ${patterns} --genomes ${genomes} --kind ${kind} \\
        --folds ${params.cv_folds} --top_k ${params.top_k_stability} --threads ${task.cpus} --seed ${params.seed}
    """
}

process PLOT_ML {
    tag "figures"
    input:
    path tables
    path genomes
    output:
    path '*.png', emit: figures
    path 'ml_summary.tsv', emit: summary
    script:
    """
    plot_ml.py --genomes ${genomes}
    """
}

process RANK_BIOMARKERS {
    tag "consensus -> loci"
    input:
    path ml_tables
    path feature_files
    path genes
    path ref_files
    output:
    path 'candidate_loci.tsv', emit: loci
    path 'candidate_loci.fna', emit: fasta
    path '{biomarker_ranking,ranked_loci}.tsv', emit: tables
    path 'pattern_reference_hits.tsv.gz', emit: hits
    path '*.png', emit: figures
    script:
    def r = params.reference
    """
    rank_biomarkers.py --kmer_importance kmer_importance.tsv.gz --gene_importance gene_importance.tsv.gz \\
        --kmer_stability kmer_stability.tsv --gene_stability gene_stability.tsv \\
        --kmer_patterns kmer_patterns.tsv --gene_patterns gene_patterns.tsv \\
        --kmer_members kmer_members.npz --gene_members gene_members.npz \\
        --ref_sketch ${r}.sketch.npz --ref_gff ${r}.gff --ref_fna ${r}.fna --genes ${genes} --reference ${r} \\
        --min_target_prev ${params.min_target_prev} --max_nontarget_prev ${params.max_nontarget_prev} \\
        --n_loci ${params.n_loci} --merge_bp ${params.locus_merge_bp}
    """
}
