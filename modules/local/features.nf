// Feature extraction: FracMinHash k-mers and pan-genome gene clusters

process KMER_SKETCH {
    tag "${fna.baseName}"
    cpus 1
    memory '2 GB'
    input:
    path fna
    output:
    path '*.sketch.npz', emit: sketch
    script:
    """
    kmer_sketch.py --fasta ${fna} --k ${params.kmer_k} --scaled ${params.kmer_scaled}
    """
}

process PANGENOME {
    tag "MMseqs2"
    input:
    path genomes
    path annot
    output:
    path 'presence.tsv.gz', emit: presence
    path 'genes.tsv.gz', emit: genes
    path 'clusters.tsv', emit: clusters
    script:
    """
    pangenome.py --genomes ${genomes} --annot_dir . --min_id ${params.cluster_min_id} \\
        --min_cov ${params.cluster_min_cov} --threads ${task.cpus}
    rm -rf mmseqs_tmp proteins.faa mmseqs_all_seqs.fasta
    """
}

process FEATURE_MATRIX {
    tag "${kind}"
    input:
    tuple val(kind), path(inputs)
    path genomes
    output:
    tuple val(kind), path("${kind}_features.npz"), path("${kind}_members.npz"), path("${kind}_patterns.tsv"), emit: features
    script:
    def extra = kind == 'gene' ? "--presence ${inputs}" : ''
    """
    build_features.py --kind ${kind} --genomes ${genomes} ${extra} --min_genomes ${params.min_feature_genomes}
    """
}
