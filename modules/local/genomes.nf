// Genome collection, species QC, typing and dataset partitioning

process SELECT_ASSEMBLIES {
    tag "NCBI query"
    input:
    path taxa
    output:
    path 'assemblies.tsv', emit: assemblies
    script:
    """
    select_assemblies.py --taxa ${taxa} --seed ${params.seed} --min_completeness ${params.min_completeness} \\
        --max_contamination ${params.max_contamination} --max_contigs ${params.max_contigs} --out assemblies.tsv
    """
}

process DOWNLOAD_GENOMES {
    tag "${accs.size()} genomes"
    maxForks 3
    errorStrategy 'retry'
    maxRetries 3
    input:
    val accs
    output:
    path 'out/*.fna', emit: fna
    path 'out/*.{gff,faa}', emit: annot
    script:
    """
    printf '%s\\n' ${accs.join(' ')} > accs.txt
    datasets download genome accession --inputfile accs.txt --include genome,protein,gff3 \\
        --filename dl.zip --no-progressbar
    unzip -q -o dl.zip
    mkdir -p out
    while read acc; do
        d=ncbi_dataset/data/\$acc
        cat \$d/*_genomic.fna > out/\$acc.fna
        mv \$d/genomic.gff out/\$acc.gff
        mv \$d/protein.faa out/\$acc.faa
    done < accs.txt
    rm -rf dl.zip ncbi_dataset
    """
}

process SKANI_ANI {
    tag "all-vs-all"
    input:
    path fna
    output:
    path 'skani_edges.tsv', emit: edges
    script:
    """
    ls *.fna > list.txt
    skani triangle -l list.txt -E -t ${task.cpus} -o skani_edges.tsv
    """
}

process MLST {
    tag "7-locus"
    input:
    path fna
    output:
    path 'mlst.tsv', emit: mlst
    script:
    """
    mlst --threads ${task.cpus} --quiet --nopath --scheme listeria_2 *.fna > mlst_raw.tsv
    awk -F'\\t' 'BEGIN{OFS="\\t"; print "accession","scheme","ST"} {sub(/\\.fna\$/,"",\$1); print \$1,\$2,\$3}' mlst_raw.tsv > mlst.tsv
    """
}

process GENOME_QC {
    tag "ANI QC, lineages, splits"
    input:
    path assemblies
    path edges
    path mlst
    output:
    path 'genomes.tsv', emit: genomes
    path 'genome_qc.tsv', emit: qc
    path '*.png', emit: figures
    script:
    """
    genome_qc.py --assemblies ${assemblies} --skani ${edges} --mlst ${mlst} --min_ani ${params.min_ani} \\
        --clonal_ani ${params.clonal_ani} --lineage_ani ${params.lineage_ani} \\
        --lineage_refs '${params.lineage_refs}' --holdout_species ${params.holdout_species} \\
        --holdout_frac ${params.holdout_frac} --seed ${params.seed}
    """
}
