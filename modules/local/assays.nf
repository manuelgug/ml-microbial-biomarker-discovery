// From ML-ranked loci to qPCR assays and their in-silico validation

process BLAST_DB {
    tag "all genomes"
    input:
    path genomes
    path fna
    output:
    path 'db', emit: db
    script:
    """
    mkdir db
    tail -n +2 ${genomes} | cut -f1 | while read acc; do
        sed "s/^>\\([^ ]*\\).*/>\${acc}__\\1/" \$acc.fna
    done > db/genomes.fna
    makeblastdb -in db/genomes.fna -dbtype nucl -out db/genomes -parse_seqids > /dev/null
    """
}

process EXTRACT_LOCI {
    tag "target copies"
    input:
    path loci_fasta
    path genomes
    path db
    output:
    path 'L*.fna', emit: fasta
    script:
    """
    extract_loci.py --loci ${loci_fasta} --db ${db}/genomes --fasta ${db}/genomes.fna --genomes ${genomes} \\
        --threads ${task.cpus}
    """
}

process DESIGN_ASSAYS {
    tag "${fasta.baseName}"
    input:
    path fasta
    output:
    path '*.assays.tsv', emit: assays
    path '*.conservation.tsv', emit: conservation
    path '*.consensus.fna', emit: consensus
    script:
    """
    design_assays.py --fasta ${fasta} --marker_id ${fasta.baseName} --cons_threshold ${params.consensus_threshold} \\
        --n_assays ${params.n_assays} --amplicon_min ${params.amplicon_min} --amplicon_max ${params.amplicon_max} \\
        --threads ${task.cpus} --seed ${params.seed}
    """
}

process COMBINE_ASSAYS {
    tag "ML + published"
    input:
    path designed
    path reference
    output:
    path 'assays.tsv', emit: assays
    script:
    """
    #!/usr/bin/env python3
    import glob, pandas as pd
    d = pd.concat([pd.read_csv(f, sep="\\t") for f in sorted(glob.glob("*.assays.tsv"))])
    d["source"] = "ML-ranked locus"
    pd.concat([d, pd.read_csv("${reference}", sep="\\t")]).to_csv("assays.tsv", sep="\\t", index=False)
    """
}

process INSILICO_PCR {
    tag "BLAST + pairing"
    input:
    path assays
    path db
    output:
    path 'pcr_products.tsv.gz', emit: products
    path 'oligo_sites.tsv.gz', emit: sites
    script:
    """
    insilico_pcr.py --assays ${assays} --db ${db}/genomes --fasta ${db}/genomes.fna \\
        --max_mm ${params.pcr_max_mm_report} --max_amplicon ${params.pcr_max_amplicon_report} --threads ${task.cpus}
    """
}

process EVALUATE_ASSAYS {
    tag "discovery vs external"
    input:
    path genomes
    path assays
    path products
    path loci
    output:
    path '*.tsv', emit: tables
    path '*.png', emit: figures
    script:
    """
    evaluate_assays.py --genomes ${genomes} --assays ${assays} --products ${products} --loci ${loci} \\
        --max_mm ${params.call_max_mm} --max_3p_mm ${params.call_max_3p_mm} \\
        --max_probe_mm ${params.call_max_probe_mm} --max_amplicon ${params.call_max_amplicon}
    """
}
