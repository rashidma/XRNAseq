process DESEQ2 {
    tag "deseq2"
    publishDir "${params.outdir}/deseq2", mode: params.publish_dir_mode

    // R + DESeq2/fgsea image (containers/r_analysis/Dockerfile). The script
    // itself comes from the pipeline's bin/, which Nextflow puts on the PATH.
    container 'ghcr.io/rashidma/xrnaseq-r-analysis:1.1.0'
    label 'process_medium'

    input:
    path counts_matrix
    path samplesheet
    val  contrast
    val  design_formula

    output:
    path "deseq2_results.tsv",    emit: results
    path "normalized_counts.tsv", emit: normalized_counts
    path "ranked_genes.rnk",      emit: ranked_genes
    path "dds.rds",               emit: dds
    path "*.pdf",                 emit: plots
    path "pca_coordinates.tsv",   emit: pca_coordinates

    script:
    """
    run_deseq2.R \\
        --counts ${counts_matrix} \\
        --samplesheet ${samplesheet} \\
        --contrast "${contrast}" \\
        --design "${design_formula}" \\
        --outdir .
    """
}
