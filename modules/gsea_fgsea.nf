process GSEA_FGSEA {
    tag "gsea"
    publishDir "${params.outdir}/gsea", mode: params.publish_dir_mode

    // Same custom image as modules/deseq2.nf -- see that file's container note.
    container 'ghcr.io/rashidma/xrnaseq-r-analysis:1.1.0'
    label 'process_low'

    input:
    path ranked_genes
    path msigdb_gmt
    path gtf          // maps Ensembl gene IDs in the ranking to the symbols used by MSigDB

    output:
    path "gsea_results.tsv", emit: results
    path "*.pdf", optional: true, emit: plots

    script:
    // Keep only the GTF's gene lines (~60k) so R does not load the whole file;
    // zcat -f reads plain or gzipped GTFs.
    """
    zcat -f ${gtf} | awk -F'\\t' '\$3 == "gene"' > genes_only.gtf
    run_fgsea.R \\
        --ranked_genes ${ranked_genes} \\
        --gmt ${msigdb_gmt} \\
        --gtf genes_only.gtf \\
        --outdir .
    """
}
