# R analysis image for the differential-expression + GSEA branch
# (published as ghcr.io/rashidma/xrnaseq-r-analysis).
#
# The image holds only R and packages. The analysis scripts (bin/run_deseq2.R,
# bin/run_fgsea.R) are NOT copied in: Nextflow puts the pipeline's bin/ on the
# PATH of every task, so the scripts in the repository are always the ones that
# run, and a script change never needs an image rebuild.
#
# Published 1.1.0 = the image used for the December 2026 SEQC validation
# (built from this file as 1.0.0) with the two baked-in scripts removed, so the
# R and package versions are exactly the validated ones.
#
# Verify the base tag is still current before building:
#   https://hub.docker.com/r/bioconductor/bioconductor_docker/tags
FROM bioconductor/bioconductor_docker:3.23-r-4.6.0

RUN R -e "BiocManager::install(c('DESeq2', 'fgsea', 'apeglm', 'AnnotationDbi', 'org.Hs.eg.db'), update = FALSE, ask = FALSE)" \
    && R -e "install.packages(c('optparse', 'ggplot2', 'dplyr', 'readr', 'tibble'), repos = 'https://cloud.r-project.org')"
