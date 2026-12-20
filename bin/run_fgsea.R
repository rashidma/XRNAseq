#!/usr/bin/env Rscript
# Driver script for modules/gsea_fgsea.nf.
#
# Runs ranked-list GSEA (fgsea) against a user-supplied MSigDB .gmt file,
# using the DESeq2 Wald-statistic ranking produced by bin/run_deseq2.R.
#
# The ranking uses featureCounts gene IDs (Ensembl, e.g. ENSG00000141510), while
# MSigDB human .gmt files use gene symbols. With --gtf, Ensembl IDs are mapped to
# the GTF's gene_name; when several IDs map to one symbol, the one with the
# largest |stat| is kept. Without the mapping, no gene would match a symbol set.

suppressPackageStartupMessages({
    library(optparse)
    library(fgsea)
    library(dplyr)
    library(readr)
    library(ggplot2)
})

option_list <- list(
    make_option("--ranked_genes", type = "character", help = "ranked_genes.rnk from run_deseq2.R (gene_id<TAB>stat, no header)"),
    make_option("--gmt",          type = "character", help = "MSigDB .gmt gene set file (e.g. Hallmark h.all.*.symbols.gmt)"),
    make_option("--gtf",          type = "character", default = NULL,
                help = "GTF used for counting; maps Ensembl gene_id to gene_name to match symbol-based .gmt files"),
    make_option("--min_size",     type = "integer",   default = 15L,  help = "smallest gene set tested (after matching) [15]"),
    make_option("--max_size",     type = "integer",   default = 500L, help = "largest gene set tested (after matching) [500]"),
    make_option("--seed",         type = "integer",   default = 42L,  help = "random seed, for reproducible p-values [42]"),
    make_option("--outdir",       type = "character", default = "gsea_results", help = "output directory")
)
opt <- parse_args(OptionParser(option_list = option_list))

stopifnot(!is.null(opt$ranked_genes), !is.null(opt$gmt))
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

ranks_df <- read_tsv(opt$ranked_genes, col_names = c("gene_id", "stat"), show_col_types = FALSE)
ranks_df <- ranks_df %>% filter(!is.na(stat))
ranks_df$gene_id <- sub("\\.[0-9]+$", "", ranks_df$gene_id)   # drop Ensembl version suffix if present

if (!is.null(opt$gtf) && mean(grepl("^ENS", ranks_df$gene_id)) > 0.5) {
    gtf_lines <- readLines(opt$gtf)   # the module passes a gene-lines-only GTF (small)
    gene_lines <- gtf_lines[grepl("\tgene\t", gtf_lines, fixed = TRUE)]
    id_map <- data.frame(
        gene_id   = sub('.*gene_id "([^"]+)".*', "\\1", gene_lines),
        gene_name = ifelse(grepl('gene_name "', gene_lines),
                           sub('.*gene_name "([^"]+)".*', "\\1", gene_lines), NA_character_),
        stringsAsFactors = FALSE
    )
    id_map$gene_id <- sub("\\.[0-9]+$", "", id_map$gene_id)
    n_in <- nrow(ranks_df)
    ranks_df <- ranks_df %>%
        inner_join(id_map, by = "gene_id") %>%
        filter(!is.na(gene_name), gene_name != "") %>%
        group_by(gene_name) %>%
        slice_max(abs(stat), n = 1, with_ties = FALSE) %>%
        ungroup() %>%
        transmute(gene_id = gene_name, stat)
    cat(sprintf("Ranked genes: %d Ensembl IDs -> %d unique gene symbols\n", n_in, nrow(ranks_df)))
}

ranks <- setNames(ranks_df$stat, ranks_df$gene_id)

pathways <- gmtPathways(opt$gmt)
in_ranks <- sum(unique(unlist(pathways)) %in% names(ranks))
cat(sprintf("Gene-set genes found in the ranking: %d of %d\n", in_ranks, length(unique(unlist(pathways)))))
if (in_ranks == 0)
    stop("No gene in the .gmt matches the ranked gene IDs. For a symbol-based MSigDB file, pass --gtf so Ensembl IDs are mapped to symbols.")

set.seed(opt$seed)
fgsea_res <- fgsea(pathways = pathways, stats = ranks, eps = 0.0,
                   minSize = opt$min_size, maxSize = opt$max_size) %>%
    as.data.frame() %>%
    arrange(padj)

# leadingEdge is a list column -- flatten for a plain TSV
fgsea_out <- fgsea_res %>%
    mutate(leadingEdge = sapply(leadingEdge, paste, collapse = ","))
write_tsv(fgsea_out, file.path(opt$outdir, "gsea_results.tsv"))

top_pathways <- fgsea_res %>% arrange(padj) %>% head(20)
if (nrow(top_pathways) > 0) {
    plot <- ggplot(top_pathways, aes(x = reorder(pathway, NES), y = NES, fill = padj < 0.05)) +
        geom_col() +
        coord_flip() +
        scale_fill_manual(values = c("grey60", "firebrick"), na.value = "grey60") +
        theme_bw() +
        labs(title = "Top 20 pathways by padj", x = NULL, y = "Normalized Enrichment Score", fill = "padj < 0.05")
    ggsave(file.path(opt$outdir, "gsea_top_pathways.pdf"), plot, width = 8, height = 6)
}

cat("fgsea analysis complete:", opt$outdir, "\n")
