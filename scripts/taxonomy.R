# =============================================================================
# Track B, rule taxonomy: name each ASV using the SILVA reference
#
# Called by Snakemake (`script:` in rule taxonomy). Names used:
#   snakemake@input$seqtab   ASV x sample table from rule denoise
#   snakemake@input$ref      SILVA training set
#   snakemake@output[[1]]    taxonomy table (R .rds file)
#   snakemake@threads, snakemake@log[[1]]
# =============================================================================

# Send all printed output and messages (including errors) to the log file.
log <- file(snakemake@log[[1]], open = "wt"); sink(log); sink(log, type = "message")
suppressPackageStartupMessages(library(dada2))

# assignTaxonomy(): a naive Bayesian classifier. For each ASV it reports the
# deepest level (Kingdom, Phylum, ..., Genus) it can assign confidently;
# deeper levels stay NA. A ~250 bp fragment often stops at family or genus.
taxa <- assignTaxonomy(readRDS(snakemake@input$seqtab), snakemake@input$ref,
                       multithread = snakemake@threads)
saveRDS(taxa, snakemake@output[[1]])
