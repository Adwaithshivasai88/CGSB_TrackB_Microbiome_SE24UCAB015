# =============================================================================
# Track B, rule diversity: alpha and beta diversity, and genus composition
#
# Called by Snakemake (`script:` in rule diversity). Names used:
#   snakemake@input$seqtab, snakemake@input$taxa     from rules denoise / taxonomy
#   snakemake@output$alpha      table: Observed and Shannon per sample
#   snakemake@output$alpha_pdf  plot: alpha diversity, Early vs Late
#   snakemake@output$pcoa       plot: Bray-Curtis PCoA
#   snakemake@output$genus      plot: top 10 genera per sample
#   snakemake@params$depth      rarefaction depth (reads per sample)
#   snakemake@params$seed       random seed for rarefaction
#   snakemake@log[[1]]
# =============================================================================

# Send all printed output and messages (including errors) to the log file.
log <- file(snakemake@log[[1]], open = "wt"); sink(log); sink(log, type = "message")
suppressPackageStartupMessages({library(phyloseq); library(ggplot2)})

# ---- 1. Build one phyloseq object: counts + sample information + taxonomy ----
seqtab <- readRDS(snakemake@input$seqtab)
# The day after weaning is in the sample name: F3D141_S207 -> 141.
day <- as.integer(sub("^F3D(\\d+)_.*", "\\1", rownames(seqtab)))
meta <- data.frame(day = day, when = ifelse(day > 100, "Late", "Early"), row.names = rownames(seqtab))
ps <- phyloseq(otu_table(seqtab, taxa_are_rows = FALSE), sample_data(meta),
               tax_table(readRDS(snakemake@input$taxa)))

# ---- 2. Rarefaction ------------------------------------------------------------
# Randomly subsample every sample to the same number of reads, so richness can
# be compared. Samples with fewer reads than `depth` are DROPPED (see this log).
# The seed is set here because phyloseq's own rngseed option fails in a fresh R session.
set.seed(snakemake@params$seed)
ps <- rarefy_even_depth(ps, sample.size = snakemake@params$depth,
                        rngseed = FALSE, verbose = TRUE)

# ---- 3. Alpha diversity: diversity within each sample -------------------------
#   Observed: number of ASVs.  Shannon: also accounts for how evenly reads are spread.
alpha <- estimate_richness(ps, measures = c("Observed", "Shannon"))
alpha$when <- sample_data(ps)$when
write.table(cbind(sample = rownames(alpha), alpha), snakemake@output$alpha,
            sep = "\t", quote = FALSE, row.names = FALSE)
# Wilcoxon rank-sum test: does Shannon diversity differ between Early and Late?
# The result is printed to this rule's log file.
print(wilcox.test(Shannon ~ when, data = alpha))
ggsave(snakemake@output$alpha_pdf,
       plot_richness(ps, x = "when", measures = c("Observed", "Shannon")) + geom_boxplot(),
       width = 5, height = 4)

# ---- 4. Beta diversity: how different samples are from each other -------------
# Bray-Curtis dissimilarity (0 = same composition, 1 = nothing shared), shown
# as a PCoA: samples that lie close together have similar communities.
ggsave(snakemake@output$pcoa,
       plot_ordination(ps, ordinate(ps, "PCoA", "bray"), color = "when") + theme_bw(),
       width = 5, height = 4)

# ---- 5. Composition: which genera dominate each sample ------------------------
# Convert counts to proportions, add up ASVs per genus, keep the 10 most
# abundant genera and pool the rest as "Other". ASVs without a genus name
# are shown as "Unassigned".
ps_rel <- transform_sample_counts(ps, function(x) x / sum(x))
df <- psmelt(tax_glom(ps_rel, "Genus", NArm = FALSE))
df$Genus <- as.character(df$Genus)
df$Genus[is.na(df$Genus)] <- "Unassigned"
top <- names(sort(tapply(df$Abundance, df$Genus, sum), decreasing = TRUE))[1:10]
df$Genus[!df$Genus %in% top] <- "Other"
p <- ggplot(df, aes(Sample, Abundance, fill = Genus)) +
  geom_col() +
  facet_grid(~when, scales = "free_x", space = "free_x") +
  labs(y = "Relative abundance") + theme_bw() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 6))
ggsave(snakemake@output$genus, p, width = 8, height = 4.5)
