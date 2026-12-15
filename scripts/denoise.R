# =============================================================================
# Track B, rule denoise: from filtered reads to an ASV table
#
# Called by Snakemake (`script:` in rule denoise). Names used:
#   snakemake@input$r1, snakemake@input$r2      filtered reads of ALL samples
#   snakemake@output$seqtab                     ASV x sample table (R .rds file)
#   snakemake@output$track                      reads kept at each step
#   snakemake@threads, snakemake@log[[1]]
# =============================================================================

# Send all printed output and messages (including errors) to the log file.
log <- file(snakemake@log[[1]], open = "wt"); sink(log); sink(log, type = "message")
suppressPackageStartupMessages(library(dada2))
set.seed(100)   # learnErrors samples reads at random; a fixed seed makes it reproducible

# Name the files by sample: results/filtered/F3D0_S188_R1.fastq.gz -> "F3D0_S188".
fF <- snakemake@input$r1; fR <- snakemake@input$r2
names(fF) <- names(fR) <- sub("_R1.fastq.gz$", "", basename(fF))
th <- snakemake@threads

# 1. Learn the error profile of this sequencing run (separately for R1 and R2):
#    how often each base is misread, depending on its quality score.
errF <- learnErrors(fF, multithread = th); errR <- learnErrors(fR, multithread = th)

# 2. Denoise: for each sample, decide which sequences are real (ASVs) and
#    which are sequencing errors of a more abundant sequence.
dF <- dada(fF, err = errF, multithread = th); dR <- dada(fR, err = errR, multithread = th)

# 3. Merge each read pair into one full-length sequence, using their overlap.
#    Pairs that do not overlap well enough are discarded.
merged <- mergePairs(dF, fF, dR, fR)

# 4. Build the ASV x sample count table and remove chimeras
#    (hybrid sequences made by PCR from two different templates).
nochim <- removeBimeraDenovo(makeSequenceTable(merged), method = "consensus", multithread = th)
saveRDS(nochim, snakemake@output$seqtab)

# 5. Read tracking: how many reads are left after each step, per sample.
#    A large drop at "merged" usually means the reads were truncated too short.
gn <- function(x) sum(getUniques(x))
track <- data.frame(sample = names(fF), denoisedF = sapply(dF, gn),
                    merged = sapply(merged, gn), nonchim = rowSums(nochim))
write.table(track, snakemake@output$track, sep = "\t", quote = FALSE, row.names = FALSE)
