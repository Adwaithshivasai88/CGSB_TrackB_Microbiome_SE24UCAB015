# =============================================================================
# Track B, rule filter_trim: quality filtering of one sample's read pair
#
# Called by Snakemake (`script:` in rule filter_trim). Names used:
#   snakemake@input$r1, snakemake@input$r2      raw forward / reverse reads
#   snakemake@output$r1, snakemake@output$r2    filtered reads
#   snakemake@output$stats                      reads in / reads out
#   snakemake@params$trunc_f, $trunc_r          cut lengths for R1 / R2
#   snakemake@params$maxee_f, $maxee_r          maximum expected errors for R1 / R2
#   snakemake@threads, snakemake@log[[1]]
# =============================================================================

# Send all printed output and messages (including errors) to the log file.
log <- file(snakemake@log[[1]], open = "wt"); sink(log); sink(log, type = "message")
suppressPackageStartupMessages(library(dada2))
p <- snakemake@params

# filterAndTrim():
#   truncLen = c(R1, R2): cut every read to this length; shorter reads are dropped.
#   maxEE:    drop reads whose expected number of errors (from quality scores)
#             is above this value.
#   truncQ=2: also cut a read at the first base with quality <= 2.
#   maxN=0:   drop reads containing any unknown base (N); DADA2 needs this.
#   rm.phix:  drop reads from PhiX, a control genome added during sequencing.
# A pair is kept only if BOTH reads pass.
out <- filterAndTrim(snakemake@input$r1, snakemake@output$r1,
                     snakemake@input$r2, snakemake@output$r2,
                     truncLen = c(p$trunc_f, p$trunc_r), maxEE = c(p$maxee_f, p$maxee_r),
                     truncQ = 2, maxN = 0, rm.phix = TRUE, compress = TRUE,
                     multithread = snakemake@threads)

# Two numbers per sample: reads.in and reads.out.
write.table(out, snakemake@output$stats, sep = "\t", quote = FALSE)
