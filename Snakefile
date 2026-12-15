# =============================================================================
# CGSB Assignment - Track B: 16S rRNA microbiome of the mouse gut (DADA2)
#   Question: does community composition and diversity change with age
#             (Early: days 0-9 vs Late: days 141-150 after weaning)?
#
# How to run (from this folder; see run_snakemake.sbatch):
#   snakemake -n                                    # dry run: list jobs, run nothing
#   sbatch run_snakemake.sbatch                     # full run with default parameters
#   sbatch run_snakemake.sbatch my_params.yaml      # defaults + your changes
# =============================================================================

configfile: "config.yaml"

RAW = config["reads_dir"].rstrip("/")          # folder holding the raw FASTQ files

# Find samples from file names, e.g. F3D0_S188_L001_R1_001.fastq -> F3D0_S188.
ALL, = glob_wildcards(RAW + "/{sample}_L001_R1_001.fastq")
# Exclude the artificial Mock control community; retain the 19 mouse gut samples.
SAMPLES = sorted(s for s in ALL if not s.startswith("Mock"))


# ---- Target: the final files we want ----------------------------------------
rule all:
    input:
        "results/diversity/alpha.tsv",           # richness and Shannon per sample
        "results/diversity/alpha.pdf",           # alpha diversity, Early vs Late
        "results/diversity/bray_pcoa.pdf",       # beta diversity (Bray-Curtis PCoA)
        "results/diversity/genus_barplot.pdf",   # composition, top 10 genera
        "results/multiqc/multiqc_report.html",   # aggregated FastQC summary (Task 2)


# ---- Read quality reports with FastQC (one job per read file) ---------------
rule fastqc:
    input: RAW + "/{sample}_L001_{read}_001.fastq"
    output: "results/fastqc/{sample}_L001_{read}_001_fastqc.zip"
    log: "logs/fastqc/{sample}_{read}.log"
    conda: "envs/qc.yaml"
    shell: "fastqc --outdir results/fastqc {input} &> {log}"


# ---- Step 1: filter and trim reads (one job per sample) ---------------------
rule filter_trim:
    input:
        r1=RAW + "/{sample}_L001_R1_001.fastq",
        r2=RAW + "/{sample}_L001_R2_001.fastq"
    output:
        r1="results/filtered/{sample}_R1.fastq.gz",
        r2="results/filtered/{sample}_R2.fastq.gz",
        stats="results/filtered/{sample}.stats.tsv"
    params:
        trunc_f=config["dada2"]["trunc_f"],
        trunc_r=config["dada2"]["trunc_r"],
        maxee_f=config["dada2"]["maxee_f"],
        maxee_r=config["dada2"]["maxee_r"]
    threads: 2
    log: "logs/filter/{sample}.log"
    conda: "envs/dada2.yaml"
    script: "scripts/filter_trim.R"


# ---- Step 2: denoise, merge pairs, remove chimeras (one job, all samples) ---
rule denoise:
    input:
        r1=expand("results/filtered/{sample}_R1.fastq.gz", sample=SAMPLES),
        r2=expand("results/filtered/{sample}_R2.fastq.gz", sample=SAMPLES)
    output:
        seqtab="results/dada2/seqtab_nochim.rds",
        track="results/dada2/read_tracking.tsv"
    threads: 8
    log: "logs/denoise.log"
    conda: "envs/dada2.yaml"
    script: "scripts/denoise.R"


# ---- Step 3: assign taxonomy (runs once) ------------------------------------
rule taxonomy:
    input:
        seqtab="results/dada2/seqtab_nochim.rds",
        ref=config["silva_train_set"],
    output: "results/dada2/taxa.rds"
    threads: 8
    log: "logs/taxonomy.log"
    conda: "envs/dada2.yaml"
    script: "scripts/taxonomy.R"


# ---- Step 4: diversity and composition (runs once) --------------------------
rule diversity:
    input:
        seqtab="results/dada2/seqtab_nochim.rds",
        taxa="results/dada2/taxa.rds"
    output:
        alpha="results/diversity/alpha.tsv",
        alpha_pdf="results/diversity/alpha.pdf",
        pcoa="results/diversity/bray_pcoa.pdf",
        genus="results/diversity/genus_barplot.pdf"
    params:
        depth=config["diversity"]["rarefy_depth"],
        seed=config["diversity"]["seed"]
    log: "logs/diversity.log"
    conda: "envs/dada2.yaml"
    script: "scripts/diversity.R"


# ---- QC summary: MultiQC (Task 2) -------------------------------------------
rule multiqc:
    input:
        expand(
            "results/fastqc/{sample}_L001_{read}_001_fastqc.zip",
            sample=SAMPLES,
            read=["R1", "R2"]
        )
    output:
        "results/multiqc/multiqc_report.html"
    log: "logs/multiqc.log"
    conda: "envs/qc.yaml"
    shell:
        "multiqc results/fastqc --outdir results/multiqc --filename multiqc_report.html &> {log}"
