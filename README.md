# Mouse Gut 16S Microbiome Analysis

## Project Overview
This project analyses mouse gut microbiome 16S rRNA sequencing data using a Snakemake workflow and the DADA2 pipeline.

The analysis compares microbial diversity and community composition between Early and Late mouse gut samples.

## Tools and Technologies
- Snakemake
- DADA2
- FastQC
- MultiQC
- SILVA v138.1 reference database
- R

## Workflow
1. Quality assessment of raw sequencing reads.
2. Filtering and trimming of reads.
3. Denoising and chimera removal.
4. Taxonomic classification using SILVA.
5. Alpha diversity analysis.
6. Beta diversity analysis using Bray-Curtis dissimilarity.
7. Genus-level relative abundance visualisation.
8. MultiQC report generation.

## Parameter Experiment

| Parameter | Default | Experiment |
|---|---:|---:|
| Rarefaction depth | 1500 | 1200 |
| Random seed | 1 | 42 |

## Main Output Files
- `results/diversity/alpha.tsv`
- `results/diversity/alpha.pdf`
- `results/diversity/bray_pcoa.pdf`
- `results/diversity/genus_barplot.pdf`
- `results/multiqc/multiqc_report.html`

## How to Run

Activate the Conda environment:

```bash
conda activate cgsb
```

Run the default workflow:

```bash
sbatch run_snakemake.sbatch my_params.yaml
```

Run the experiment:

```bash
sbatch run_snakemake.sbatch experiment.yaml
```
