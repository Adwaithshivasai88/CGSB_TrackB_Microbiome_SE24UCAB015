# CGSB Track B – Microbiome Amplicon Analysis Pipeline Report

**Student:** Adwaitha (SE24UCAB015)  
**Track:** Track B – 16S rRNA Amplicon Microbiome Pipeline (DADA2 + phyloseq)  
**Cluster Environment:** NVIDIA DGX HPC (`dgx-login01` / compute nodes `dgxa`, `dgxb` via SLURM `cpu_student`)  

---

## 1. Pipeline Overview & Workflow Architecture

This Snakemake workflow (v9.24.0) implements a reproducible end-to-end 16S rRNA V4 amplicon sequencing pipeline on the mothur MiSeq SOP mouse gut dataset (19 paired-end samples spanning **Early** [days 0–9, $n=9$] and **Late** [days 141–150, $n=10$] post-weaning timepoints).

### Rule Structure & DAG (`rulegraph.pdf` / `dag.pdf`)
The DAG comprises **62 total jobs** across 6 analytical rules plus the `all` target rule:
1. **`fastqc` (38 jobs):** Runs FastQC independently on each of the 19 R1 and 19 R2 raw FASTQ files using `envs/qc.yaml`.
2. **`multiqc` (1 job):** Aggregates all 38 FastQC archives into `results/multiqc/multiqc_report.html`.
3. **`filter_trim` (19 jobs):** Executes `scripts/filter_trim.R` per sample (`envs/dada2.yaml`) to truncate reads (`trunc_f=240`, `trunc_r=160`) and filter by expected errors (`maxee_f=2`, `maxee_r=2`).
4. **`denoise` (1 job):** Aggregates all 19 filtered R1/R2 pairs in `scripts/denoise.R` to learn parametric error models (`seed=1`), infer ASVs, merge paired reads, and remove chimeras (`seqtab_nochim.rds`, `read_tracking.tsv`).
5. **`taxonomy` (1 job):** Assigns taxonomy against SILVA v138.1 (`silva_nr99_v138.1_train_set.fa.gz`) via `scripts/taxonomy.R` (`taxa.rds`).
6. **`diversity` (1 job):** Rarefies counts (`rarefy_depth=1500`, `seed=1`), computes Observed richness and Shannon alpha diversity (`alpha.tsv`, `alpha.pdf`), performs a Wilcoxon rank-sum test between Early and Late groups, computes Bray–Curtis PCoA ordination (`bray_pcoa.pdf`), and plots top-genus composition (`genus_barplot.pdf`).

`config.yaml` was kept strictly unmodified; cluster-specific dataset paths (`reads_dir` and `silva_train_set`) and parameter overrides were layered via `my_params.yaml` using `--configfile config.yaml my_params.yaml`.

---

## 2. Sanity Checks & Default Run Results (`results_default`)

All Track B sanity checks passed on the default parameter configuration:

* **Paired-End Merging Efficiency (`read_tracking.tsv`):** Across all 19 samples, >87–96% of denoised forward reads merged cleanly with reverse reads and survived chimera removal (e.g., `F3D0_S188`: 6,976 denoisedF $\rightarrow$ 6,533 merged [93.6%] $\rightarrow$ 6,521 non-chimeric [93.5%]; `F3D2_S190`: 17,907 $\rightarrow$ 17,431 $\rightarrow$ 16,835). This confirms that `trunc_f=240` and `trunc_r=160` retain ample overlap across the ~253 bp 16S V4 region.
* **Rarefaction Retention (`diversity.log`):** At `rarefy_depth: 1500`, **all 19 samples** were retained (minimum sample depth was `F3D143_S209` with 2,518 non-chimeric reads), and 16 rare ASVs dropped out after random subsampling.
* **Taxonomic Resolution & Unassigned Genera (`taxa.rds`):** DADA2 identified **218 chimera-free ASVs**. All **218 / 218 (100%)** were assigned to a Phylum, **196 / 218 (89.9%)** to a Family, and **116 / 218 (53.2%)** to a Genus—leaving **102 / 218 (46.8%)** as `<NA>` (*Unassigned* at the genus level). As expected for murine gut microbiota in SILVA v138.1, many uncultured mouse-specific Clostridiales/Lachnospiraceae lineages lack formal genus names.

---

## 3. Biological Interpretation (Early vs. Late Mouse Gut Microbiome)

* **Taxonomic Composition:** The community is dominated by **Firmicutes** (184 / 218 ASVs; led by *Lachnospiraceae NK4A136 group* [21 ASVs], *Roseburia* [11 ASVs], and *Lachnoclostridium* [9 ASVs]) and **Bacteroidota** (17 / 218 ASVs), consistent with a healthy mammalian distal gut microbiome.
* **Alpha Diversity (`alpha.tsv` / `alpha.pdf`):** Early post-weaning samples (days 0–9) showed slightly higher Observed ASV richness (range 56–116, median 90) and Shannon diversity (median 3.63) than Late stabilized samples (days 141–150; Observed range 45–93, median 74; Shannon median 3.36). However, the two-sided **Wilcoxon rank-sum exact test** yielded **$W = 65, p = 0.1128$**, indicating that within-sample alpha diversity does not differ significantly at $\alpha = 0.05$ once rarefied to 1,500 reads.
* **Beta Diversity (`bray_pcoa.pdf`):** Bray–Curtis PCoA separates Early and Late samples along the primary ordination axis, reflecting community compositional turnover and stabilization as the mouse gut matures post-weaning even when overall alpha diversity remains comparable.

---

## 4. Reproducibility Probe (Task 5)

To verify Snakemake's provenance tracking, `diversity: rarefy_depth` was changed from `1500` to `2500` in `my_params.yaml` and tested with `snakemake -n --use-conda --configfile config.yaml my_params.yaml`:
* **Jobs scheduled to re-run (2 of 62):** Only `diversity` (reason: `Params have changed since last execution: before: 1500 now: 2500`) and `all` (reason: `Input files updated by another job`).
* **Jobs skipped (60 of 62):** `fastqc` (38), `filter_trim` (19), `denoise` (1), `taxonomy` (1), and `multiqc` (1) were untouched because their inputs, code, and parameters did not change.

---

## 5. Parameter Sensitivity Experiments (Task 6)

Two parameters were varied independently (one at a time) in `my_params.yaml` and executed via SLURM:

| Metric | Default (`maxee_f: 2`, `rarefy_depth: 1500`) | Exp 1 (`rarefy_depth: 4000`) | Exp 2 (`maxee_f: 1`) |
|---|---|---|---|
| **Surviving Samples** | 19 / 19 (9 Early, 10 Late) | 14 / 19 (8 Early, 6 Late; 5 dropped) | 19 / 19 (9 Early, 10 Late) |
| **Non-chimeric reads (`F3D0_S188`)** | 6,521 | 6,521 (unchanged) | 5,924 (−9.2%) |
| **Total ASVs (`seqtab_nochim`)** | 218 | 218 | 208 (−10 ASVs) |
| **Assigned Phylum / Genus** | 218 / 116 (53.2%) | 218 / 116 (53.2%) | 208 / 108 (51.9%) |
| **ASVs lost during rarefaction** | 16 | 3 | 15 |
| **Wilcoxon Test (Shannon)** | $W = 65, p = 0.1128$ | $W = 33, p = 0.2824$ | $W = 64, p = 0.1333$ |

1. **Experiment 1 — Increasing `diversity: rarefy_depth` from `1500` to `4000`:**  
   Raising the subsampling depth above 3,900 reads eliminated 5 lower-coverage samples (`F3D142_S208` [2,521], `F3D143_S209` [2,518], `F3D144_S210` [3,504], `F3D146_S212` [3,879], and `F3D5_S193` [3,716]—4 of which belong to the Late group). Among the 14 surviving samples, deeper subsampling recovered more rare taxa (only 3 ASVs lost vs. 16 at depth 1500, boosting Observed richness per sample, e.g., `F3D2_S190` from 116 to 132 ASVs), at the cost of sample loss and reduced statistical power ($p = 0.2824$).
2. **Experiment 2 — Tightening `dada2: maxee_f` from `2` to `1`:**  
   Requiring forward reads to have $\le 1$ expected error discarded ~8–10% more reads during `filterAndTrim` (e.g., `F3D0_S188` non-chimeric reads decreased from 6,521 to 5,924) and pruned 10 low-abundance/borderline-quality ASVs (218 $\rightarrow$ 208 total ASVs). All 19 samples still exceeded the 1,500-read rarefaction threshold, and the Early vs. Late Shannon comparison remained consistent ($W = 64, p = 0.1333$).
