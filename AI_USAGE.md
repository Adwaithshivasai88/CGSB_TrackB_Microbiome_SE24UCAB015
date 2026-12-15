# AI Usage Disclosure

* **Tool Used:** Google Gemini (conversational assistant)
* **How It Was Used:**
  * Diagnosed initial environment and directory issues on the shared HPC node (identifying leftover files from another user and locating the cluster-hosted `MiSeq_SOP` and SILVA v138.1 paths in `/dgxb_home/mulsf2982/genomics/assignments/microbiome/`).
  * Assisted in writing and verifying the Track B rules (`filter_trim`, `denoise`, `taxonomy`, `diversity`, `multiqc`) in `Snakefile` while keeping `config.yaml` unmodified.
  * Guided SLURM job submission (`sbatch run_snakemake.sbatch my_params.yaml`), DAG/rulegraph generation (`dag.pdf`, `rulegraph.pdf`), reproducibility dry-run verification (`snakemake -n --use-conda`), and interpretation of the two parameter sensitivity experiments (`rarefy_depth: 4000` and `maxee_f: 1`).
* **Verification:** All commands, Snakemake dry runs, SLURM batch jobs, R sanity checks, and output files were executed and verified directly by the student on the DGX HPC cluster.
