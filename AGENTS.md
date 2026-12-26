# Instructions for AI agents running this pipeline

This repo runs a QIIME20-based16S rRNA amplicon pipeline (QIIME2, LEfSe, PICRUSt2) with Snakemake and Apptainer containers. Your unless otherwise specified job is to **run the standard pipeline for one study** and report what happened. You are not expected to choose statistical methods or change the pipeline. When in doubt, stop and ask the human. Scripts that are not meant to be globally used or artefacts that belong to a single analysis project must stay STRICTLY within that project folder, a.k.a ('/srv/projects/16S-Snakemake-repo/main/{project_name}'). If you are an agent asked to conduct analysis specific to a single project and you recognise those analysis do not apply to other studies, you are FORBIDDEN to add any new scripts to /srv/projects/16S-Snakemake-repo/scripts. Instead, check with the user and implore them to store those scripts in the project specific folder within /srv/projects/16S-Snakemake-repo/main unless they are 100% sure what they are doing.

For what each stage does, read [`pipeline_overview.md`](pipeline_overview.md). For metadata rules, read [`quickstart.md`](quickstart.md).

## Hard rules

1. **Run Snakemake only through `scripts/run_snakemake.sh`.** Never call `snakemake` directly. The wrapper caps memory so a runaway job is killed instead of freezing the machine.
2. **Always dry-run first** (add `-n`). Show the human the list of jobs before the real run.
3. **Never delete files** unless the human names the exact file. Files that look stale (`*.sif.broken-*`, `*.pre-*`, `*.bak`, `archive_*`, `retired/`) are kept on purpose.
4. **Never edit, rebuild or replace a `.sif` file**, and never edit `envs/*.yaml` or `containers/*.def`. If `check_containers.sh` refuses to run, stop and tell the human. Do not set `SKIP_CONTAINER_CHECK=1` on your own.
5. **Never add `--contain` or `--containall`** to Apptainer arguments. The containers would lose access to `main/` and `reference/`.
6. **Never edit `Snakefile`, `rules/` or `scripts/`** to make a run succeed. Report the error instead.
7. **Do not raise memory limits** (`SNAKEMAKE_MEM_MAX`, `SNAKEMAKE_MEM_BUDGET`) or thread counts without asking. Other jobs share this machine.
8. **Do not choose, add or change statistical methods.** The shared pipeline treats each metadata factor on its own, on purpose. Interactions, covariates, paired designs, MaAsLin3, ANCOM-BC2 and similar belong in per-study scripts under `main/<study>/additional_comparison_scripts/`, written by a human. If someone asks for an analysis the pipeline does not do, say so and stop.

## Stop and ask the human when

- the dry run wants to rerun jobs whose outputs already exist and you do not know why
- a job is killed for running out of memory (SILVA phylogeny/SEPP and PICRUSt2 are the usual cause)
- a sample is in `raw_data/` but not in `metadata.tsv`, or the reverse
- any question involves which test, model, reference level or threshold to use
- you are about to do anything this file does not cover

## Setting up a study

Pick a study name with no spaces, for example `smith261120`. That name must be identical in three places:

| Place                            | Example                            |
| -------------------------------- | ---------------------------------- |
| Study folder                     | `main/smith261120/`              |
| Config file                      | `config/config_smith261120.yaml` |
| `STUDY_NAME` inside the config | `STUDY_NAME: 'smith261120'`      |

If the name matches another study's, that study's results get overwritten. Check `ls main/` first.

**Raw reads** go in `main/<study>/raw_data/<sampleid>/`, one folder per sample. The folder name is the sample ID.

- NGS (Illumina V3-V4): each folder holds exactly two files, ending `_1.fq.gz`/`_2.fq.gz`, `_1.fastq.gz`/`_2.fastq.gz`, or `_R1.fastq.gz`/`_R2.fastq.gz`.
- TGS (PacBio full length): each folder holds exactly one read file.

**Metadata** is `main/<study>/metadata.tsv`, tab-separated.

- First column header is exactly `sampleid` (lowercase, no spaces). Values match the `raw_data/` folder names.
- Second column is the main grouping (usually `Group`).
- Optional `PrimaryOrder` (integers) and `PrimaryColor` (hex codes) set the plot order and colours of the second column.
- **A sample missing from `metadata.tsv` is dropped silently from every result.** Before running, check that every `raw_data/` folder has a metadata row. Confirm with the human that any missing ones are left out on purpose.

**Config:** copy `config/config_TEMPLATE.yaml` to `config/config_<study>.yaml` and fill it in. Valid combinations are `SEQUENCE_TYPE: 'NGS'` with `REGION: 'region_V3V4'`, or `SEQUENCE_TYPE: 'TGS'` with `REGION: 'full_length'`. List each metadata column to compare under `DESIGN.FACTORS`. Do not add `INTERACTIONS` or `COVARIATES` keys, because they cause an error.

## Running

From the repo root:

```bash
conda activate smk9
cd /srv/projects/16S-Snakemake-repo

# 1. Dry run. Read the job list and show it to the human.
scripts/run_snakemake.sh -n --cores all --sdm apptainer --configfile config/config_<study>.yaml

# 2. Real run, after the human approves.
scripts/run_snakemake.sh --cores all --sdm apptainer --configfile config/config_<study>.yaml
```

If the machine has SLURM set up and the human asks for a batch job:

```bash
sbatch --job-name=<study> scripts/slurm/submit_project.sbatch config/config_<study>.yaml
```

## Checking the result

A run is finished when Snakemake prints `steps (100%) done` and `main/<study>/visualisations_report.pdf` exists. Then report:

- the rarefaction depths used (`main/<study>/tables/*rarefy_depth.csv`)
- where the report and plots are (`visualisations_report.pdf`, `plots/`, `tables/`)

If a job fails, find its log under `main/<study>/logs/` (named after the rule) and read the end of the latest `.snakemake/log/*.log`. Quote the error to the human. Do not try fixes that break the hard rules above.

Do not interpret the biology or say whether results are "significant" beyond what the output tables state. That is the human's job.
