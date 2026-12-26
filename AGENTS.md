# Instructions for AI agents running this pipeline

This repo runs a QIIME 2-based 16S rRNA amplicon pipeline (QIIME 2, LEfSe, PICRUSt2) with Snakemake and Apptainer containers. Unless told otherwise, your job is to **run the standard pipeline for one study** and report what happened. You are not expected to choose statistical methods or change the pipeline. When in doubt, stop and ask the human. Scripts that are not meant to be used globally, and artefacts that belong to a single analysis project, must stay STRICTLY within that project folder, a.k.a. `/srv/projects/16S-Snakemake-repo/main/{project_name}`. If you are an agent asked to conduct analysis specific to a single project and you recognise that the analysis does not apply to other studies, you are FORBIDDEN to add any new scripts to /srv/projects/16S-Snakemake-repo/scripts. Instead, check with the user and implore them to store those scripts in the project specific folder within /srv/projects/16S-Snakemake-repo/main unless they are 100% sure what they are doing.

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
- the platform is not clear from the files in `raw_data/`, or the read file names do not match that platform's row in the table below
- `raw_data/` mixes sequencing runs, or `ont_inventory` fails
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

| `PLATFORM` | `SEQUENCE_TYPE` | `REGION` | Each `raw_data/<sampleid>/` folder holds | Rules file |
|---|---|---|---|---|
| `Illumina` | `NGS` | `region_V3V4` | exactly two files, ending `_1.fq.gz`/`_2.fq.gz`, `_1.fastq.gz`/`_2.fastq.gz`, or `_R1.fastq.gz`/`_R2.fastq.gz` | `NGS.smk` |
| `Element` | `NGS` | `region_V3V4` | same as Illumina | `NGS.smk` |
| `PacBio` | `TGS` | `full_length` | exactly one read file | `PacBio.smk` |
| `ONT` | `TGS` | `full_length` | any number of MinKNOW pass chunks (`*.fastq` or `*.fastq.gz`), already basecalled and demultiplexed | `ONT.smk` |

Every rules file ends at `table-dada2.qza`, `rep-seqs-dada2.qza` and `dada2-stats.qza`. From there on, all platforms share the same rules (`feature_table.smk`, then taxonomy, diversity, LEfSe and PICRUSt2). When a job fails, this tells you whether to look in the platform's file or in the shared part.

Check the read file names before the first run. Paired files with other endings (for example bcl-convert's `_R1_001.fastq.gz`) are not recognised and the run stops. Do not rename read files: tell the human. Loose files at the top of `raw_data/` (run reports, stats tables) are ignored.

**Metadata** is `main/<study>/metadata.tsv`, tab-separated.

- First column header is exactly `sampleid` (lowercase, no spaces). Values match the `raw_data/` folder names.
- Second column is the main grouping (usually `Group`).
- Optional `PrimaryOrder` (integers) and `PrimaryColor` (hex codes) set the plot order and colours of the second column.
- **A sample missing from `metadata.tsv` is dropped silently from every result.** Before running, check that every `raw_data/` folder has a metadata row. Confirm with the human that any missing ones are left out on purpose.

**Dropping samples after denoising is by design.** Everything up to `table-dada2.qza` uses every folder in `raw_data/`, whatever `metadata.tsv` says. `filter_table_to_metadata` is the first rule that reads `metadata.tsv`, and it drops the samples that have no row. This lets a human keep every sample of a sequencing run for denoising, which needs as many samples as possible, and still analyse only some of them. To do that, the human saves the full file as `metadata_full.tsv` and removes rows from `metadata.tsv`. Only `filter_table_to_metadata` and the rules after it rerun. Never remove rows yourself: which samples to analyse is the human's decision.

Why the whole run matters, by platform:

| Platform | What uses all samples before the filter |
|---|---|
| Illumina, Element (`NGS.smk`) | DADA2 learns one error model from all samples; the truncation lengths are chosen from all samples' quality profiles |
| PacBio (`PacBio.smk`) | DADA2 (`denoise-ccs`) learns one error model from all samples |
| ONT, OTU branch (`ONT.smk`) | OTUs are clustered from reads pooled across all samples, so the OTU set itself depends on which samples are in `raw_data/` |
| ONT, Emu branch (`ont_taxa`) | Nothing: Emu classifies each sample on its own. **`tables/emu/` is not filtered by `metadata.tsv`** and lists every `raw_data/` sample |

Because the error model assumes reads from one run, tell the human if `raw_data/` mixes sequencing runs, for example after a top-up sequencing. For ONT, `tables/ont_inventory_samples.tsv` flags samples sequenced on more than one run.

**Config:** copy `config/config_TEMPLATE.yaml` to `config/config_<study>.yaml` and fill it in. Set `SEQUENCE_TYPE`, `PLATFORM` and `REGION` to one row of the table above. Always set `PLATFORM` in a new config: if it is missing, the pipeline assumes Illumina (NGS) or PacBio (TGS) and only prints a warning. Do not add `PLATFORM` to an existing study's config without asking. List each metadata column to compare under `DESIGN.FACTORS`. Do not add `INTERACTIONS` or `COVARIATES` keys, because they cause an error.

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

## ONT studies

ONT runs in two branches:

| Branch | Target | Status | Output |
|---|---|---|---|
| A: Emu abundance | `ont_taxa` | working | `tables/emu/emu_{species,genus}_{counts,relative}.tsv`, read-level profiles per sample |
| B: OTUs | `ont_otus`, or no target | **draft** | `table-dada2.qza` / `rep-seqs-dada2.qza` from consensus OTUs, then the full shared pipeline |

A run with no target goes through Branch B, so taxonomy, diversity, LEfSe and PICRUSt2 on ONT data rest on the draft. **On ONT, run `ont_taxa` unless the human explicitly asks for the full pipeline.** Put the target right after `--cores N`. Placed later, `--sdm` or `--configfile` swallows it:

```bash
scripts/run_snakemake.sh -n --cores all ont_taxa --sdm apptainer --configfile config/config_<study>.yaml
```

- `ont_inventory` runs first and checks every chunk. If it fails (corrupt file, malformed header, duplicate read IDs), stop and quote the error. Do not move or remove chunks to make it pass. Its table `tables/ont_inventory_samples.tsv` also flags samples sequenced on more than one run and samples missing from `metadata.tsv`. Report those to the human.
- The Emu database defaults to `reference/Emu/emu_default/emu`. The `ONT_*` and `EMU_DB` settings are not in the template; their defaults are listed in the header of `rules/ONT.smk`. The Branch B values are placeholders still to be decided. Do not change any of them without asking.
- `rules/ONT_otu.draft.smk` is not part of the pipeline. Never include it, adopt it or copy rules from it.
- `tables/emu/` is not filtered by `metadata.tsv` (see the metadata section above).

## Checking the result

A run is finished when Snakemake prints `steps (100%) done` and `main/<study>/visualisations_report.pdf` exists. An ONT `ont_taxa` run makes no report: it is finished when the four `tables/emu/*.tsv` files exist. Then report:

- the rarefaction depths used (`main/<study>/tables/*rarefy_depth.csv`)
- where the report and plots are (`visualisations_report.pdf`, `plots/`, `tables/`)

If a job fails, find its log under `main/<study>/logs/` (named after the rule) and read the end of the latest `.snakemake/log/*.log`. Quote the error to the human. Do not try fixes that break the hard rules above.

Do not interpret the biology or say whether results are "significant" beyond what the output tables state. That is the human's job.

## Per-study comparisons

When a human asks for per-study analysis under `main/<study>/additional_comparison_scripts/`, the comparisons it makes are listed in one file, `comparisons.tsv` in that folder. Scripts read their comparisons from that file. Never hard-code a comparison, a reference group or an "X vs Y" label in a script, a figure or a report check.

`comparisons.tsv` is tab-separated, one row per comparison:

| Column | Required | Meaning |
|---|---|---|
| `key` | yes | short ID used in file names and code, e.g. `ctrl_ir` |
| `label` | yes | how reports and figures name it: reference first, e.g. `Ctrl vs IR` |
| `description` | yes | one plain sentence, e.g. `untreated vs standard of care` |
| `column` | no | metadata column compared; empty means the main grouping column (the second column of `metadata.tsv`) |
| `ref` | for pairs | reference level |
| `treat` | for pairs | compared level; effects are signed so that a higher value in `treat` is positive |
| `subset` | no | `COLUMN=VALUE` to compare within part of the samples only; empty means all samples |

A row that is not a pair (an interaction term, a trend) leaves `ref` and `treat` empty and says what it tests in `description`. Example: `main/reza250909/additional_comparison_scripts/comparisons.tsv`.

- Which comparisons to make and which level is the reference are the human's decisions. Do not add, remove or reorder rows, or swap `ref` and `treat`, without being asked.
- The file is committed to git. `.gitignore` excludes `*.tsv` but makes an exception for this file name.
- ahmad260430 and tisha251224 still hard-code their comparisons in many scripts, and tisha260404 and tisha260707 list them in `run_groups/env.sh`. When a human asks to change the comparisons of one of these studies, suggest moving them to `comparisons.tsv` first, and do it only if the human agrees.
