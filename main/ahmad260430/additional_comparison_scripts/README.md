# ahmad260430 analysis scripts

Each script has an ID: a letter for the runner that runs it, then the step number, then a letter for
its order within that step. The reports cite scripts by ID ("script F02c"). The ID starts the file
name, so `ls */F02c_*` finds it.

| Letter | Folder | Runs in |
|---|---|---|
| F | `run_factorial/` | the Treatment × Radiation factorial report (Day 17) |
| D | `run_day17_day25/` | the Day 17 vs Day 25 report (IFA and IFA+IR arms) |
| S | `shared/` | both reports; the step file passes `factorial` or `day17-day25` |

To run everything after the standard pipeline: `bash run_factorial/run_all.sh` or
`bash run_day17_day25/run_all.sh` (options: `--dry-run`, `--force`, `--from NN`, `--only NN`,
`--record-metadata`). Each runner runs its `NN_*.sh` step files in order. The helpers they use are
in `scripts/project_run_lib.sh`.

Other folders:

- `lib/`: code that scripts import or source. Nothing in it runs on its own, so nothing in it is
  numbered. Python scripts load another numbered script with `load("F04b")` from `lib/numbered.py`,
  because a file name that starts with an ID cannot be imported with `import`.
- `misc/`: the LEfSe figure bundle (`lefse_greengenes2_figures/`). It is in neither report, so it has
  no runner and no IDs.
- `retired/`: scripts no runner uses any more, kept as they were. Some no longer run as they are,
  because the code they imported has moved.

## Logs

Each script call writes its output to `<report folder>/logs/<ID>_<label>.log`, for example
`comparison-Treatment-x-Radiation-factorial/logs/F02c_maaslin3-rows.log`. Each run replaces the file.
A heavy step that skips leaves its log alone, so the log always comes from the run that made the
outputs. `logs/run_all.log` lists which steps ran and which were skipped in the latest run.

The PICRUSt2 run (S02) serves both reports, so it logs to `picrust2/logs/`. Logs from before
2026-11-11 (manual runs) are in `picrust2/logs/legacy/` and
`comparison-Treatment-x-Radiation-factorial/logs/legacy/`.

## Factorial report (`run_factorial/`)

| ID | Script | What it does |
|---|---|---|
| F01a | `F01a_export_counts.R` | Day 17 species counts at prevalence 6 and 12, and the taxon lists (tested; absent from a cell). Runs with `--export-only`; its ANCOM-BC2 fit is retired. |
| F02a | `F02a_prep_maaslin3_input.R` | MaAsLin3 input tables (counts, feature key, metadata) |
| F02b | `F02b_check_maaslin3_median.R` | MaAsLin3 median-assumption check at ≥ 3 and ≥ 6 mice |
| F02c | `F02c_run_maaslin3_rows.R` | MaAsLin3 on every report row, with leave-one-mouse-out refits |
| F02d | `F02d_run_limma_rows.R` | limma check of the MaAsLin3 abundance calls |
| F02e | `F02e_calibrate_shuffle.R` | MaAsLin3 and limma on 200 label shuffles |
| F02f | `F02f_plot_maaslin3_factorial.py` | Abundance heatmaps, forest plots, presence dot maps |
| F03a | `F03a_structural_zeros.py` | Structural-zero presence tables |
| F03b | `F03b_structural_zero_evidence.py` | Read-depth calibration of the structural zeros |
| F04a | `F04a_run_diversity_factorial.R` | Alpha and beta diversity tests |
| F04b | `F04b_plot_diversity_factorial.py` | Diversity figures |
| F04c | `F04c_check_beta_factorial.py` | Checks the Beta diversity section against its tables |
| — | step 05 | Composition barplots: S01 |
| — | steps 06–07 | PICRUSt2: S02–S06 |
| F08a | `F08a_check_report_factorial.py` | Checks every number the report quotes (run by S07) |
| — | step 08 | Report outputs: S07–S09 |

## Day 17 vs Day 25 report (`run_day17_day25/`)

| ID | Script | What it does |
|---|---|---|
| D01a | `D01a_build_subset_metadata.py` | Each arm's Day 17 and Day 25 samples |
| D01b | `D01b_plot_diversity.py` | Alpha diversity by day, per arm |
| — | step 01 | Composition barplots per arm: S01 |
| D02a | `D02a_run_diversity_day17_day25.py` | Diversity tests over both arms |
| D02b | `D02b_plot_beta_day17_day25.py` | Beta diversity figures |
| D03a | `D03a_export_counts_day17_day25.R` | Collapsed count table and sample table |
| D03b | `D03b_run_maaslin3_day17_day25.R` | MaAsLin3, `~ Timepoint * Arm + reads + strata(MouseID)` |
| D04a | `D04a_structural_zeros_day17_day25.py` | Structural zeros; writes `metadata_joint_cells.tsv` |
| D04b | `D04b_plot_presence_day17_day25.py` | Presence dot map |
| D04c | `D04c_plot_maaslin3_day17_day25.py` | MaAsLin3 heatmaps and forest plots |
| — | steps 05–06 | PICRUSt2: S02–S06 |
| D07a | `D07a_check_report_day17_day25.py` | Checks every number the report quotes (run by S07) |
| — | step 07 | Report outputs: S07–S09 |

## Shared (`shared/`)

| ID | Script | What it does |
|---|---|---|
| S01 | `S01_plot_taxa_barplot.py` | Composition barplots per rank (`--title` sets the figure title) |
| S02 | `S02_run_picrust2.sh` | PICRUSt2 2.6 on all 32 samples (hours; refuses to overwrite `picrust2/`) |
| S03 | `S03_picrust2_maaslin3.R` | MaAsLin3 per PICRUSt2 level (MetaCyc, KO, EC) |
| S04 | `S04_picrust2_permanova.R` | PERMANOVA on each PICRUSt2 level |
| S05 | `S05_plot_picrust2.R` | ggpicrust2 figures and NSTI |
| S06 | `S06_plot_picrust2_targets.py` | Inosine and isoferulic acid panels |
| S07 | `S07_build_report_outputs.py` | Runs the report checker, then S08, the standalone HTML, the share zip and S09 |
| S08 | `S08_make_report_figures_zip.py` | `report_figures.zip` (factorial report only) |
| S09 | `S09_report_to_pdf.py` | `report.pdf`, every panel view shown (host Python, Playwright) |

## misc/: LEfSe figures

These scripts run by hand inside the LEfSe container, from the repo root:

    apptainer exec --home "$PWD" containers/lefse_MicrobiomeMarker-r-env.sif \
        python3 main/ahmad260430/additional_comparison_scripts/misc/plot_lefse_day17_views.py

`plot_lefse_day17_views.py` writes the six-group Day 17 views to `comparison-day17-six-group/`.
`plot_lefse_day17day25_joint.py` writes the IFA+IR four-cell views to `comparison-day17-day25/`.
Both run LEfSe through `run_lefse_huttenhower.py` and draw with `lefse_views.py`.
