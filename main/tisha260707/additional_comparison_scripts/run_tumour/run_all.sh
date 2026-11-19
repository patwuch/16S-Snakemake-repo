#!/usr/bin/env bash
# tisha260707: gut microbiome on day 20 against the final (day 30) tumour volume (log10 mm3,
# continuous), with Treatment as a covariate and cage as a random effect (MaAsLin3, alpha,
# spread) or permutation block (PERMANOVA); every test is ~ Treatment + log10 volume. Volume
# is never cut into groups. Steps, in order:
#   0 growth records    1 MaAsLin3 (taxa)   2 diversity   3 composition   4 structural zeros
#   5 PICRUSt2          6 PICRUSt2 tests    7 SCFA panels 8 report outputs
# Steps 1-8 call tisha260404's scripts; step 0's are in ../ here.
#
# Run the standard pipeline first. Then, from anywhere:
#   bash run_all.sh [--dry-run] [--force] [--from N | --only N]
#   bash run_all.sh --record-metadata
#
# metadata_tumour.tsv is written by hand from comparison-tumour/tumour_growth.tsv (step 0).
# Every step stops if metadata.tsv has changed since it was recorded. The MaAsLin3 and
# PICRUSt2 steps skip while their outputs are newer than their inputs; every other step
# always reruns.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh" --no-check
run_steps "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)" "$@"
