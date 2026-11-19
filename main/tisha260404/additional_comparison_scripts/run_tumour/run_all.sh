#!/usr/bin/env bash
# tisha260404: gut microbiome against Day 25 tumour volume (log10 mm3, continuous), with
# Treatment as a covariate and cage as a random effect (MaAsLin3, alpha) or permutation
# block (PERMANOVA); every test is ~ Treatment + log10 volume. Volume is never cut into
# groups: spread is modelled per mouse, structural zeros are read against the arms, and
# the composition bars show each mouse in volume order. Steps, in order:
#   1 MaAsLin3 (taxa)   2 diversity   3 composition   4 structural zeros
#   5 PICRUSt2          6 PICRUSt2 tests   7 SCFA panels   8 report outputs
# Script names in ../ carry the number of the step that calls them.
#
# Run the standard pipeline first. Then, from anywhere:
#   bash run_all.sh [--dry-run] [--force] [--from N | --only N]
#   bash run_all.sh --record-metadata
#
# metadata_tumour.tsv is written by hand. Every step stops if metadata.tsv has
# changed since it was recorded. The MaAsLin3 and PICRUSt2 steps skip while their
# outputs are newer than their inputs; every other step always reruns.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh" --no-check
run_steps "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)" "$@"
