#!/usr/bin/env bash
# Grouped report (her High/Low and treatment comparisons), beside the tumour-volume report
# in comparison-tumour/. Plain two-group tests: no cage term, no leave-one-out or other
# checks. Steps:
#   1 comparison metadata   2 diversity   3 MaAsLin3 (taxa)   4 PICRUSt2 tests
#   5 composition   6 structural zeros   7 figures (incl. heat trees)   8 report outputs
# Shared scripts are tisha260404/additional_comparison_scripts/G*.
#
#   bash run_all.sh [--dry-run] [--from N | --only N]
#   bash run_all.sh --record-metadata
# metadata_groups.tsv is written by hand; every step stops if metadata.tsv has changed
# since it was recorded.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh" --no-check
run_steps "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)" "$@"
