# Paths for every step of tisha260707's tumour-volume analysis.
# Sourced by run_all.sh and by each step; stops unless metadata.tsv still matches
# the version metadata_tumour.tsv was made from (pass --no-check to skip that).
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)/scripts/project_run_lib.sh"

S="$REPO/main/tisha260707"
# The scripts are shared with tisha260404 and take every path as an argument or from
# the TUMOUR_* settings below. Step 0's growth scripts are this study's own.
SCRIPTS="$REPO/main/tisha260404/additional_comparison_scripts"
OWN="$S/additional_comparison_scripts"
C="$S/comparison-tumour"
T="$C/tables" F="$C/figures" P="$C/picrust2" MA="$C/tables/maaslin3" DIV="$C/tables/diversity"

STUDY_META="$S/metadata.tsv"
META="$C/metadata_tumour.tsv"
BIOM="$S/tables/study-seqs.biom"
FNA="$S/tables/study-seqs.fna"
GG2_TAX="$S/tables/exported-taxonomy/Greengenes2_taxonomy.tsv"
QIIME=qiime2-2025.10-amplicon-core

# Read by the Python scripts (tumour_style.py): study folder, arms (reference first), volume label.
export TUMOUR_STUDY_DIR="$S" TUMOUR_ARMS="RS+IR,RS+BP+IR" TUMOUR_VOLUME_LABEL="Day 30 tumour volume"
TREATMENT_REF="RS+IR"
# Day 30 (final) tumour volume, log10 mm3 (MaAsLin3 standardises it: per SD).
TUMOUR="log10_volume"
TERMS="TreatmentRS+BP+IR,log10_volume"
FORMULA="~ Treatment + log10_volume + log10_reads + (1|Cage)"
# PICRUSt2 per-arm volume slopes (step 6, a check): same terms, slope free to differ by arm.
SLOPE_FORMULA="~ Treatment * log10_volume + log10_reads + (1|Cage)"

[ "${1:-}" = "--no-check" ] || check_metadata "$META" "$STUDY_META"
