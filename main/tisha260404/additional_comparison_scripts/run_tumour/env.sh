# Paths for every step of tisha260404's tumour-volume analysis.
# Sourced by run_all.sh and by each step; stops unless metadata.tsv still matches
# the version metadata_tumour.tsv was made from (pass --no-check to skip that).
source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)/scripts/project_run_lib.sh"

S="$REPO/main/tisha260404"
SCRIPTS="$S/additional_comparison_scripts"
C="$S/comparison-tumour"
T="$C/tables" F="$C/figures" P="$C/picrust2" MA="$C/tables/maaslin3" DIV="$C/tables/diversity"

STUDY_META="$S/metadata.tsv"
META="$C/metadata_tumour.tsv"
BIOM="$S/tables/study-seqs.biom"
FNA="$S/tables/study-seqs.fna"
GG2_TAX="$S/tables/exported-taxonomy/Greengenes2_taxonomy.tsv"
QIIME=qiime2-2025.10-amplicon-core

# Read by the Python scripts (tumour_style.py): study folder, arms (reference first), volume label.
export TUMOUR_STUDY_DIR="$S" TUMOUR_ARMS="RS,RS+IR" TUMOUR_VOLUME_LABEL="Day 25 tumour volume"
TREATMENT_REF="RS"
# Day 25 tumour volume, log10 mm3 (MaAsLin3 standardises it: per SD).
TUMOUR="log10_volume"
TERMS="TreatmentRS+IR,log10_volume"
FORMULA="~ Treatment + log10_volume + log10_reads + (1|Cage)"

[ "${1:-}" = "--no-check" ] || check_metadata "$META" "$STUDY_META"
