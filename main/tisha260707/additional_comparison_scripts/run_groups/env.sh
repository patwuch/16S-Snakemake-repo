source "$(cd "$(dirname "${BASH_SOURCE[0]}")/../../../.." && pwd)/scripts/project_run_lib.sh"

# tisha260707 (Experiment 3), grouped report. Comparisons, as name|column|levels (reference
# first)|subset: tumour group over all 16 mice (her workbook labels), and treatment.
S="$REPO/main/tisha260707"
SCRIPTS="$REPO/main/tisha260404/additional_comparison_scripts"
C="$S/comparison-groups"
STUDY_META="$S/metadata.tsv"
META="$C/metadata_groups.tsv"
BIOM="$S/tables/study-seqs.biom"
GG2_TAX="$S/tables/exported-taxonomy/Greengenes2_taxonomy.tsv"
PIC="$S/comparison-tumour/picrust2"
QIIME=qiime2-2025.10-amplicon-core
COMPARISONS=("tumour|TumourGroup|Low,High|" "treatment|Treatment|RS+IR,RS+BP+IR|")
export GROUPS_STUDY_DIR="$S" GROUPS_TITLE="Experiment 3"
export GROUPS_LABELS="tumour=Tumour group;treatment=Treatment"
export GROUPS_COLOURS="Low=#3b6fb6;High=#c8553d;RS+IR=#9c4a1a;RS+BP+IR=#2f5fb3"

# Calls fn name column levels subset for every comparison.
each_comparison() {
    local spec name col levels subset
    for spec in "${COMPARISONS[@]}"; do
        IFS='|' read -r name col levels subset <<< "$spec"
        "$1" "$name" "$col" "$levels" "$subset"
    done
}

[ "${1:-}" = "--no-check" ] || check_metadata "$META" "$STUDY_META"
