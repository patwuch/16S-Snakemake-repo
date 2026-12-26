# One metadata table per comparison, from the hand-made metadata_groups.tsv.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
args=(); for spec in "${COMPARISONS[@]}"; do args+=(--comparison "$spec"); done
light "comparison metadata" python3 "$SCRIPTS/G01_split.py" --meta "$META" --out "$C" "${args[@]}"
