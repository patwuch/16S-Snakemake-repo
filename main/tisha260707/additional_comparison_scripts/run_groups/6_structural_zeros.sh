# Taxa missing from a whole group (descriptive, not tested).
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
run() { light "structural zeros, $1" in_sif "$QIIME" python3 "$SCRIPTS/G05_structural_zeros.py" \
    --in "$C/inputs/taxa" --meta "$C/$1/metadata.tsv" --levels "$3" --out "$C/$1/tables/structural_zeros.tsv"; }
each_comparison run
