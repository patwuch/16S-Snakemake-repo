# Structural zeros: taxa absent from a whole treatment arm,
# described on raw relative abundance, not tested. Then the presence dot map.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
light "structural zeros" in_sif "$QIIME" python3 "$SCRIPTS/4_structural_zeros.py" \
    --in "$MA" --tables "$T" --figures "$F" --min-samples 5
