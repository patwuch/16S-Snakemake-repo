# Short-chain fatty acid and formate panels: the curated acetate, formate, propionate and
# butyrate features (picrust2_scfa_lists.py) against the PICRUSt2 MaAsLin3 rows.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
light "SCFA and formate panels" in_sif "$QIIME" python3 "$SCRIPTS/7_picrust2_targets.py" --tables "$T" --figures "$F"
