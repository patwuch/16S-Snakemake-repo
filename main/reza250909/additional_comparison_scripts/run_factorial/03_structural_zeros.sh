# Structural zeros: the descriptive tables the report quotes, from the taxa split in
# MaAsLin3's rows table (step 01). Its Fisher tests are written but not quoted.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
light "structural zeros" in_sif qiime2-2025.10-amplicon-core python3 "$SCRIPTS/structural_zeros.py"
