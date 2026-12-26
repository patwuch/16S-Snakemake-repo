# PICRUSt2 (predictions from comparison-tumour/picrust2, unchanged): whole-profile
# PERMANOVA + PERMDISP, then MaAsLin3 ~ Group per feature in each database.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
IN="$C/inputs/picrust2"
light "PICRUSt2 input tables" in_sif "$QIIME" python3 "$SCRIPTS/6_prep_picrust2.py" \
    --picrust2 "$PIC" --meta "$C/inputs/taxa/metadata.tsv" --out "$IN"
run() {
    light "PICRUSt2 whole profile, $1" in_sif "$QIIME" Rscript "$SCRIPTS/G04_picrust2_beta.R" \
        --in "$IN" --meta "$C/$1/metadata.tsv" --levels "$3" --out "$C/$1/tables"
    local db
    for db in MetaCyc EC KO; do
        light "MaAsLin3 $db, $1" in_sif maaslin3-env Rscript "$SCRIPTS/G03_maaslin3.R" \
            --in "$IN/$db" --counts counts.tsv --key feature_key.tsv \
            --meta "$C/$1/metadata.tsv" --levels "$3" --out "$C/$1/tables/maaslin3_picrust2_$db"
    done
}
each_comparison run
