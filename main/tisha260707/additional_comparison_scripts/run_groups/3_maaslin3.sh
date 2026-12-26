# MaAsLin3 ~ Group on the Greengenes2 species table.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
IN="$C/inputs/taxa"
light "MaAsLin3 input tables" in_sif "$QIIME" Rscript "$SCRIPTS/1_prep_maaslin3.R" \
    --biom "$BIOM" --taxonomy "$GG2_TAX" --meta "$META" --out "$IN"
run() { light "MaAsLin3 taxa, $1" in_sif maaslin3-env Rscript "$SCRIPTS/G03_maaslin3.R" \
    --in "$IN" --counts counts_Greengenes2.tsv --key feature_key.tsv \
    --meta "$C/$1/metadata.tsv" --levels "$3" --out "$C/$1/tables/maaslin3_taxa"; }
each_comparison run
