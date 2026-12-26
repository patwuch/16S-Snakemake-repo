# MaAsLin3 on the Greengenes2 species table against the day 30 tumour volume,
# Treatment and depth adjusted, cage as a random intercept, with leave-one-mouse-out refits.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"

OUTS=("$MA/counts_Greengenes2.tsv" "$MA/feature_key.tsv" "$MA/metadata.tsv")
INS=("$BIOM" "$GG2_TAX" "$META" "$SCRIPTS/1_prep_maaslin3.R" "$SCRIPTS/tumour_common.R")
heavy "MaAsLin3 input tables" in_sif "$QIIME" Rscript "$SCRIPTS/1_prep_maaslin3.R" \
    --biom "$BIOM" --taxonomy "$GG2_TAX" --meta "$META" --out "$MA"

INS=("$MA/counts_Greengenes2.tsv" "$MA/metadata.tsv" "$SCRIPTS/1_maaslin3.R" "$SCRIPTS/tumour_common.R")
OUTS=("$MA/MaAsLin3_tumour_volume_rows.tsv" "$MA/MaAsLin3_tumour_volume_summary.tsv")
heavy "MaAsLin3 fit" in_sif maaslin3-env Rscript "$SCRIPTS/1_maaslin3.R" \
    --in "$MA" --formula "$FORMULA" --terms "$TERMS" --tag volume --treatment-ref "$TREATMENT_REF" --min-samples 2

light "MaAsLin3 figures" in_sif "$QIIME" python3 "$SCRIPTS/1_plot_maaslin3.py" --in "$MA" --out "$F" --tag volume

# Heat tree of the volume coefficient (abundance model), every fitted taxon in its taxonomy.
light "MaAsLin3 heat tree" in_sif metacoder-env Rscript "$SCRIPTS/heat_tree.R" \
    --rows "$MA/MaAsLin3_tumour_volume_rows.tsv" --term log10_volume \
    --pos "larger tumours" --neg "smaller tumours" --pos-colour "#7b3294" --neg-colour "#e08214" \
    --title "Tumour volume: MaAsLin3 abundance coefficient" \
    --scale "log2 change in share per SD of log10 volume" --out "$F/MaAsLin3_tumour_volume_heattree"
