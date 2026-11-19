# PICRUSt2 per-feature tests (1_maaslin3.R, the taxa model and rules, one level at a
# time), whole-profile PERMANOVA, and the figures.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
PT="$T/picrust2"
light "PICRUSt2 MaAsLin3 inputs" in_sif "$QIIME" python3 "$SCRIPTS/6_prep_picrust2.py" \
    --picrust2 "$P" --meta "$MA/metadata.tsv" --out "$PT"
for level in MetaCyc EC KO; do
    OUTS=("$PT/$level/MaAsLin3_tumour_picrust2_rows.tsv" "$PT/$level/MaAsLin3_tumour_picrust2_summary.tsv")
    INS=("$P/pipeline" "$MA/metadata.tsv" "$SCRIPTS/1_maaslin3.R")
    heavy "MaAsLin3 $level" in_sif maaslin3-env Rscript "$SCRIPTS/1_maaslin3.R" \
        --in "$PT/$level" --counts counts.tsv --key feature_key.tsv --formula "$FORMULA" --terms "$TERMS" \
        --tag picrust2 --treatment-ref "$TREATMENT_REF" --min-samples 2
done
light "PICRUSt2 PERMANOVA" in_sif "$QIIME" Rscript "$SCRIPTS/6_picrust2_permanova.R" \
    --picrust2 "$P" --meta "$META" --out "$PT" --treatment-ref "$TREATMENT_REF"
light "PICRUSt2 figures" in_sif "$QIIME" python3 "$SCRIPTS/6_plot_picrust2.py" \
    --picrust2 "$P" --tables "$PT" --meta "$META" --out "$F"
