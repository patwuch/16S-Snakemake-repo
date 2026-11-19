# Alpha (mixed model, cage random intercept), beta (PERMANOVA within cage) and spread
# (distance from the fitted position, mixed model) against tumour volume, then the figures.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
light "diversity tests" in_sif "$QIIME" Rscript "$SCRIPTS/2_diversity.R" \
    --study "$S" --meta "$META" --out "$DIV" --treatment-ref "$TREATMENT_REF" --tumour "$TUMOUR"
light "diversity figures" in_sif "$QIIME" python3 "$SCRIPTS/2_plot_diversity.py" --div "$DIV" --out "$F"
