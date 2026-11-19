# PICRUSt2 for this report: MaAsLin3 per level (one at a time: memory grows with cores),
# PERMANOVA, ggpicrust2 figures and NSTI, and the inosine / isoferulic acid panels.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
for level in MetaCyc KO EC; do
    OUTS=("$T/PICRUSt2_${level}_maaslin3_rows.tsv" "$T/PICRUSt2_${level}_maaslin3_rows_summary.tsv")
    INS=("$T/samples_day17day25.tsv" "$P/pipeline" "$SCRIPTS/shared/S03_picrust2_maaslin3.R")
    heavy "MaAsLin3 $level" in_sif maaslin3-env Rscript "$SCRIPTS/shared/S03_picrust2_maaslin3.R" day17-day25 "$level"
done
light "PERMANOVA" in_sif ancombc2-env Rscript "$SCRIPTS/shared/S04_picrust2_permanova.R" day17-day25
light "ggpicrust2 figures and NSTI" in_sif ggpicrust2-env Rscript "$SCRIPTS/shared/S05_plot_picrust2.R" day17-day25
light "inosine and isoferulic acid panels" in_sif "$QIIME" python3 "$SCRIPTS/shared/S06_plot_picrust2_targets.py" day17-day25
