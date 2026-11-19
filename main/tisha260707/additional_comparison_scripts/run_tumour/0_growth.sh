# Tumour growth records from "Tumor growth Exp 3.xlsx" (every caged mouse, days 6-30),
# then the growth-curve figure and the day 20 against day 30 volume check.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
light "growth records" python3 "$OWN/0_tumour_growth.py"
light "growth figure" in_sif "$QIIME" python3 "$OWN/0_plot_growth.py" --growth "$C/tumour_growth.tsv" --out "$F"
