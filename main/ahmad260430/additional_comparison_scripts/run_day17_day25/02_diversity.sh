# Diversity statistics over both arms, then the beta-diversity figures.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
light "diversity tests" in_sif "$QIIME" python3 "$SCRIPTS/run_day17_day25/D02a_run_diversity_day17_day25.py" "$C"
light "beta figures" in_sif "$QIIME" python3 "$SCRIPTS/run_day17_day25/D02b_plot_beta_day17_day25.py"
