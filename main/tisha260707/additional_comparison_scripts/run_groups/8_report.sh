# report.html, report-standalone.html, report_figures.zip, then report.pdf (generator in the qiime2 container; PDF with the host python3 and Playwright).
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
args=(); for spec in "${COMPARISONS[@]}"; do args+=(--comparison "$spec"); done
light "report" in_sif "$QIIME" env GROUPS_STUDY_DIR="$GROUPS_STUDY_DIR" GROUPS_TITLE="$GROUPS_TITLE" GROUPS_LABELS="$GROUPS_LABELS" python3 "$SCRIPTS/G08_report.py" "${args[@]}"
light "report PDF" python3 "$SCRIPTS/8_report_to_pdf.py" "$C/report.html" "$C/report.pdf"
