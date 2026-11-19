# Composition barplots by group, one per rank (S01, shared with run_day17_day25/).
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
for level in Kingdom Phylum Class Order Family Genus Species; do
    o="$F/taxa_factorial_Greengenes2_$level"
    light "taxa barplot $level" in_sif "$QIIME" python3 "$SCRIPTS/shared/S01_plot_taxa_barplot.py" \
        --table-biom "$BIOM" --taxonomy-tsv "$GG2_TAX" --metadata-tsv "$META" --db Greengenes2 --level "$level" \
        --factor Group --group-order Control IFA Inosine IR IFA+IR Inosine+IR --title "Treatment × radiation, Day 17" \
        --output-samples-svg "${o}_samples.svg" --output-samples-png "${o}_samples.png" \
        --output-groups-svg "${o}_groups.svg" --output-groups-png "${o}_groups.png"
done
