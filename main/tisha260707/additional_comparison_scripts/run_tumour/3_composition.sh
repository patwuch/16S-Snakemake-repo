# Composition barplots, one per rank: each mouse, ordered by day 30 tumour volume
# within its arm (volume printed under its ID), and the two arms' means.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
SORTED_META="$T/metadata_by_volume.tsv"
by_volume() {
    printf 'sampleid\tTreatment\tTumourVolume\tVolumeLabel\n'
    awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next}
                {printf "%s\t%s\t%s\t%.0f mm³\n", $1, $c["Treatment"], $c["TumourVolume"], $c["TumourVolume"]}' "$META" |
        sort -t$'\t' -k3,3g
}
light "samples by volume" eval 'by_volume > "$SORTED_META"'
for level in Kingdom Phylum Class Order Family Genus Species; do
    o="$F/taxa_tumour_Greengenes2_$level"
    light "taxa barplot $level" in_sif "$QIIME" python3 "$SCRIPTS/3_taxa_barplot.py" \
        --table-biom "$BIOM" --taxonomy-tsv "$GG2_TAX" --metadata-tsv "$SORTED_META" --db Greengenes2 --level "$level" \
        --factor Treatment --group-order RS+IR RS+BP+IR --title "Each mouse, by day 30 tumour volume" \
        --sample-label-col VolumeLabel --sort-col TumourVolume \
        --output-samples-svg "${o}_samples.svg" --output-samples-png "${o}_samples.png" \
        --output-groups-svg "${o}_groups.svg" --output-groups-png "${o}_groups.png"
done
