# Relative-abundance bars, per mouse and per group mean, Phylum to Species (Greengenes2).
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
run() {
    local level o
    for level in Phylum Class Order Family Genus Species; do
        o="$C/$1/figures/taxa_$level"
        light "taxa barplot $level, $1" in_sif "$QIIME" python3 "$SCRIPTS/3_taxa_barplot.py" \
            --table-biom "$BIOM" --taxonomy-tsv "$GG2_TAX" --metadata-tsv "$C/$1/metadata.tsv" --db Greengenes2 \
            --level "$level" --factor Group --group-order ${3//,/ } --title "Each mouse, by group" \
            --sort-col TumourVolume \
            --output-samples-svg "${o}_samples.svg" --output-samples-png "${o}_samples.png" \
            --output-groups-svg "${o}_groups.svg" --output-groups-png "${o}_groups.png"
    done
}
each_comparison run
