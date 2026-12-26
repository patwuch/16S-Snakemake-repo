# Alpha, PCoA, MaAsLin3 and PICRUSt2 figures; SCFA/formate tables.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
run() { light "figures, $1" in_sif "$QIIME" python3 "$SCRIPTS/G06_figures.py" --dir "$C/$1" --levels "$3"; }
each_comparison run

# Heat tree of each comparison's MaAsLin3 abundance coefficients, structural zeros ringed.
colour() { tr ';' '\n' <<< "${HEATTREE_COLOURS:+$HEATTREE_COLOURS;}$GROUPS_COLOURS" | sed -n "s/^$1=//p" | head -1; }
label()  { tr ';' '\n' <<< "$GROUPS_LABELS" | sed -n "s/^$1=//p"; }
tree() {
    local lo=${3%,*} hi=${3#*,}
    light "heat tree, $1" in_sif metacoder-env Rscript "$SCRIPTS/heat_tree.R" \
        --rows "$C/$1/tables/maaslin3_taxa_rows.tsv" --sz "$C/$1/tables/structural_zeros.tsv" \
        --pos "$hi" --neg "$lo" --pos-colour "$(colour "$hi")" --neg-colour "$(colour "$lo")" \
        --title "$(label "$1"): $lo vs $hi" --scale "log2 change in share (MaAsLin3)" \
        --out "$C/$1/figures/taxa_heattree"
}
each_comparison tree

# Presence dot map (main figure 6): mice carrying each taxon and its mean share, by group.
dots() { light "presence dots, $1" in_sif "$QIIME" python3 "$SCRIPTS/G09_presence_dots.py" --dir "$C/$1" --inputs "$C/inputs/taxa" --levels "$3"; }
each_comparison dots
