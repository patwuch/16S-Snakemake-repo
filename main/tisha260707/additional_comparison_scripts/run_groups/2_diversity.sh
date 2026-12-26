# Alpha (Welch t-test, BH over metrics) and beta (PERMANOVA + PERMDISP, free permutations).
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
run() { light "diversity, $1" in_sif "$QIIME" Rscript "$SCRIPTS/G02_diversity.R" \
    --study "$S" --meta "$C/$1/metadata.tsv" --levels "$3" --out "$C/$1/tables"; }
each_comparison run
