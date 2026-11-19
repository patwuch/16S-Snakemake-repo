# PICRUSt2 2.6 from the ASV sequences and counts (SEPP placement, hours), shared with the
# Day 17 / Day 25 report. S02_run_picrust2.sh refuses to overwrite; move picrust2/ aside to redo it.
source "$(dirname "${BASH_SOURCE[0]}")/env.sh"
LOG_DIR="$P/logs"   # shared by both reports, so logged beside its outputs
OUTS=("$P/pipeline" "$P/described")
INS=("$FNA" "$BIOM")
heavy "PICRUSt2" bash "$SCRIPTS/shared/S02_run_picrust2.sh" 8
