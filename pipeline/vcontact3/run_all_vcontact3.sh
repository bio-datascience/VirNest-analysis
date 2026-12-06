#!/usr/bin/env bash
# run_all_vcontact3.sh
#
# Runs the FULL vConTACT3 exploratory analysis suite (the same downstream
# analyses VirNest/VirNest-MG receive), across all four datasets, in one
# reproducible batch:
#   - IBD  : SLC+trac prediction  + 3-method differential abundance
#   - CRC  : SLC+trac prediction  + 3-method differential abundance
#   - FullGenome : ARI/AMI clustering accuracy vs known taxonomy (genus+family)
#   - CAMISIM600 : ARI/AMI clustering accuracy vs known taxonomy (genus+family)
#
# Each step reuses the shared paper_code loaders/CV so the numbers are directly
# comparable to the VirNest/vConTACT2 results. Same train/test CV split.
# Kept OUT of paper_code (exploratory) until the comparison is folded into the
# manuscript. Logs per step; continues on error so one failure doesn't abort all.
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
LOG="$HERE/run_all_vcontact3.log"
: > "$LOG"
run() { echo "########## $1 ##########" | tee -a "$LOG"; shift; ( "$@" ) >>"$LOG" 2>&1 || echo "  [WARN] step failed (continuing)" | tee -a "$LOG"; }

run "IBD prediction"        Rscript "$HERE/ibd/run_vcontact3_prediction_ibd.R"
run "IBD differential abundance" Rscript "$HERE/ibd/run_vcontact3_da_ibd.R"
run "CRC prediction"        Rscript "$HERE/crc/run_vcontact3_prediction_crc.R"
run "CRC differential abundance" Rscript "$HERE/crc/run_vcontact3_da_crc.R"
run "FullGenome ARI/AMI"    python3 "$HERE/fullgenome/evaluate_vcontact3_fullgenome.py"
run "CAMISIM600 ARI/AMI"    python3 "$HERE/camisim600/evaluate_vcontact3_camisim600.py"

echo "########## ALL vConTACT3 ANALYSES DONE ##########" | tee -a "$LOG"
echo "Comparison CSVs:" | tee -a "$LOG"
ls "$HERE"/*/{auc_comparison,da_comparison,ari_ami_comparison}_*.csv 2>/dev/null | tee -a "$LOG"
