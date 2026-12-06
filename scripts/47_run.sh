#!/bin/sh
# Run from any directory. Default paths target the main project.
set -u
SCRIPT_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
# 47a may return 2 with a usable partial cache; preserve partial results.
python3 "$SCRIPT_DIR/47a_fetch_qtd000286_96cts_nominal.py"
fetch_rc=$?
Rscript "$SCRIPT_DIR/47b_run_96cts_coloc_and_smr_audit.R" || exit $?
python3 "$SCRIPT_DIR/47c_multitissue_gtex49_and_coloc.py"
panel_rc=$?
if [ "$fetch_rc" -ne 0 ] || [ "$panel_rc" -ne 0 ]; then
  echo 'INCOMPLETE: inspect fetch_status_96cts.csv and panel status/manifest; rerun with network access.'
  exit 2
fi
