#!/usr/bin/env bash
# Runs the full pipeline in order. Results go to ./results (override with LUPUS_RESULTS).
set -euo pipefail
mkdir -p results
export PYTHONWARNINGS=ignore
for s in 01_build_blood 02_meta_analysis 03_within_patient_activity 04_module_mixed_models 05_flare_prediction \
         06a_fetch_open_targets 06b_target_priority 07_signature_reversal 08_kidney_load 09_kidney_vs_control \
         10_kidney_response 11_illuminate_build 12_illuminate_modules; do
  echo "== $s"; python3 src/$s.py | tee "results/$s.log"
done
