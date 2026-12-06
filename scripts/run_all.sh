#!/usr/bin/env bash
# Reproduce all derived data, Online Resources and figures.
set -euo pipefail
cd "$(dirname "$0")"
for s in 01_fetch_variants.py 02_annotate_vep.py 03_residue_features.py 04_tests.py 05_figures.py _assemble_fig1.py 06_posthoc_revision.py; do
  if [ -f "$s" ]; then echo ">> $s"; python3 "$s"; else echo "-- $s not written yet, skipped"; fi
done
