#!/bin/bash
# Gappy local orbit run: --stride 40 (~10x sparser than the full run's
# default --stride 4), to test the pipeline end-to-end quickly and
# produce a first real (if sparsely-populated) L2 file + output manifest.
#
# Run from the libera_cam_l2 project root, with your `libera-cam` conda
# env active. Takes roughly 60-90 min (~28 tiles at ~195s/tile observed
# in the full run) -- run it in the background so you can keep working:
#
#   conda activate libera-cam
#   nohup bash run_gappy_local.sh > gappy_local_run.log 2>&1 &
#
# Then check progress any time with:
#   tail -f gappy_local_run.log
# or just see how far it's gotten:
#   grep -c '^--- tile' gappy_local_run.log

set -u

python3 -u l2/run_orbit.py \
  --input-manifest l2/data/LIBERA_INPUT_MANIFEST_01M9CE93TDVHSMJ6P6S7QYHKN6.json \
  --out-dir l2/data/orbit_run_gappy \
  --stride 40

echo ""
echo "=== Done. Merged L2 file + output manifest are in l2/data/orbit_run_gappy/ ==="
