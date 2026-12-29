#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mode=${1:-logs}
case "$mode" in
  logs) ;;
  all) bash local/replay.sh ;;
  *) echo "Choose logs or all"; exit 2 ;;
esac
python check_local.py
bash trip/replay.sh "$mode"
bash net/replay.sh "$mode"
bash transfer/replay.sh
bash extra/replay.sh "$mode"
bash access/replay.sh "$mode"
bash confirm/replay.sh "$mode"
bash three/replay.sh "$mode"
bash hazard/replay.sh "$mode"
if [ "$mode" = all ]; then
  (cd bench && bash build.sh && FORCE=1 python simulate.py)
fi
python bench/analyze.py
bash sensor/replay.sh "$mode"
bash noise_v/replay.sh "$mode"
bash lag_noise/replay.sh "$mode"
bash retry_noise/replay.sh "$mode"
python plot.py
echo "Analysis complete. See figures/ for the five article figures."
