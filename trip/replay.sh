#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
if [ "${1:-logs}" = "all" ]; then
  bash build.sh
  python run.py
  PART=bands python run.py
  python verify.py
fi
python analyze.py
