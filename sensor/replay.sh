#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
case "${1:-logs}" in
 all)
  bash build.sh
  python run.py audit primary transfer
  bash extend.sh
  python extended.py audit_lag extra
  bash persist.sh
  python persistent.py pilot
  bash confirm_build.sh
  python confirmed.py final general
  python large.py
  ;;
 logs) ;;
 *) echo "Choose logs or all"; exit 2 ;;
esac
python analyze.py
python pairing.py
python verify_local.py

