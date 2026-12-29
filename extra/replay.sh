#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
case "${1:-logs}" in
 all) bash setup.sh; python test.py ;;
 check) bash setup.sh; python test.py --only-check ;;
 logs) ;;
 *) echo "Use logs, check or all";exit 1;;
esac
python analyze.py
