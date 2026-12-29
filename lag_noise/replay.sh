#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
case "${1:-logs}" in
 all|audit)
    work=$(mktemp -d)
    trap 'rm -f "$work"/{graph.cpp,fast.cpp,fast.so}; rmdir "$work"' EXIT
    python build.py "$work"
    python run.py "$work" "$1"
    if [ "$1" = audit ]; then exit 0; fi
    ;;
 logs) ;;
 *) echo "Use logs, audit or all";exit 1;;
esac
python analyze.py
