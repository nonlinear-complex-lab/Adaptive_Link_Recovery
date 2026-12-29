#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
if [ "${1:-logs}" = "all" ];then
 FLAGS="-O3"
 if [ "${ARCH:-}" = "recorded" ];then FLAGS="-Ofast -march=native -fopenmp-simd -mprefer-vector-width=512";fi
 "${CXX:-g++}" -std=c++17 -fPIC -shared $FLAGS hazard.cpp -o hazard.so
 python run.py
fi
python analyze.py
