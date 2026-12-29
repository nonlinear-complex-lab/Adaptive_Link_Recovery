#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
sed 's/N=64, M=64/N=64, M=67/' ../net/graph.cpp > graph.cpp
cp ../net/validate.cpp ../net/integrate.py .
python ../net/speed.py
flags="${CXXFLAGS:--Ofast -march=native -fopenmp-simd -mprefer-vector-width=512} -std=c++17 -fPIC -shared"
${CXX:-g++} $flags validate.cpp -o validate.so
${CXX:-g++} $flags fast.cpp -o fast.so

