#!/bin/bash
set -eu
cd "$(dirname "$0")"
python instrument.py
python ../net/speed.py
flags="${CXXFLAGS:--Ofast -march=native -fopenmp-simd -mprefer-vector-width=512} -std=c++17 -fPIC -shared"
${CXX:-g++} $flags fast.cpp -o fast.so
