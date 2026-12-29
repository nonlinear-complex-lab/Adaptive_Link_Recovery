#!/bin/bash
set -eu
cd "$(dirname "$0")"
flags="${CXXFLAGS:--Ofast -march=native -fopenmp-simd -mprefer-vector-width=512} -std=c++17 -fPIC -shared"
${CXX:-g++} $flags graph.cpp -o graph.so
${CXX:-g++} $flags original.cpp -o original.so
${CXX:-g++} $flags validate.cpp -o validate.so
python speed.py
${CXX:-g++} $flags fast.cpp -o fast.so

