#!/bin/bash
set -eu
cd "$(dirname "$0")"
# Reproduce the archived x86 build with ARCH=recorded. Omit on other systems.
FLAGS="-O3 -std=c++17 -fPIC -shared"
if [ "${ARCH:-}" = "recorded" ];then
  FLAGS="$FLAGS -Ofast -march=native -fopenmp-simd -mprefer-vector-width=512"
fi
"${CXX:-g++}" $FLAGS paired.cpp -o paired.so
"${CXX:-g++}" $FLAGS bands.cpp -o bands.so
"${CXX:-g++}" $FLAGS original.cpp -o original.so
