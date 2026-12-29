#!/bin/bash
set -eu
cd "$(dirname "$0")"
python patch.py
python extend.py
python persistence.py
python confirm_patch.py
python ../net/speed.py
# Use the same specialization as the earlier solver, but keep only the angular entry point.
sed -i '/if(lambda==-1)return solve/d; /if(lambda==0)return solve/d; /return solve<2>/d; s/if(lambda==1)return solve/return solve/' fast.cpp
flags="${CXXFLAGS:--Ofast -march=native -fopenmp-simd -mprefer-vector-width=512} -std=c++17 -fPIC -shared"
for v in 64:67 128:135;do
  ${CXX:-g++} $flags -DNN=${v%:*} -DMM=${v#*:} fast.cpp -o c${v%:*}.so
done
