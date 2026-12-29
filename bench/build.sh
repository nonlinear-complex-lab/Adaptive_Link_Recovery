#!/bin/bash
set -eu
cd "$(dirname "$0")"
. ./compiler.sh
"$CXX" $CXXFLAGS motion.cpp -o motion.so
