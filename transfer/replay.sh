#!/bin/bash
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
sha256sum -c frozen.sha256
sha256sum -c followup.sha256
python -B calibration.py
python -B forecast.py
python -B followup.py
