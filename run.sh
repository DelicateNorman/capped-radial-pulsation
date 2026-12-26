#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1
python3 -B finite.py
python3 -B limit.py
python3 -B example.py
