#!/bin/sh
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
mkdir -p results
for experiment in exact_chain jet_test neural collision six certify_six weak_probe recover joint
do
    echo "$experiment"
    python -B "$experiment.py"
done
python -B joint.py --single
python -B check.py
python -B figures.py
python -B report.py
