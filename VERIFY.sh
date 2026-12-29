#!/bin/sh
# All calculations occur in a temporary copy.
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
unset PYTHONOPTIMIZE
base="$(pwd)/supplement"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
if [ -f SHA256SUMS ]; then sha256sum -c --quiet SHA256SUMS; fi
(cd "$base"; sha256sum -c --quiet SHA256SUMS)
cp -R "$base" "$work/experiment"
cd "$work/experiment"
python3 -B -c "assert __debug__"
python3 -B collision.py
python3 -B certify_six.py
for item in collision.json certified_six.json; do
    cmp "results/$item" "$base/results/$item"
done
case "${1:-}" in
    --intervals) echo "Interval certificates reproduced."; exit 0;;
    '') ;;
    *) echo "Usage: sh VERIFY.sh [--intervals]" >&2; exit 2;;
esac
for step in exact_chain jet_test neural; do
    python3 -B "$step.py"
done
for item in exact_chain.csv jets.csv neural.csv; do
    cmp "results/$item" "$base/results/$item"
done
python3 -B check.py
echo "Interval certificates, exact algebra and archived panel checks passed."
