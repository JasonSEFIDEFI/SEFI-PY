#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

sha256sum -c SHA256SUMS

for script in \
    verify_exact.py \
    verify_channel.py \
    verify_symmetry.py \
    verify_oscillator.py
do
    echo
    echo "===== $script ====="
    python -u "$script"
done

echo
echo "ALL PORTABLE VERIFICATIONS: PASS"
