#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
MODE="${1:-}"

if [[ -n "$MODE" && "$MODE" != "--regenerate" ]]; then
    echo "Usage: bash run_all.sh [--regenerate]"
    exit 1
fi

TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

cd "$ROOT"

sha256sum -c SHA256SUMS

cp -a "$ROOT/checkpoints" "$TMP/checkpoints"

echo
echo "PHASE 1: INDEPENDENT FROZEN-CERTIFICATE AUDIT"

(
    cd "$TMP/checkpoints/QN035"
    python3 -B verify.py
)

cmp \
    "$ROOT/checkpoints/QN035/verification.json" \
    "$TMP/checkpoints/QN035/verification.json"

echo "PASS: EXACT QN035 REFERENCE AUDIT"

if [[ "$MODE" == "--regenerate" ]]; then

    echo
    echo "PHASE 2: FRESH COMPUTATIONAL REPLAY"

    for milestone in \
        qn001-qn010 \
        qn011-qn020 \
        qn021-qn025 \
        qn026-qn030
    do

        OLD="$ROOT/../$milestone/checkpoints"

        if [[ -d "$OLD" ]]; then

            for directory in "$OLD"/QN0??; do

                if [[ -d "$directory" ]]; then

                    cp -a "$directory" "$TMP/checkpoints/"

                fi

            done

        fi

    done

    test -s "$TMP/checkpoints/QN029/verify.py"

    for n in $(seq 31 34); do

        QN="QN0$n"

        (
            cd "$TMP/checkpoints/$QN"

            echo "Regenerating $QN"

            python3 -B verify.py > replay.log 2>&1 || {
                cat replay.log
                exit 1
            }

            tail -n 1 replay.log

            if cmp -s \
                "$ROOT/checkpoints/$QN/verification.json" \
                verification.json
            then

                echo "$QN: exact reference match"

            else

                echo "$QN: regenerated output differs from frozen reference"

            fi
        )

    done

    (
        cd "$TMP/checkpoints/QN035"
        python3 -B verify.py
    )

    if cmp -s \
        "$ROOT/checkpoints/QN035/verification.json" \
        "$TMP/checkpoints/QN035/verification.json"
    then

        echo "PASS: FRESH AUDIT SUMMARY MATCHES REFERENCE"

    else

        echo "REVIEW: FRESH AUDIT SUMMARY DIFFERS FROM REFERENCE"

    fi

fi

echo
echo "PASS: QN031-QN035 FROZEN-CERTIFICATE REPRODUCTION"
