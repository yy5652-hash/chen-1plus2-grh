#!/bin/sh
# Re-run every certificate used in the paper. Exits nonzero on the first failure.
# Requirements: Python >= 3.10 with python-flint 0.9.0 (pip install python-flint==0.9.0),
# or uv:  PYTHON="uv run --with python-flint==0.9.0 python" ./run_all.sh
set -eu
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
mkdir -p out
run() {
    echo "== $*"
    # Assertions are part of the certificate: never run with -O.
    nice -n 10 $PY -B "$@" > "out/$(echo "$*" | tr ' -' '__').txt" 2>&1 || {
        cat "out/$(echo "$*" | tr ' -' '__').txt"; echo "FAILED: $*" >&2; exit 1; }
    cat "out/$(echo "$*" | tr ' -' '__').txt"
}
run p8_weights.py
run p8_density.py
run p8_certificate.py
run p8_certificate.py --one-piece
run p8_certificate.py --plain
run p8_crosscheck.py
run p12_certificate.py
run check_revision.py
grep -q 'CERTIFIED under Dirichlet GRH: \[200, 468.438103\]' out/p12_certificate.py.txt
grep -q 'endpoint in millionths 468438103 margin \[8\.' out/p8_certificate.py.txt
grep -q '^ALL REVISION CHECKS PASSED$' out/check_revision.py.txt
echo "ALL CERTIFICATES PASSED"
