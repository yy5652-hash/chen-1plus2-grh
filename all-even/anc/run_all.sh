#!/bin/sh
# Re-run every certificate used in the paper. Exits nonzero on the first failure.
# Requirements: Python >= 3.10 with python-flint 0.9.0 (pip install python-flint==0.9.0),
# or uv:  PYTHON="uv run --with python-flint==0.9.0 python" ./run_all.sh
# Optional: numpy and numba. They speed up the rows below log N = 200 (same integers without them).
set -eu
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
# Assertions are part of the certificate: refuse -O and PYTHONOPTIMIZE.
$PY -B -c 'import sys; sys.exit(0 if __debug__ else 1)' || {
    echo "Assertions are disabled (-O or PYTHONOPTIMIZE): refusing to run." >&2; exit 1; }
$PY -B -c 'from importlib.metadata import version as v; import sys
sys.exit(0 if v("python-flint") == "0.9.0" else 1)' || {
    echo "python-flint 0.9.0 is required." >&2; exit 1; }
# The sources must be the published ones. Recorded outputs (out/) are regenerated below.
if command -v shasum >/dev/null 2>&1; then SUM="shasum -a 256"; else SUM="sha256sum"; fi
grep -v '  out/' SHA256SUMS > /dev/null
grep -v '  out/' SHA256SUMS | $SUM -c - >/dev/null || { echo "Checksum mismatch." >&2; exit 1; }
echo "source checksums agree"
mkdir -p out
run() {
    echo "== $*"
    log="out/$(echo "$*" | tr ' -' '__').txt"
    rm -f "$log"
    nice -n 10 $PY -B "$@" > "$log" 2>&1 || {
        cat "$log"; echo "FAILED: $*" >&2; exit 1; }
    cat "$log"
}
# log N >= 468.438103
run p8_weights.py
run p8_density.py
run p8_certificate.py
run p8_certificate.py --one-piece
run p8_certificate.py --plain
run p8_crosscheck.py
# 200 <= log N <= 468.438103
run p12_certificate.py
run check_revision.py
# 42.83 <= log N <= 200 (seven rows)
run p11_uniform_certificate.py
grep -q 'CERTIFIED under Dirichlet GRH: \[200, 468.438103\]' out/p12_certificate.py.txt
grep -q 'endpoint in millionths 468438103 margin \[8\.' out/p8_certificate.py.txt
grep -q '^ALL REVISION CHECKS PASSED$' out/check_revision.py.txt
[ "$(grep -c '^CERTIFIED (GRH => positivity) on \[' out/p11_uniform_certificate.py.txt)" -eq 7 ]
grep -q '^ALL 7 ROWS CERTIFIED: they cover \[4283/100, 200\]' out/p11_uniform_certificate.py.txt
echo "ALL CERTIFICATES PASSED"
