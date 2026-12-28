#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1
export PYTHONHASHSEED=0
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

# 1. Refuse python3 -O and PYTHONOPTIMIZE=1
if python3 -B -O src/sympy_solar_proofs.py --verify >/dev/null 2>&1; then
  echo "FAIL: python3 -O was not refused" >&2
  exit 1
fi
echo "PY_O_REFUSED=True"
if PYTHONOPTIMIZE=1 python3 -B src/sympy_solar_proofs.py --verify >/dev/null 2>&1; then
  echo "FAIL: PYTHONOPTIMIZE=1 was not refused" >&2
  exit 1
fi
echo "PYTHONOPTIMIZE_REFUSED=True"

# 2. Bytecode count before
PYC_BEFORE="$(find . -path './.git' -prune -o \( -name '*.pyc' -o -name '*.pyo' -o -name '__pycache__' \) -print | wc -l | tr -d ' ')"
echo "PYC_COUNT_BEFORE=${PYC_BEFORE}"
test "$PYC_BEFORE" -eq 0

# 3. Manifest SHA-256 verification
python3 -u -B src/build_manifest.py --verify

# 4. Zero-warning ISO C++17 build & byte-exact replay in temporary directory
TMPD="$(mktemp -d)"
trap 'rm -rf "$TMPD"' EXIT
g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror src/cpp17_solar_crosscheck.cpp -o "$TMPD/cpp17_solar_crosscheck"
"$TMPD/cpp17_solar_crosscheck" "$TMPD/cpp17_crosscheck.json"
diff -u data/cpp17_crosscheck.json "$TMPD/cpp17_crosscheck.json"
echo "CPP17_ZERO_WARNING_BUILD=OK"

# 5. Offline SymPy, 80-dps Arb, observational, and primary-source audits
python3 -u -B src/sympy_solar_proofs.py --verify
python3 -u -B src/arb_solar_cert.py --verify
python3 -u -B src/audit_observations.py --verify
python3 -u -B src/audit_primary_sources.py --verify

# 6. Tamper suite (28 tests), leak scan, forbidden-file check, and Markdown math balance
python3 -u -B src/tamper_and_leak_checks.py --verify

# 7. Bytecode count after
PYC_AFTER="$(find . -path './.git' -prune -o \( -name '*.pyc' -o -name '*.pyo' -o -name '__pycache__' \) -print | wc -l | tr -d ' ')"
echo "PYC_COUNT_AFTER=${PYC_AFTER}"
test "$PYC_AFTER" -eq 0

echo "ALL_CHECKS_PASSED"
