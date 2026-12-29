#!/usr/bin/env bash
set -euo pipefail

# Refuse optimization flags strictly
if [[ "${PYTHONOPTIMIZE:-0}" != "0" && "${PYTHONOPTIMIZE:-}" != "" ]]; then
  echo "REFUSED: PYTHONOPTIMIZE=${PYTHONOPTIMIZE} is forbidden." >&2
  exit 2
fi

REPO_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$REPO_DIR"

export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1

# 1. Verify Python -O / PYTHONOPTIMIZE refusal explicitly
set +e
python3 -O -B scripts/prove_theorem_1.py >/dev/null 2>&1
RC_O=$?
PYTHONOPTIMIZE=1 python3 -B scripts/prove_theorem_1.py >/dev/null 2>&1
RC_PO=$?
set -e
if [[ "$RC_O" -ne 2 || "$RC_PO" -ne 2 ]]; then
  echo "FAIL: -O rc=$RC_O, PYTHONOPTIMIZE=1 rc=$RC_PO (expected 2)" >&2
  exit 1
fi
echo "OPT_GUARD=PASS (-O rc=$RC_O, PYTHONOPTIMIZE=1 rc=$RC_PO)"

# 2. Run all 5 theorem scripts deterministically
python3 -B scripts/prove_theorem_1.py
python3 -B scripts/prove_theorem_2.py
python3 -B scripts/prove_theorem_3.py
python3 -B scripts/prove_theorem_4.py
python3 -B scripts/prove_theorem_5.py

# 3. Compile & run independent zero-dependency ISO C++17 cross-check
mkdir -p build
g++ -std=c++17 -O2 -Wall -Wextra -Werror src/crosscheck_hs.cpp -o build/crosscheck_hs
./build/crosscheck_hs data/cpp_crosscheck.json
rm -rf build

# 4. Dynamic primary-source audit
python3 -B scripts/audit_literature.py

# 5. Manifest check
python3 -B scripts/build_manifest.py --verify

# 6. Adversarial tamper suite (30 tests)
python3 -B scripts/tamper_tests.py

# 7. Hygiene gates: PYC_COUNT=0 and LEAK_HITS=0
PYC_COUNT=$(find . -name '*.pyc' -o -name '__pycache__' | wc -l)
echo "PYC_COUNT=$PYC_COUNT"
if [[ "$PYC_COUNT" -ne 0 ]]; then
  echo "FAIL: stray bytecode found!" >&2
  exit 1
fi

LEAK_HITS=$(grep -rnE '([s]k-[A-Za-z0-9_-]{20,}|[g]hp_[A-Za-z0-9]{20,}|/[p]scratch/|/[g]lobal/homes/|@[d]uke\.edu|[a]nswer_keys)' --exclude-dir=.git . | wc -l || true)
echo "LEAK_HITS=$LEAK_HITS"
if [[ "$LEAK_HITS" -ne 0 ]]; then
  echo "FAIL: leak patterns found!" >&2
  exit 1
fi

echo "VERIFY_ALL=PASS"
