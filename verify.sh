#!/usr/bin/env bash
set -euo pipefail

export PYTHONDONTWRITEBYTECODE=1
export PYTHONHASHSEED=0
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT"

# 1. Refuse python3 -O and PYTHONOPTIMIZE=1 with exit 2 on every verification script
SCRIPTS=(
  src/prove_theorem_1.py
  src/prove_theorem_2.py
  src/prove_theorem_3.py
  src/prove_theorem_4.py
  src/prove_theorem_5.py
  src/prove_theorem_6.py
  src/audit_legacy_pivot.py
  src/audit_primary_sources.py
  src/check_cpp_agreement.py
  src/tamper_suite.py
  src/build_manifest.py
)
for s in "${SCRIPTS[@]}"; do
  set +e
  python3 -O -B "$s" --verify >/dev/null 2>&1
  rc_o=$?
  PYTHONOPTIMIZE=1 python3 -B "$s" --verify >/dev/null 2>&1
  rc_env=$?
  set -e
  if [ "$rc_o" -ne 2 ] || [ "$rc_env" -ne 2 ]; then
    echo "ERROR: optimize flags not refused with exit 2 by $s (rc_o=$rc_o rc_env=$rc_env)" >&2
    exit 1
  fi
done
echo "PY_O_REFUSED=exit2"
echo "PYTHONOPTIMIZE_1_REFUSED=exit2"

# 2. Zero bytecode before running
PYC_BEFORE="$(python3 -B -c 'import os; print(sum(1 for r,d,fs in os.walk(".") if ".git" not in r.split(os.sep) for f in fs if f.endswith((".pyc",".pyo"))))')"
echo "PYC_COUNT_BEFORE=${PYC_BEFORE}"
test "$PYC_BEFORE" -eq 0

# 3. Verify SHA-256 manifest
python3 -B src/build_manifest.py --verify

# 4. Zero-warning ISO C++17 builds & byte-identical replay
TMP_JSON="$(mktemp)"
TMP_GEN="$(mktemp)"
TMP_SMOKE="$(mktemp)"
trap 'rm -f "$TMP_JSON" "$TMP_GEN" "$TMP_SMOKE"' EXIT
g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror src/cross_check.cpp -o src/cross_check
echo "CPP17_ZERO_WARNING_BUILD=OK"
./src/cross_check "$TMP_JSON"
cmp -s "$TMP_JSON" data/cpp_cross_check.json
echo "CPP17_REPLAY_BYTE_IDENTICAL=YES"
g++ -std=c++17 -O2 -fopenmp -Wall -Wextra -Wpedantic -Werror src/legacy_pivot_gen.cpp -o "$TMP_GEN"
"$TMP_GEN" 0 "$TMP_SMOKE" --test
python3 -B -c '
import json, sys
d = json.load(open(sys.argv[1], "r", encoding="utf-8"))
assert d["pc"] == 13799 and d["task"] == 0 and len(d["rows"]) == 8 and len(d["columns"]) == 6
assert all(len(r) == 6 for r in d["rows"])
' "$TMP_SMOKE"
echo "LEGACY_PIVOT_GEN_SMOKE=OK"

# 5. Live SymPy + 80-dps python-flint Arb theorem verification (T1-T6)
python3 -B src/prove_theorem_1.py --verify
python3 -B src/prove_theorem_2.py --verify
python3 -B src/prove_theorem_3.py --verify
python3 -B src/prove_theorem_4.py --verify
python3 -B src/prove_theorem_5.py --verify
python3 -B src/prove_theorem_6.py --verify

# 6. C++17 vs Python cross-agreement
python3 -B src/check_cpp_agreement.py --verify

# 7. Legacy pivot summary & dynamic primary-source audit verification
python3 -B src/audit_legacy_pivot.py --verify
python3 -B src/audit_primary_sources.py --verify

# 8. 34/34 adversarial physics/math/code & manifest SHA-256 tamper tests
python3 -B src/tamper_suite.py --verify

# 9. Secret/path/forbidden-file leak scan (never echo private paths)
LEAK_HITS="$(python3 -B -c '
import os, re
pats = [r"ghp" + r"_[A-Za-z0-9]{20,}", r"gho" + r"_[A-Za-z0-9]{20,}", r"sk" + r"-[A-Za-z0-9]{20,}", r"answer_" + r"keys/", r"/au" + r"dit/", r"BEGIN [A-Z ]*" + r"PRIVATE KEY"]
rx = re.compile("|".join(pats))
forbidden = (".pdf", ".tex", ".bib", ".dat", ".info")
hits = 0
for r, ds, fs in os.walk("."):
    if ".git" in r.split(os.sep): continue
    for f in fs:
        if f.endswith(forbidden) or f.endswith(".tar.gz"):
            hits += 1
            continue
        if f == "cross_check": continue
        p = os.path.join(r, f)
        try:
            txt = open(p, "r", encoding="utf-8", errors="ignore").read()
        except Exception:
            continue
        if rx.search(txt):
            hits += 1
print(hits)
')"
echo "LEAK_HITS=${LEAK_HITS}"
test "$LEAK_HITS" -eq 0

# 10. Zero bytecode after running
PYC_AFTER="$(python3 -B -c 'import os; print(sum(1 for r,d,fs in os.walk(".") if ".git" not in r.split(os.sep) for f in fs if f.endswith((".pyc",".pyo"))))')"
echo "PYC_COUNT_AFTER=${PYC_AFTER}"
test "$PYC_AFTER" -eq 0

echo "ALL_CHECKS_PASSED"
