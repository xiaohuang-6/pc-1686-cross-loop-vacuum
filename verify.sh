#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

if command -v module >/dev/null 2>&1; then
  module load python/3.13-26.11.0 2>/dev/null || true
fi
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1

PY="${PYTHON:-python3}"
if [ -n "${SCRATCH:-}" ] && [ -d "$SCRATCH/physics-commons/repairs/round6" ]; then
  export PYTHONPATH="$SCRATCH/physics-commons/repairs/round6:$SCRATCH/physics-commons/repairs/round6/quantum/deps:${PYTHONPATH:-}"
fi

echo "=== [1/8] Refuse optimized Python (-O and PYTHONOPTIMIZE=1 must exit 2) ==="
set +e
"$PY" -B -O scripts/prove_theorem_1.py >/dev/null 2>&1
RC_O=$?
PYTHONOPTIMIZE=1 "$PY" -B scripts/prove_theorem_1.py >/dev/null 2>&1
RC_E=$?
set -e
echo "RC(-O)=$RC_O RC(PYTHONOPTIMIZE=1)=$RC_E"
if [ "$RC_O" -ne 2 ] || [ "$RC_E" -ne 2 ]; then
  echo "FAIL: optimized Python was not refused with exit 2" >&2
  exit 1
fi

echo "=== [2/8] Run Theorem 1-5 and dynamic literature audit ==="
"$PY" -B scripts/prove_theorem_1.py
"$PY" -B scripts/prove_theorem_2.py
"$PY" -B scripts/prove_theorem_3.py
"$PY" -B scripts/prove_theorem_4.py
"$PY" -B scripts/prove_theorem_5.py
"$PY" -B scripts/audit_literature.py

echo "=== [3/8] Zero-warning ISO C++17 cross-check ==="
TMPBIN="$(mktemp -t pc1686_cc_XXXXXX)"
trap 'rm -f "$TMPBIN"' EXIT
g++ -std=c++17 -O2 -Wall -Wextra -Werror -o "$TMPBIN" cpp/cross_check.cpp
CC_OUT="$("$TMPBIN")"
echo "$CC_OUT"

echo "=== [4/8] Python <-> C++17 cross-check agreement ==="
CC_OUT="$CC_OUT" "$PY" -B - <<'EOF'
import json, os, re
cc = os.environ["CC_OUT"]
def get(key):
    m = re.search(rf"\b{re.escape(key)}=([^\s]+)", cc)
    assert m, f"Missing {key} in C++ output"
    return m.group(1)

t1 = json.load(open("data/results_t1.json"))
t2 = json.load(open("data/results_t2.json"))
t3 = json.load(open("data/results_t3.json"))
t5 = json.load(open("data/results_t5.json"))

assert t1["orbit_decomposition_Prop1a"]["C10_2_to_M8"]["sum_1_over_stab"] == "5/4"
assert len(t1["orbit_decomposition_Prop1a"]["C10_2_to_M8"]["edge_orbits_G"]) == 3
assert t2["dnum1_V9_E14_Dc_13_3"]["census_scope"] == "undotted_simple_graphs_only"
assert t2["dnum2_V10_E15_cubic_Dc_13_3"]["census_scope"] == "undotted_simple_graphs_only"
assert t3["baikov_maximal_cuts"]["M8"]["factorization_theorem"]["general_D_reduction_claimed"] is False
assert t5["scope"]["physical_necessity_claimed"] is False
assert int(get("L5_CUBIC_GIRTH4_COUNT")) == 2
assert int(get("L6_V7_COUNT")) == 1
assert int(get("L6_V8_E13_COUNT")) == 2
assert int(get("L6_V9_E14_COUNT")) == t2["dnum1_V9_E14_Dc_13_3"]["total_graphs"] == 3
assert int(get("L6_V10_CUBIC_GIRTH4_COUNT")) == t2["dnum2_V10_E15_cubic_Dc_13_3"]["total_graphs"] == 6
assert int(get("SIGN_VEC_TOTAL")) == t2["dnum2_V10_E15_cubic_Dc_13_3"]["sign_vectors"]["total_vectors"] == 729
assert int(get("NZ_SOL")) == t2["dnum2_V10_E15_cubic_Dc_13_3"]["sign_vectors"]["nonzero_solutions"] == 42
assert int(get("FULL_PM1_ALL")) == len(t2["dnum2_V10_E15_cubic_Dc_13_3"]["sign_vectors"]["full_pm1_solutions"]) == 8
assert int(get("FULL_PM1_3EC")) == 8
assert float(get("NUM_P331_ERR")) < 1e-14
assert float(get("NUM_P322_ERR")) < 1e-14
assert float(get("NUM_R2_ERR")) < 1e-14
eq611_py = float(t3["arb_80dps_uv_values"]["SUGRA_5loop_Eq6_11_arb"].split()[0].lstrip("["))
r5_py = float(t3["arb_80dps_uv_values"]["sYM_5loop_sub_over_lead_arb"].split()[0].lstrip("["))
assert abs(float(get("NUM_EQ611")) - eq611_py) < 1e-12
assert abs(float(get("NUM_R5")) - r5_py) < 1e-12
assert len(t5["Q3_M8_2dot_orbit_bijection"]) == 9
print("PY<->CPP CROSS-CHECK: PASS")
EOF

echo "=== [5/8] Adversarial tamper suite ==="
"$PY" -B scripts/tamper_tests.py

echo "=== [6/8] Manifest SHA-256 verification ==="
"$PY" -B scripts/manifest_tool.py verify

echo "=== [7/8] Hygiene checks (PYC_COUNT, LEAK_HITS, forbidden files) ==="
PYC_COUNT="$(find . -path './.git' -prune -o \( -name '*.pyc' -o -name '__pycache__' \) -print | wc -l)"
echo "PYC_COUNT=$PYC_COUNT"
[ "$PYC_COUNT" -eq 0 ]

PDF_TEX_COUNT="$(find . -path './.git' -prune -o \( -name '*.pdf' -o -name '*.tex' -o -name '*.m' \) -print | wc -l)"
echo "PDF_TEX_M_COUNT=$PDF_TEX_COUNT"
[ "$PDF_TEX_COUNT" -eq 0 ]

LEAK_HITS="$(grep -rnE '/pscratch/|/global/homes/|answer_keys|@lbl\.gov|@duke\.edu|@nersc|ghp_[A-Za-z0-9]{20}|github_pat_' --exclude-dir=.git --exclude=verify.sh . | wc -l || true)"
echo "LEAK_HITS=$LEAK_HITS"
[ "$LEAK_HITS" -eq 0 ]

echo "=== [8/8] VERIFY PASS ==="
