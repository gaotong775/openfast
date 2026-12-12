#!/usr/bin/env bash
# CTest helper (#232-2): opt-in sparse-glue equivalence check.
#
# Runs one linearization case twice in an isolated working copy -- dense LAPACK
# getrf (OPENFAST_SPARSE_GLUE unset) and sparse SuperLU (=2) -- and compares the
# resulting .lin files numerically.  Reference products stay dense; this test only
# guards that the opt-in sparse path stays equivalent.
#
# Usage:  verify_sparse_glue.sh <openfast_exe> <case_dir> <work_dir> [tol]
# Exit :  0 pass, 1 numeric mismatch, 2 setup/run problem.
set -u -o pipefail

EXE=${1:-}
CASE=${2:-}
WORK=${3:-}
TOL=${4:-1e-9}
PY=${PY:-python3}

[ -n "$EXE" ] && [ -x "$EXE" ] || { echo "missing executable: '$EXE'" >&2; exit 2; }
[ -n "$CASE" ] && [ -d "$CASE" ] || { echo "missing case dir: '$CASE'" >&2; exit 2; }
[ -n "$WORK" ] || { echo "missing work dir" >&2; exit 2; }

FST=$(cd "$CASE" && ls -1 *.fst 2>/dev/null | head -1)
[ -n "$FST" ] || { echo "no .fst in $CASE" >&2; exit 2; }

rm -rf "$WORK"
mkdir -p "$WORK/case"
cp -r "$CASE"/. "$WORK/case/"
BASELINE=$(cd "$CASE/.." && pwd)/5MW_Baseline
[ -d "$BASELINE" ] && ln -sfn "$BASELINE" "$WORK/5MW_Baseline"

echo "== case: $CASE/$FST"
echo "== work: $WORK"

run() { # $1 = label, $2 = OPENFAST_SPARSE_GLUE value
    local label=$1 mode=$2 t0 t1 rc
    t0=$(date +%s)
    ( cd "$WORK/case" && OPENFAST_SPARSE_GLUE="$mode" "$EXE" "$FST" > "$WORK/$label.log" 2>&1 )
    rc=$?
    t1=$(date +%s)
    echo "   $label: rc=$rc wall=$((t1 - t0))s $(grep -a '#228 sparse glue' "$WORK/$label.log" | head -1 | cut -c1-140)"
    return $rc
}

run dense 0 || { echo "dense run failed (see $WORK/dense.log)" >&2; exit 2; }
mkdir -p "$WORK/dense" && mv "$WORK/case"/*.lin "$WORK/dense"/ 2>/dev/null
[ -n "$(ls -1 "$WORK/dense" 2>/dev/null)" ] || { echo "dense run produced no .lin" >&2; exit 2; }

run sparse 2 || { echo "sparse run failed (see $WORK/sparse.log)" >&2; exit 2; }
mkdir -p "$WORK/sparse" && mv "$WORK/case"/*.lin "$WORK/sparse"/ 2>/dev/null

"$PY" - "$WORK/dense" "$WORK/sparse" "$TOL" <<'EOF'
import os, sys
dense_dir, sparse_dir, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])

def load(path):
    vals = []
    for line in open(path, errors="ignore"):
        if "Linearized model" in line:       # build timestamp, not a value
            continue
        for tok in line.replace("D", "E").split():
            try:
                vals.append(float(tok))
            except ValueError:
                pass
    return vals

names = sorted(f for f in os.listdir(dense_dir) if f.endswith(".lin"))
if not names:
    print("FAIL: no dense .lin"); sys.exit(1)
if sorted(os.listdir(sparse_dir)) != sorted(names):
    print(f"FAIL: file sets differ dense={names} sparse={sorted(os.listdir(sparse_dir))}")
    sys.exit(1)

bad = 0
for name in names:
    a = load(os.path.join(dense_dir, name))
    b = load(os.path.join(sparse_dir, name))
    if not a or len(a) != len(b):
        print(f"FAIL {name}: token count {len(a)} vs {len(b)}"); bad = 1; continue
    ref = max(abs(x) for x in a) or 1.0
    diff = max(abs(x - y) for x, y in zip(a, b))
    rel = diff / ref
    status = "PASS" if rel <= tol else "FAIL"
    if rel > tol:
        bad = 1
    print(f"{status} {name}: tokens={len(a)} max_abs={diff:.3e} ref={ref:.3e} rel={rel:.3e}")
sys.exit(bad)
EOF
