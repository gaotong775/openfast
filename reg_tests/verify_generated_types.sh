#!/usr/bin/env bash
# CTest helper (#223 2-b / registry 收口): assert the checked-in *_Types.f90 are
# byte-identical to what openfast_registry generates from the current *_Registry.txt.
#
# The branch keeps the dual-rotor deltas (MaxBlSrvD/MaxBlSrvDLeg, MaxBladesBD_Legacy,
# RotDir, per-rotor RotDirAry/... arrays) inside the registry files, so a full
# regeneration must be a no-op.  This test is registered only when the build is
# configured with -DGENERATE_TYPES=ON (it needs the openfast_registry executable).
#
# Usage: verify_generated_types.sh <openfast_registry> <source_dir> [work_dir]
# Exit : 0 identical, 1 drift detected, 2 setup/run problem.
set -u -o pipefail

REG=${1:-}
SRC=${2:-}
WORK=${3:-}
[ -n "$REG" ] && [ -x "$REG" ] || { echo "missing openfast_registry: '$REG'" >&2; exit 2; }
[ -n "$SRC" ] && [ -d "$SRC/modules" ] || { echo "missing source dir: '$SRC'" >&2; exit 2; }
[ -n "$WORK" ] || WORK=$(mktemp -d)
mkdir -p "$WORK/servodyn" "$WORK/fast" || exit 2

# Registry search path: every module src directory (usefrom chains) + IceFloe interface.
INC=""
while IFS= read -r d; do INC="$INC -I $d"; done < <(find "$SRC/modules" -maxdepth 3 -type d -name src | sort)
INC="$INC -I $SRC/modules/icefloe/src/interfaces/FAST/"

rc=0
if ! ( cd "$SRC" && "$REG" modules/servodyn/src/ServoDyn_Registry.txt -O "$WORK/servodyn" $INC ) >"$WORK/servodyn.log" 2>&1; then
  echo "openfast_registry failed for ServoDyn_Registry.txt:"; tail -5 "$WORK/servodyn.log"; exit 2
fi
if ! ( cd "$SRC" && "$REG" modules/openfast-library/src/FAST_Registry.txt -O "$WORK/fast" -noextrap $INC ) >"$WORK/fast.log" 2>&1; then
  echo "openfast_registry failed for FAST_Registry.txt:"; tail -5 "$WORK/fast.log"; exit 2
fi

for pair in "servodyn/ServoDyn_Types.f90 modules/servodyn/src/ServoDyn_Types.f90" \
            "fast/FAST_Types.f90 modules/openfast-library/src/FAST_Types.f90"; do
  set -- $pair
  if ! diff -u "$WORK/$1" "$SRC/$2" > "$WORK/$(basename "$1").diff"; then
    echo "DRIFT: $2 differs from generated output:"; head -40 "$WORK/$(basename "$1").diff"; rc=1
  else
    echo "OK: $2 matches generated output"
  fi
done

[ $rc -eq 0 ] && echo "PASS: registry and checked-in *_Types.f90 are in sync" \
              || echo "FAIL: regenerate the types (or fix the registry) and re-run"
exit $rc
