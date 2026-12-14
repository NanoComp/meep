#!/bin/bash
# Build two refs of this repository and compare their bitwise-harness manifests.
#
#   compare_refs.sh <base-ref> <head-ref>        base vs head, no backend
#   compare_refs.sh --backend <names> <ref>      ref vs the same ref with each backend in the
#                                                comma-separated list <names>
#
# Environment:
#   MEEP_CONFIGURE_FLAGS  configure flags (default: maintainer mode, shared, MPI, Python)
#   EXTRA_CONFIGURE       appended to the configure flags (e.g. --enable-single)
#   RANKS, THREADS        harness matrix (default "1 2" and "1")
#   BITWISE_OUT           work directory (default /tmp/bitwise)
#   PYTHON, MPIRUN        interpreter and MPI launcher (default python3, mpirun)
#
# Each tree is linked with an rpath to its own src/.libs, so that the two sides cannot load
# the same installed libmeep and pass trivially.
set -euo pipefail

BACKEND=""
if [ "${1:-}" = "--backend" ]; then
  BACKEND="$2"
  shift 2
fi
BASE="$1"
HEAD_REF="${2:-$1}"

OUT="${BITWISE_OUT:-/tmp/bitwise}"
FLAGS="${MEEP_CONFIGURE_FLAGS:---enable-maintainer-mode --enable-shared --with-mpi --with-python} ${EXTRA_CONFIGURE:-}"
RANKS="${RANKS:-1 2}"
THREADS="${THREADS:-1}"
PYTHON="${PYTHON:-python3}"
MPIRUN="${MPIRUN:-mpirun}"
JOBS="${BITWISE_JOBS:-8}"
mkdir -p "$OUT"

SRC="$(git rev-parse --show-toplevel)"
HARNESS="$SRC/tests/bitwise" # both sides run the head's harness, so the matrices match

build_ref() {
  local sha dir
  sha="$(git -C "$SRC" rev-parse --short "$1")"
  dir="$OUT/tree-$sha-$(echo "$FLAGS" | md5sum | cut -c1-8)"
  if [ ! -f "$dir/.built" ]; then
    rm -rf "$dir"
    git -C "$SRC" worktree prune
    git -C "$SRC" worktree add --detach "$dir" "$sha" >/dev/null
    (
      cd "$dir" || exit 1
      # shellcheck disable=SC2086
      sh autogen.sh $FLAGS PYTHON="$PYTHON" LDFLAGS="-Wl,-rpath,$dir/src/.libs ${LDFLAGS:-}" \
        >"$dir/configure.out" 2>&1 || { tail -40 "$dir/configure.out"; exit 1; }
      make -j"$(nproc)" >"$dir/make.out" 2>&1 || { grep -E 'error' "$dir/make.out" | head -40; exit 1; }
    ) >&2 || return 1 # (set -e does not apply inside command substitution)
    touch "$dir/.built"
  fi
  echo "$dir"
}

run_matrix() { # tree, output manifest, [backend]
  local args=()
  [ -n "${3:-}" ] && args+=(--backend "$3")
  # shellcheck disable=SC2086
  PYTHONPATH="$1/python:${PYTHONPATH:-}" LD_LIBRARY_PATH="$1/src/.libs:${LD_LIBRARY_PATH:-}" \
    "$PYTHON" "$HARNESS/run_matrix.py" --out "$2" --ranks $RANKS --threads $THREADS \
    --python "$PYTHON" --mpirun "$MPIRUN" --jobs "$JOBS" "${args[@]}"
}

BASE_DIR="$(build_ref "$BASE")" || exit 1
if [ -n "$BACKEND" ]; then
  run_matrix "$BASE_DIR" "$OUT/cpu.json"
  status=0
  for b in ${BACKEND//,/ }; do
    run_matrix "$BASE_DIR" "$OUT/$b.json" "$b"
    echo "== cpu vs $b"
    "$PYTHON" "$HARNESS/compare_manifests.py" "$OUT/cpu.json" "$OUT/$b.json" || status=1
  done
  exit $status
else
  HEAD_DIR="$(build_ref "$HEAD_REF")" || exit 1
  run_matrix "$BASE_DIR" "$OUT/base.json"
  run_matrix "$HEAD_DIR" "$OUT/head.json"
  "$PYTHON" "$HARNESS/compare_manifests.py" "$OUT/base.json" "$OUT/head.json"
fi
