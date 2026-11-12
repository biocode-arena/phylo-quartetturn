#!/usr/bin/env bash
set -euo pipefail
HERE="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"
if [[ ! -x "$HERE/treebuild" ]]; then
  "$HERE/build.sh"
fi
export OMP_NUM_THREADS="${3:-1}"
export OMP_DYNAMIC=false
exec "$HERE/treebuild" "$1" "$2" "${3:-1}"

