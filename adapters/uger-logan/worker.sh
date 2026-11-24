#!/bin/bash
# One UGER array task = one plan run. Streams its Logan object through zstd and
# the exact 31-mer scanner; nothing but matching rows reaches disk. Submitted by
# submit.sh, which passes PLAN, OUT and CONFIG with -v.
set -euo pipefail
: "${SGE_TASK_ID:?run as a UGER array task}"
: "${PLAN:?}" "${OUT:?}" "${CONFIG:?}"
# shellcheck source=/dev/null
source "$CONFIG"
export CXX OMP_NUM_THREADS=1
echo "task=$SGE_TASK_ID host=$(hostname) start=$(date -u +%FT%TZ) $(grep Cpus_allowed_list /proc/self/status)"

tmp=$(mktemp -d "${TMPDIR:-/tmp}/logan.XXXXXX")
trap 'rm -rf "$tmp"' EXIT
"$ALLELIC_PYTHON" -c 'import sys; from allelic_detection.logan import build_scanner; build_scanner(sys.argv[1])' \
  "$tmp/scan_unitigs"

args=(logan-scan --plan "$PLAN" --out "$OUT" --unit "$SGE_TASK_ID" --scanner "$tmp/scan_unitigs" --zstd "$ZSTD")
[[ -n "${RECEIPT:-}" ]] && args+=(--receipt "$RECEIPT")
"$ALLELIC_PYTHON" -m allelic_detection "${args[@]}"
