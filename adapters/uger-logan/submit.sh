#!/bin/bash
# Submit a Logan plan as a UGER array, one task per plan run.
#
#   submit.sh --plan PLAN.json --out SCAN_DIR --config config.sh [--units 1-1] [--receipt R.json]
#
# Run on a login host: it only counts plan entries with jq and calls qsub.
# Pilot with --units 1-1, check SCAN_DIR/<run>/_SUCCESS, then submit the rest.
# Completed runs are skipped, so resubmitting the full range retries failures only.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
units="" receipt=""
while (($#)); do
  case "$1" in
    --plan) plan=$(readlink -f "$2"); shift 2 ;;
    --out) out=$(readlink -f "$2"); shift 2 ;;
    --config) config=$(readlink -f "$2"); shift 2 ;;
    --units) units=$2; shift 2 ;;
    --receipt) receipt=$(readlink -f "$2"); shift 2 ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
done
: "${plan:?--plan}" "${out:?--out}" "${config:?--config}"
for p in "$plan" "$out" "$config" "$here/worker.sh" ${receipt:+"$receipt"}; do
  case "$p" in
    /tmp/*|/var/*|/Users/*|/private/*|/Volumes/*) echo "not on shared storage (use the cluster path): $p" >&2; exit 2 ;;
  esac
done
# shellcheck source=/dev/null
source "$config"
n=$(jq '.runs | length' "$plan")
units=${units:-1-$n}
mkdir -p "$out/logs"

set +eu
source /broad/software/scripts/useuse >/dev/null 2>&1
reuse -q UGER >/dev/null 2>&1
set -eu
command -v qsub >/dev/null || { echo "qsub not found" >&2; exit 1; }

job=$(qsub -terse -q "$QUEUE" -N logan_scan -j y -R yes \
  -l h_rt="$H_RT" -l h_vmem="$H_VMEM" -l os="$OS_FAMILY" -hard -binding linear:1 \
  -t "$units" -tc "$MAX_CONCURRENT" \
  -v PLAN="$plan",OUT="$out",CONFIG="$config",RECEIPT="$receipt" \
  -o "$out/logs/logan.\$JOB_ID.\$TASK_ID.log" "$here/worker.sh")
job=${job%%.*}
[[ "$job" =~ ^[0-9]+$ ]] || { echo "could not parse job id from qsub: $job" >&2; exit 1; }
plan_id=$(jq -r '.plan_id' "$plan")
printf '%s\t%s\t%s\t%s\n' "$(date -u +%FT%TZ)" "$job" "$units" "$plan_id" >> "$out/submissions.tsv"
echo "$job"
