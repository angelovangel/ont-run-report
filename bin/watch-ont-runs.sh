#!/usr/bin/env bash
# Usage: watch-ont-runs.sh DATA_DIR OUT_DIR   (one pass; run it from a timer)
set -uo pipefail
data=${1:?data dir}; out=${2:?output dir}
settle=${SETTLE_MIN:-5}      # files must be unchanged for this many minutes
max_age=${MAX_AGE_DAYS:-7}   # ignore runs that finished earlier than this
ss_wait=${SUMMARY_WAIT_MIN:-60}  # wait this long for a missing sequencing summary
gen=${ONT_REPORT:-$(cd "$(dirname "$0")" && pwd)/generate-ont-report.py}
mkdir -p "$out"

find "$data" -name 'final_summary_*.txt' -mtime "-$max_age" -print0 |
while IFS= read -r -d '' fs; do
  dir=$(dirname "$fs")
  id=$(basename "$fs" .txt); id=${id#final_summary_}
  report="$out/$id.html"
  [ -e "$report" ] && continue                          # already done
  files=("$dir/pore_activity_$id.csv" "$dir/throughput_$id.csv")
  [ -e "${files[0]}" ] && [ -e "${files[1]}" ] || continue
  # The sequencing summary adds the Nx plot. If MinKNOW lists one that isn't
  # there yet, wait for it, then report without it.
  ss="$dir/sequencing_summary_$id.txt"
  if [ -e "$ss" ]; then
    files+=("$ss")
  elif grep -q '^sequencing_summary_file=[^[:space:]]' "$fs"; then
    [ -n "$(find "$fs" -mmin "-$ss_wait")" ] && continue
    echo "NOTE $id: sequencing summary missing, no Nx plot" >&2
  fi
  [ -n "$(find "$dir" -maxdepth 1 -name "*_$id.*" -mmin "-$settle")" ] && continue

  sample=$(sed -n 's/^sample_id=//p' "$fs" | tr -d '\r')
  args=(-o "$report.tmp" -t "ONT run ${sample:-$id}")
  [ -n "$sample" ] && args+=(-l "$id=$sample")
  log="$out/$id.log"; : > "$log"
  make_report() { python3 "$gen" "$@" "${args[@]}" >> "$log" 2>&1 < /dev/null; }
  ok=1
  if ! make_report "${files[@]}"; then
    ok=0
    # An unusable summary shouldn't cost the whole report: retry without it.
    if [ "${#files[@]}" -gt 2 ]; then
      echo "--- retrying without the sequencing summary ---" >> "$log"
      if make_report "${files[@]:0:2}"; then
        ok=1; echo "NOTE $id: sequencing summary unusable, no Nx plot (see $log)" >&2
      fi
    fi
  fi
  if [ "$ok" = 1 ]; then
    mv "$report.tmp" "$report"; echo "OK   $id"
  else
    rm -f "$report.tmp"; echo "FAIL $id (see $log)" >&2
  fi
done
