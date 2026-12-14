#!/usr/bin/env bash
# Usage : download_fastq.sh manifest.tsv outdir [njobs] [nruns(0=tous)]
set -euo pipefail
manifest=$1; out=$2; jobs=${3:-4}; nruns=${4:-0}
mkdir -p "$out"

dl() {
  local out=$1 run=$2 ftp=$3 md5=$4 f try i
  IFS=';' read -ra U <<< "$ftp"; IFS=';' read -ra M <<< "$md5"
  for i in "${!U[@]}"; do
    f="$out/$(basename "${U[$i]}")"
    for try in 1 2 3; do
      curl -fsSL -C - --retry 5 --retry-all-errors --retry-delay 10 --max-time 1800 -o "$f" "https://${U[$i]}" || true
      if [[ -f $f && $(md5sum "$f" | cut -d' ' -f1) == "${M[$i]}" ]]; then break; fi
      rm -f "$f"
    done
    [[ -f $f ]] || { echo "FAIL $run $(basename "${U[$i]}")" >&2; return 1; }
  done
  echo "OK $run"
}
export -f dl

tail -n +2 "$manifest" \
  | awk -F'\t' -v n="$nruns" 'n==0 || NR<=n {print $1"\t"$5"\t"$6}' \
  | while IFS=$'\t' read -r run ftp md5; do printf '%s\0%s\0%s\0' "$run" "$ftp" "$md5"; done \
  | xargs -0 -n3 -P "$jobs" bash -c 'dl "'"$out"'" "$0" "$1" "$2"'
