#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"
QCC="$ROOT/../qcc"
OUTDIR="$ROOT/pressure_split_compare"

mkdir -p "$OUTDIR"

build_and_run() {
  local src="$1"
  local base="$2"
  local split="$3"
  local tag
  local exe
  local log

  if [[ "$split" == "1" ]]; then
    tag="split"
  else
    tag="unsplit"
  fi

  exe="$OUTDIR/${base}_${tag}"
  log="$OUTDIR/${base}_${tag}.log"

  (
    cd "$ROOT"
    "$QCC" -O2 -DSPLIT_PRESSURE="$split" -o "$exe" "$src" -lm
  )
  "$exe" > /dev/null 2> "$log"
}

build_and_run "capwave-pressure-compare.c" "capwave" 0
build_and_run "capwave-pressure-compare.c" "capwave" 1
build_and_run "gravity-pressure-compare.c" "gravity" 0
build_and_run "gravity-pressure-compare.c" "gravity" 1
build_and_run "spurious-pressure-compare.c" "spurious" 0
build_and_run "spurious-pressure-compare.c" "spurious" 1

cat "$OUTDIR"/capwave_*.log "$OUTDIR"/gravity_*.log "$OUTDIR"/spurious_*.log \
  | rg '^RESULT ' > "$OUTDIR/results.txt"

echo "Summary written to $OUTDIR/results.txt"
echo

awk '
$2 == "capwave" || $2 == "gravity" {
  key = $2 ":" $4
  err[key, $3] = $5
}
END {
  print "Wave tests"
  for (k in err)
    if (err[k, "unsplit"] != "" && err[k, "split"] != "")
      printf "%s unsplit=%g split=%g ratio=%g\n",
        k, err[k, "unsplit"], err[k, "split"],
        err[k, "split"]/err[k, "unsplit"]
}' "$OUTDIR/results.txt"

awk '
$2 == "spurious" {
  key = "level=" $4 ",La=" $5
  u[key, $3] = $6
  rms[key, $3] = $8
  kap[key, $3] = $10
}
END {
  print ""
  print "Spurious-current tests"
  for (k in u)
    if (u[k, "unsplit"] != "" && u[k, "split"] != "")
      printf "%s umax_ratio=%g shape_rms_ratio=%g kappa_ratio=%g\n",
        k,
        u[k, "split"]/u[k, "unsplit"],
        rms[k, "split"]/rms[k, "unsplit"],
        kap[k, "split"]/kap[k, "unsplit"]
}' "$OUTDIR/results.txt"
