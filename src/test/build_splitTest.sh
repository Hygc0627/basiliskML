#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"
QCC="$ROOT/../qcc"
OUT="$ROOT/splitTest"

mkdir -p "$OUT/capwave" "$OUT/gravity" "$OUT/spurious"

build_run_case() {
  local src="$1"
  local outdir="$2"
  local basename="$3"
  local split="$4"
  local tag

  if [[ "$split" == "1" ]]; then
    tag="split"
  else
    tag="unsplit"
  fi

  (
    cd "$ROOT"
    "$QCC" -O2 -DSPLIT_PRESSURE="$split" -o "$outdir/${basename}_${tag}" "$src" -lm
  )
  (
    cd "$outdir"
    "./${basename}_${tag}" > /dev/null 2> "${basename}_${tag}.log"
  )
}

# Existing accuracy comparisons
build_run_case "capwave-pressure-compare.c" "$OUT/capwave" "capwave_compare" 0
build_run_case "capwave-pressure-compare.c" "$OUT/capwave" "capwave_compare" 1
build_run_case "gravity-pressure-compare.c" "$OUT/gravity" "gravity_compare" 0
build_run_case "gravity-pressure-compare.c" "$OUT/gravity" "gravity_compare" 1
build_run_case "spurious-pressure-compare.c" "$OUT/spurious" "spurious_compare" 0
build_run_case "spurious-pressure-compare.c" "$OUT/spurious" "spurious_compare" 1

# Visual runs
build_run_case "capwave-pressure-visual.c" "$OUT/capwave" "capwave_visual" 0
build_run_case "capwave-pressure-visual.c" "$OUT/capwave" "capwave_visual" 1
build_run_case "gravity-pressure-visual.c" "$OUT/gravity" "gravity_visual" 0
build_run_case "gravity-pressure-visual.c" "$OUT/gravity" "gravity_visual" 1
build_run_case "spurious-pressure-visual.c" "$OUT/spurious" "spurious_visual" 0
build_run_case "spurious-pressure-visual.c" "$OUT/spurious" "spurious_visual" 1

# Collect concise results
cat "$OUT/capwave"/capwave_compare_*.log | rg '^RESULT ' > "$OUT/capwave/results.txt"
cat "$OUT/gravity"/gravity_compare_*.log | rg '^RESULT ' > "$OUT/gravity/results.txt"
cat "$OUT/spurious"/spurious_compare_*.log | rg '^RESULT ' > "$OUT/spurious/results.txt"

awk '
$2=="capwave"{k=$4; v[k,$3]=$5}
END{
  print "resolution unsplit split ratio"
  for (k in v)
    if (v[k,"unsplit"] != "" && v[k,"split"] != "")
      printf "%s %.10g %.10g %.10g\n", k, v[k,"unsplit"], v[k,"split"], v[k,"split"]/v[k,"unsplit"]
}' "$OUT/capwave/results.txt" | sort -n > "$OUT/capwave/summary.txt"

awk '
$2=="gravity"{k=$4; v[k,$3]=$5}
END{
  print "resolution unsplit split ratio"
  for (k in v)
    if (v[k,"unsplit"] != "" && v[k,"split"] != "")
      printf "%s %.10g %.10g %.10g\n", k, v[k,"unsplit"], v[k,"split"], v[k,"split"]/v[k,"unsplit"]
}' "$OUT/gravity/results.txt" | sort -n > "$OUT/gravity/summary.txt"

awk '
$2=="spurious"{k=$5; u[k,$3]=$6; r[k,$3]=$8; c[k,$3]=$10}
END{
  print "Laplace umax_unsplit umax_split umax_ratio shapeRMS_ratio kappa_ratio"
  for (k in u)
    if (u[k,"unsplit"] != "" && u[k,"split"] != "")
      printf "%s %.10g %.10g %.10g %.10g %.10g\n", k, u[k,"unsplit"], u[k,"split"], u[k,"split"]/u[k,"unsplit"], r[k,"split"]/r[k,"unsplit"], c[k,"split"]/c[k,"unsplit"]
}' "$OUT/spurious/results.txt" | sort -n > "$OUT/spurious/summary.txt"

# Plots
(
  cd "$ROOT/.."
  gnuplot "test/plot_capwave_pressure_compare.gp"
  gnuplot "test/plot_gravity_pressure_compare.gp"
  gnuplot "test/plot_spurious_pressure_compare.gp"
)

mv -f "$ROOT/../capwave-pressure-snapshots.png" "$OUT/capwave/"
mv -f "$ROOT/../capwave-pressure-amplitude.png" "$OUT/capwave/"
mv -f "$ROOT/../gravity-pressure-snapshots.png" "$OUT/gravity/"
mv -f "$ROOT/../gravity-pressure-amplitude.png" "$OUT/gravity/"
mv -f "$ROOT/../spurious-pressure-snapshots.png" "$OUT/spurious/"
mv -f "$ROOT/../spurious-pressure-umax.png" "$OUT/spurious/"

cat > "$OUT/README.txt" <<'EOF'
splitTest directory layout

capwave/
  results.txt   raw split/unsplit error lines
  summary.txt   condensed accuracy comparison
  capwave-pressure-snapshots.png
  capwave-pressure-amplitude.png

gravity/
  results.txt
  summary.txt
  gravity-pressure-snapshots.png
  gravity-pressure-amplitude.png

spurious/
  results.txt
  summary.txt
  spurious-pressure-snapshots.png
  spurious-pressure-umax.png
EOF

echo "splitTest written to $OUT"
