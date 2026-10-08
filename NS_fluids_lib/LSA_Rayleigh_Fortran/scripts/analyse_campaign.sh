#!/bin/bash
# =====================================================================
# analyse_campaign.sh -- every post-processing step, after the solver runs.
# =====================================================================
# Runs on the files the sweep left in runs/ and writes everything to runs/analysis/. Each step is skipped when its output already exists, so the script may be re-run after more cases finish and only the new work is done. It needs no Python; the figures are drawn afterwards from runs/analysis on a workstation.
#
# What it does, following the recommendations of the September 2026 evidence report:
#
#   1. records   run_lsa record on every interface-amplitude record: the admissible-window growth rate (after the startup transient, before a/r0 = 0.1), with the window and a start-time sensitivity table printed beside it -> runs/analysis/records/<label>.txt and .csv
#   2. export    for every perturbed case with a .base twin, the matched perturbation sequence Q_p - Q_b written once as a lossless binary (run_lsa export) -> runs/analysis/<label>/export. Every later DMD runs from this file, not from the plotfiles, which are then no longer needed for the analysis.
#   3. dmd       run_lsa analyse on the export over the SAME window the interface fit used, with the singular values, eigenvalues, residual and leading modes archived -> runs/analysis/<label>/dmd
#   4. converge  the DMD sensitivity study: start offset x snapshot count x sampling stride x rank -> runs/analysis/<label>/converge.csv
#   4b. linearity  full-state proportionality of the amplitude set at k r0 = 0.7 (run_lsa linearity) -> runs/analysis/linearity_16.txt
#   5. summary   one line per case comparing the interface rate, the DMD rate and theory -> runs/analysis/summary.csv
#
# Submit as a small job after the arrays (scripts/submit_campaign.sh does this with a dependency), or run directly in an interactive allocation:
#
#     sbatch -A genacc_q -n 1 -c 4 -t 04:00:00 --mem=16G scripts/analyse_campaign.sh
#
# Environment: FIELDS (default x_velocity,y_velocity), WEIGHT (default volume), RUNROOT (default runs), FORCE=1 to redo steps whose output exists.
# ---------------------------------------------------------------------
set -u
cd "${SLURM_SUBMIT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"

RUNROOT="${RUNROOT:-runs}"
OUT="$RUNROOT/analysis"
FIELDS="${FIELDS:-x_velocity,y_velocity}"
WEIGHT="${WEIGHT:-volume}"
FORCE="${FORCE:-0}"
mkdir -p "$OUT/records"

[[ -x bin/run_lsa ]] || { echo "bin/run_lsa missing; run make first" >&2; exit 1; }

need () { [[ "$FORCE" == 1 || ! -e "$1" ]]; }

# k r0 of a case: from its deck header, else from the summary.
kr0_of () {
  local label="$1" k
  k=$(awk '/^#[ \t]*k r0[ \t]*=/{print $NF; exit}' "$RUNROOT/$label/inputs" 2>/dev/null)
  [[ -z "$k" ]] && k=$(awk -F'\t' -v l="$label" '$1==l{k=$2} END{print k}' "$RUNROOT"/summary.tsv "$RUNROOT"/array/summary_*.tsv 2>/dev/null)
  echo "${k:-0.7}"
}

# --- 1. interface records ---------------------------------------------
echo "== 1. interface-amplitude records"
for rec in "$RUNROOT"/records/*.dat; do
  [[ -e "$rec" ]] || continue
  label=$(basename "$rec" .dat)
  case "$label" in *.base) continue ;; esac
  txt="$OUT/records/$label.txt"
  if need "$txt"; then
    k=$(kr0_of "$label")
    ./bin/run_lsa record --record "$rec" --kr0 "$k" --csv "$OUT/records/$label.csv" \
        --starts-t "$(awk 'NR>1 && $1+0>0 {t[n++]=$1} END{for(i=1;i<=5;i++) printf "%s%s", (i>1?",":""), t[int(n*(0.45+0.08*i))]}' "$rec")" \
        > "$txt" 2>&1 || true
    echo "  $label: $(grep -E 'growth rate s' "$txt" | head -1)"
  fi
done

# --- 2-4. twin pairs ---------------------------------------------------
echo "== 2-4. twin pairs: export, DMD, sensitivity"
for bdir in "$RUNROOT"/*.base; do
  [[ -d "$bdir" ]] || continue
  label=$(basename "$bdir" .base)
  pdir="$RUNROOT/$label"
  [[ -d "$pdir" ]] || continue
  dest="$OUT/$label"; mkdir -p "$dest"
  k=$(kr0_of "$label")

  if need "$dest/export/perturbation.bin"; then
    echo "  $label: exporting the matched perturbation sequence"
    ./bin/run_lsa export --perturbed "$pdir" --base "$bdir" --fields "$FIELDS" \
        --export "$dest/export" > "$dest/export.log" 2>&1 \
      || { echo "  $label: export FAILED, see $dest/export.log"; continue; }
  fi

  # The DMD window is the interface-fit window: snapshots with t_lo <= t <= t_hi, counted on the export's own times.
  skip=0; maxs=0
  csv="$OUT/records/$label.csv"
  if [[ -s "$csv" ]]; then
    read -r tlo thi < <(awk -F, 'NR==2{print $3, $4}' "$csv")
    skip=$(awk -v a="$tlo" '$1+0 < a-1e-9 {n++} END{print n+0}' "$dest/export/times.txt")
    maxs=$(awk -v a="$tlo" -v b="$thi" '$1+0 >= a-1e-9 && $1+0 <= b+1e-9 {n++} END{print n+0}' "$dest/export/times.txt")
  fi
  if need "$dest/dmd/summary.txt"; then
    ./bin/run_lsa analyse --from-export "$dest/export" --kr0 "$k" --weight "$WEIGHT" \
        --skip "$skip" --max-snapshots "$maxs" --archive "$dest/dmd" --save "$dest/dmd.json" \
        > "$dest/dmd.log" 2>&1 || true
    echo "  $label: DMD (snapshots $skip+1 .. $((skip+maxs))): $(grep -E 'DMD: leading' "$dest/dmd.log" | head -1)"
  fi
  if need "$dest/converge.csv"; then
    # Same upper end as the fit; start offsets at 1/2, 3/4, 1 and 5/4 of the admissible start, so that the table shows how the rate moves as the startup transient is included or excluded (the start-time sensitivity of the report), crossed with sampling strides and ranks.
    hi=$(( skip + maxs )); (( maxs == 0 )) && hi=0
    starts="$((skip/2)),$((3*skip/4)),$skip,$((skip + maxs/4))"
    ./bin/run_lsa converge --from-export "$dest/export" --kr0 "$k" --weight "$WEIGHT" \
        --max-snapshots "$hi" --starts "$starts" --strides 1,2,4 --ranks 4,8,16,0 \
        --csv "$dest/converge.csv" > "$dest/converge.log" 2>&1 || true
    echo "  $label: sensitivity table $(grep -c . "$dest/converge.csv" 2>/dev/null) lines"
  fi
done

# --- 4b. proportionality over the full record ------------------------
# Full-state |Q'| proportionality across the amplitude set of campaign_16.txt, if all its runs exist: eps = 2.5e-3 (sw070_16), 5e-3 (lin050_16), 1e-2 (lin100_16), one twin sw070_16.base. Runs are matched by time, so they must share the plot cadence, which they do by construction.
if [[ -d "$RUNROOT/sw070_16.base" && -d "$RUNROOT/sw070_16" && -d "$RUNROOT/lin050_16" && -d "$RUNROOT/lin100_16" ]] && need "$OUT/linearity_16.txt"; then
  echo "== 4b. proportionality (k r0 = 0.7, 16 cells)"
  eps_sw=$(awk '$1=="ns.radblob"{print $3; exit}' "$RUNROOT/sw070_16/inputs")
  ./bin/run_lsa linearity --base "$RUNROOT/sw070_16.base" --kr0 0.7 --fields "$FIELDS" \
      --case "${eps_sw}=$RUNROOT/sw070_16" --case "5e-3=$RUNROOT/lin050_16" \
      --case "1e-2=$RUNROOT/lin100_16" > "$OUT/linearity_16.txt" 2>&1 || true
  grep -E "verdict|spread" "$OUT/linearity_16.txt" | sed 's/^/  /'
fi

# --- 5. summary ----------------------------------------------------------
echo "== 5. summary"
sum="$OUT/summary.csv"
echo "label,kr0,t_lo,t_hi,n,rate_interface,efolds,settled,rate_dmd,dmd_residual,visc_exact,inviscid" > "$sum"
for csv in "$OUT"/records/*.csv; do
  [[ -e "$csv" ]] || continue
  label=$(basename "$csv" .csv)
  row=$(awk -F, 'NR==2{print $2","$3","$4","$5","$6","$8","$9}' "$csv")
  rd=$(awk -F'= *' '/^leading_stationary_growth_rate/{print $2}' "$OUT/$label/dmd/summary.txt" 2>/dev/null)
  rr=$(awk -F'= *' '/^reduced_map_residual/{print $2}' "$OUT/$label/dmd/summary.txt" 2>/dev/null)
  th=$(awk -F, 'NR==2{print $11","$12}' "$csv")
  echo "$label,$row,${rd:-},${rr:-},$th" >> "$sum"
done
if command -v column >/dev/null 2>&1; then column -t -s, "$sum"; else cat "$sum"; fi
echo "written to $OUT"
