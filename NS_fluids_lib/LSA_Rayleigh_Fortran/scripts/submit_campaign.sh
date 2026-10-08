#!/bin/bash
# =====================================================================
# submit_campaign.sh -- submit the October 2026 campaign in one command.
# =====================================================================
# Submits each case file as its own Slurm array with the rank count that suits its grids, then one small post-processing job that waits for all of them (--dependency=afterany) and runs scripts/analyse_campaign.sh. Run on a login node, from LSA_Rayleigh_Fortran, after scripts/inventory.sh has been checked:
#
#     scripts/submit_campaign.sh                 # campaign_16_wide (32 ranks) + campaign_16 (16 ranks)
#     TWINS_RANKS=16 scripts/submit_campaign.sh  # also campaign_twins.txt on 16 ranks (the partners' rank count)
#     LONGBOX=1 scripts/submit_campaign.sh       # also the optional long box
#
# Cases whose record already exists in runs/records are skipped by the runner, so resubmitting after a time-out only does the unfinished work.
#
# Settings (environment): ACCOUNT (genacc_q), THROTTLE (8 tasks at once per array), PACK (unset; PACK=1 keeps each task's ranks on one node: faster communication, longer queue), WIDE_RANKS (32), MAIN_RANKS (16), and the per-array wall-clock limits WIDE_TIME, MAIN_TIME, TWINS_TIME, LONGBOX_TIME (from scripts/estimate_cost.sh, 1.5x the estimate).
# ---------------------------------------------------------------------
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$HERE"

if [[ -n "${SLURM_JOB_ID:-}" && -z "${LSA_ALLOW_NESTED:-}" ]]; then
  echo "error: run this on a login node, not inside a Slurm job (see submit_hpc_array.sh)" >&2
  exit 1
fi

export ACCOUNT="${ACCOUNT:-genacc_q}"
export THROTTLE="${THROTTLE:-8}"
WIDE_RANKS="${WIDE_RANKS:-32}"
MAIN_RANKS="${MAIN_RANKS:-16}"
ids=()

submit () {   # casefile ranks walltime
  local f="$1" n="$2" w="$3" out id
  [[ -f "$f" ]] || { echo "skip: $f not found"; return; }
  echo ">>> $f on $n ranks, $w per task"
  out=$(WALLTIME="$w" scripts/submit_hpc_array.sh "$f" "$n")
  echo "$out" | sed 's/^/    /'
  id=$(echo "$out" | awk '/^array job/{print $3}' | tail -1)
  [[ -n "$id" ]] && ids+=("$id")
}

submit campaign_16_wide.txt "$WIDE_RANKS" "${WIDE_TIME:-13:00:00}"
submit campaign_16.txt      "$MAIN_RANKS" "${MAIN_TIME:-06:00:00}"
if [[ -n "${TWINS_RANKS:-}" ]]; then
  submit campaign_twins.txt "$TWINS_RANKS" "${TWINS_TIME:-14:00:00}"
fi
if [[ -n "${LONGBOX:-}" ]]; then
  submit campaign_longbox.txt "$WIDE_RANKS" "${LONGBOX_TIME:-03:00:00}"
fi

if (( ${#ids[@]} == 0 )); then
  echo "nothing submitted"; exit 1
fi
dep="afterany:$(IFS=:; echo "${ids[*]}")"
mkdir -p runs/array
post=$(sbatch --parsable --dependency="$dep" --job-name=lsa_post \
        --account="$ACCOUNT" --ntasks=1 --cpus-per-task=4 --mem=16G \
        --time="${POST_TIME:-04:00:00}" \
        --output="runs/array/post-%j.out" --error="runs/array/post-%j.err" \
        --mail-type=END,FAIL "$HERE/scripts/_post_task.sh")
echo ">>> post-processing job ${post%%;*}, waits for: ${ids[*]}"
echo "watch with: squeue --me ; results in runs/analysis/summary.csv"
