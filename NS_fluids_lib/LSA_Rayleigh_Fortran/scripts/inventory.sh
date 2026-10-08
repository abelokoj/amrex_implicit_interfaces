#!/bin/bash
# =====================================================================
# inventory.sh -- what data already exists on this machine.
# =====================================================================
# Lists every case directory under one or more run roots and reports what it holds, so that nothing is recomputed that is already on disk. It reads only small text files (decks, plotfile Headers, solver logs, records); it never opens the large FAB data, and it changes nothing.
#
# Run on the cluster from LSA_Rayleigh_Fortran, on a login node (it is light):
#
#     scripts/inventory.sh                       # runs/
#     scripts/inventory.sh runs /gpfs/research/scratch/$USER/lsa_runs
#     scripts/inventory.sh --du runs             # also the disk use per case (slower)
#
# Output: a readable table on stdout, and the same as TSV in inventory_<host>_<date>.tsv in the current directory. Copy that file back (or paste the table) so the run plan can be checked against it.
#
# Columns
#   label        case directory name
#   kr0 eps      from the deck (k r0 from its header comment, eps = ns.radblob)
#   grid         amr.n_cell
#   zlen rmax    geometry.prob_hi
#   dt pint      ns.fixed_dt and amr.plot_int
#   plt          number of nddataPLT plotfiles; first-last step; 'u' if the step spacing is uniform, 'NU' if not
#   t_last       time of the newest plotfile
#   stop         stop_time of the deck
#   done         yes if the newest plotfile is within one plot interval of stop_time (or max_step was reached)
#   chk          newest complete checkpoint (has a Header)
#   ranks        MPI ranks, from manifest.txt or the solver log
#   rec          rows in runs/records/<label>.dat ('-' if none); '+p' if a .partial record exists
#   twin         for a perturbed case: the .base directory found beside it and whether its plot cadence matches
#   use          what the data supports: DMD (matched twin plotfiles), REC (interface record or plotfiles only), PART (incomplete), NONE
# ---------------------------------------------------------------------
set -u

DU=0
roots=()
for a in "$@"; do
  case "$a" in
    --du) DU=1 ;;
    *) roots+=("$a") ;;
  esac
done
(( ${#roots[@]} == 0 )) && roots=(runs)

host=$(hostname -s 2>/dev/null || echo host)
out="inventory_${host}_$(date +%Y%m%d_%H%M).tsv"

# value of "key = value" in a deck, first occurrence, comment stripped
deckval () { awk -v k="$1" '$1==k { sub(/^[^=]*=[ \t]*/, ""); sub(/[ \t]*#.*/, ""); print; exit }' "$2" 2>/dev/null; }

# time stored in a plotfile Header: line 1 version, line 2 ncomp, ncomp names, ndim, time
plt_time () { awk 'NR==2{n=$1} NR==n+4{print $1; exit}' "$1/Header" 2>/dev/null; }

header="label\tkr0\teps\tgrid\tzlen\trmax\tdt\tpint\tplt\tsteps\tspacing\tt_last\tstop\tdone\tchk\tranks\trec\ttwin\tuse"
(( DU )) && header="$header\tdisk"
printf "%b\n" "$header" > "$out"

for root in "${roots[@]}"; do
  [[ -d "$root" ]] || { echo "no such directory: $root" >&2; continue; }
  recdir="$root/records"
  for dir in "$root"/*/; do
    dir="${dir%/}"
    label=$(basename "$dir")
    case "$label" in records|bundles|decks|array|figures) continue ;; esac
    deck="$dir/inputs"
    kr0=$(awk '/^#[ \t]*k r0[ \t]*=/{print $NF; exit}' "$deck" 2>/dev/null)
    eps=$(deckval ns.radblob "$deck")
    grid=$(deckval amr.n_cell "$deck" | tr -s ' \t' 'x')
    phi=$(deckval geometry.prob_hi "$deck")
    rmax=$(awk '{print $1}' <<< "$phi"); zlen=$(awk '{print $2}' <<< "$phi")
    dt=$(deckval ns.fixed_dt "$deck"); pint=$(deckval amr.plot_int "$deck")
    stop=$(deckval stop_time "$deck"); maxstep=$(deckval max_step "$deck")

    mapfile -t plts < <(cd "$dir" 2>/dev/null && for p in nddataPLT[0-9]*; do
                          [[ "$p" =~ ^nddataPLT[0-9]+$ && -f "$p/Header" ]] && echo "$p"
                        done | sort -V)
    nplt=${#plts[@]}
    steps="-"; spacing="-"; tlast="-"; done_="no"
    if (( nplt > 0 )); then
      first=${plts[0]#nddataPLT}; last=${plts[$((nplt-1))]#nddataPLT}
      steps="$((10#$first))-$((10#$last))"
      spacing=$(printf '%s\n' "${plts[@]}" | sed 's/nddataPLT//' | awk '{s=$1+0; if (NR>1) d[s-p]=1; p=s} END{n=0; for (k in d) n++; print (n<=1 ? "u" : "NU")}')
      tlast=$(plt_time "$dir/${plts[$((nplt-1))]}")
      if [[ -n "$stop" && -n "$tlast" ]]; then
        done_=$(awk -v t="$tlast" -v s="$stop" -v d="${dt:-0}" -v p="${pint:-0}" -v n="$((10#$last))" -v m="${maxstep:-0}" \
                'BEGIN{print ((t + 1.01*p*d >= s) || (m > 0 && n >= m)) ? "yes" : "no"}')
      fi
    fi
    chk=$(cd "$dir" 2>/dev/null && for c in chk[0-9]*; do
            [[ "$c" =~ ^chk[0-9]+$ && -f "$c/Header" ]] && echo "$c"
          done | sort -V | tail -1)
    ranks=$(awk -F'= *' '/^mpi_ranks/{r=$2} END{print r}' "$dir/manifest.txt" 2>/dev/null)
    [[ -z "$ranks" ]] && ranks=$(grep -hoE 'MPI initialized with [0-9]+' "$dir"/solver.out 2>/dev/null | tail -1 | awk '{print $4}')
    rec="-"
    if [[ -s "$recdir/$label.dat" ]]; then
      rec=$(grep -cve '^[[:space:]]*#' -e '^[[:space:]]*$' "$recdir/$label.dat" || true)
    fi
    [[ -s "$recdir/$label.dat.partial" ]] && rec="${rec}+p"

    twin="-"
    case "$label" in
      *.base) ;;
      *)
        # the twin is <label>.base, or <prefix>.base for a label like res08 / meas16
        for cand in "$root/$label.base" ; do
          if [[ -d "$cand" ]]; then
            tp=$(deckval amr.plot_int "$cand/inputs"); tdt=$(deckval ns.fixed_dt "$cand/inputs")
            tn=$(cd "$cand" && ls -d nddataPLT[0-9]* 2>/dev/null | wc -l)
            if [[ "$tp" == "$pint" && "$tdt" == "$dt" ]]; then twin="$(basename "$cand"):${tn}plt"; else twin="$(basename "$cand"):MISMATCH"; fi
          fi
        done ;;
    esac

    use="NONE"
    if (( nplt > 0 )) || [[ "$rec" != "-" ]]; then use="REC"; fi
    [[ "$done_" == "no" && $nplt -gt 0 ]] && use="PART"
    if [[ "$twin" == *plt && "$done_" == "yes" && "$spacing" == "u" ]]; then use="DMD"; fi

    line="$label\t${kr0:--}\t${eps:--}\t${grid:--}\t${zlen:--}\t${rmax:--}\t${dt:--}\t${pint:--}\t$nplt\t$steps\t$spacing\t${tlast:--}\t${stop:--}\t$done_\t${chk:--}\t${ranks:--}\t$rec\t$twin\t$use"
    if (( DU )); then line="$line\t$(du -sh "$dir" 2>/dev/null | awk '{print $1}')"; fi
    printf "%b\n" "$line" >> "$out"
  done
  # records with no run directory (e.g. copied in from an archive)
  if [[ -d "$recdir" ]]; then
    for r in "$recdir"/*.dat; do
      [[ -e "$r" ]] || continue
      l=$(basename "$r" .dat)
      [[ -d "$root/$l" ]] && continue
      n=$(grep -cve '^[[:space:]]*#' -e '^[[:space:]]*$' "$r" || true)
      printf "%b\n" "$l\t-\t-\t-\t-\t-\t-\t-\t0\t-\t-\t-\t-\t-\t-\t-\t$n\t-\tREC(record only)" >> "$out"
    done
  fi
done

if command -v column >/dev/null 2>&1; then
  column -t -s $'\t' "$out"
else
  cat "$out"
fi
echo
echo "array summaries:"; ls -1 runs/array/summary_*.tsv 2>/dev/null | sed 's/^/  /' || true
echo "free space in this file system:"; df -h . 2>/dev/null | tail -1 | sed 's/^/  /'
echo
echo "written to $out"
