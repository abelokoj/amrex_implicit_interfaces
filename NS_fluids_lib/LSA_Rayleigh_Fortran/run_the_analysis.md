# Running the October 2026 campaign on the FSU RCC cluster

This is the complete command sequence for the next set of runs, in the order it is executed. Every command is meant to be copied as it stands. The reasoning behind each step is kept to one or two sentences; `Running_the_Analysis_HPC_Fortran.md` covers the cluster in general and `campaign_16.txt` explains the choice of cases.

The sequence is built to finish as fast as possible:

1. **Check before running.** Find out what is already on the cluster, so that nothing is recomputed (Step 2).
2. **Run only what the study is missing.** The archived amplitude records were re-analysed (Step 0), and only the gaps they leave are in the case files.
3. **Run the cases concurrently.** Every case is an array task, with its rank count matched to its grid; the long-box wavenumbers get twice the ranks, and the longest cases go first.
4. **Stop each run when the useful data ends.** Runs end just past a/r0 = 0.1, beyond which the data are nonlinear and of no use to a linear growth rate, and they write 160 snapshots rather than more.
5. **Read the plotfiles only once.** The analysis exports the matched perturbation sequence once (a lossless binary file), and every later DMD study reads that file.

## 0. What the archived data already gives

The interface-amplitude records of the September 2026 study are now in `archived_records/`, re-analysed with the new `run_lsa record` (`archived_records/window_analysis.txt`):

| Records | Clean window before a/r0 = 0.1 | Growth rate | Status |
|---|---|---|---|
| `meas08`, `meas16`, `meas32` (k r₀ = 0.7, ε = 5 × 10⁻³) | 0.57–0.73 e-folds, settled | 0.3299, 0.3279, 0.3279 (exact viscous: 0.32937) | **keep**: these are the reference mesh study |
| `res08/16/32`, `disp040`–`disp090`, `domain06`, `pinch16/32` (ε = 2 × 10⁻²) | at most 0.24 e-folds | about 2 % low, finite-window | superseded by the small-amplitude sweep below |
| `disp020`, `disp030` | never settled | 6 % low | superseded |
| `eps005/010/040` | stop at t = 3.6, inside the transient | none | superseded by `lin*_16` |
| `disp110` (stable) | magnitude only | not fittable | superseded by `stab110_16` with signed coefficients |

No DMD output was ever kept, and `meas16` and `meas32` have no twin. Hence the campaign:

| File | Cases | Ranks per task | Estimated cost |
|---|---|---|---|
| `campaign_16_wide.txt` | dispersion sweep k r₀ = 0.2, 0.3, 0.4 with twins (ε = 0.04 Δr = 2.5 × 10⁻³, 16 cells/r₀) | 32 | 546 core-h; longest task about 8 h |
| `campaign_16.txt` | sweep k r₀ = 0.5–0.9 with twins; proportionality (`lin050_16`, `lin100_16`); time-step halving (`dts125_16`); outer wall at 6 r₀ (`dom06_16`); gas density ÷ 10 (`rhog10_16`); gas viscosity ÷ 10 (`mug10_16`); stable control (`stab110_16`) | 16 | 381 core-h; longest task about 4 h |
| `campaign_twins.txt` | `meas16.base`, `meas32.base`, made from the existing decks (`--twin-of`) | same as the partner | 187 core-h; `meas32.base` about 9 h on 32 ranks |
| `campaign_longbox.txt` (optional) | [0, 9] × [0, 72], 8 wavelengths, with twin | 32 | 59 core-h; about 1.5 h |

The estimates come from `scripts/estimate_cost.sh`. It scales the one measured speed (2 s per step for 32 × 72 cells on one core) and assumes 60 % parallel efficiency, so treat them as ±2×.

## 1. Get the code onto the cluster with git

The code lives in a private GitHub repository, `LSA_Rayleigh`, made once from your workstation (see `PUBLISH_TO_GITHUB.md` at the top of the repository). On the cluster it is cloned into your home directory, and its `LSA_Rayleigh_Fortran` folder is then installed into the solver tree, where the existing runs are and where the scripts expect the solver one level up.

**Once: give the cluster access to the private repository.** An SSH key on the cluster, registered with GitHub, lets `git clone` and `git pull` work without a password:

```bash
ssh $USER@hpc-login.rcc.fsu.edu
ssh-keygen -t ed25519 -C "rcc-$USER" -f ~/.ssh/id_ed25519_github -N ""
cat ~/.ssh/id_ed25519_github.pub          # copy this line
cat >> ~/.ssh/config <<'CFG'
Host github.com
    IdentityFile ~/.ssh/id_ed25519_github
    IdentitiesOnly yes
CFG
chmod 600 ~/.ssh/config
```

Paste the printed public key in GitHub under Settings → SSH and GPG keys → New SSH key, then check:

```bash
ssh -T git@github.com                    # "Hi abelokoj! You've successfully authenticated"
```

**Once: clone and install.**

```bash
module purge
module load gnu/13
module load openmpi
export AII=$HOME/amrex_implicit_interfaces
export LSA=$AII/NS_fluids_lib/LSA_Rayleigh_Fortran

cd $HOME
git clone git@github.com:abelokoj/LSA_Rayleigh.git
cd $HOME/LSA_Rayleigh/LSA_Rayleigh_Fortran
scripts/install_into_solver_tree.sh        # copies the code into $LSA; runs/, build/, bin/ untouched
cd $LSA
```

`install_into_solver_tree.sh` copies everything in the repository's `LSA_Rayleigh_Fortran` folder except `runs/`, `build/`, `bin/` and caches. It never deletes anything, and it keeps a dated copy of every file it replaces in `$LSA/.install_backup_<date>/`.

**Every later update.** When the code changes on the workstation and is pushed, bring it over:

```bash
cd $HOME/LSA_Rayleigh && git pull
cd LSA_Rayleigh_Fortran && scripts/install_into_solver_tree.sh
cd $LSA && make -j8 && make test
```

The cluster copy is never edited by hand, so the repository stays the single source of the code, and every result can name the commit it was made with (`git -C $HOME/LSA_Rayleigh log -1 --format=%h`).

## 2. Inventory: see what is already on the cluster

This step decides what is run. It reads only small text files, so it is safe on a login node:

```bash
cd $LSA
scripts/inventory.sh --du runs
```

If the old runs live elsewhere as well, add the other directories to the command (for example `scripts/inventory.sh --du runs ../LSA_Rayleigh_Python/runs`). The table is also saved as `inventory_<host>_<date>.tsv`. Copy it back and send it to me, so the plan below can be checked against it:

```powershell
scp $env:USERNAME@hpc-login.rcc.fsu.edu:~/amrex_implicit_interfaces/NS_fluids_lib/LSA_Rayleigh_Fortran/inventory_*.tsv .
```

How to read it for this campaign:

| Inventory shows | Action |
|---|---|
| `meas16` and `meas32` with `plt > 0`, `done = yes`, spacing `u` | Keep them. Run only `campaign_twins.txt`, on the rank count in the `ranks` column (Step 5). |
| `meas16` or `meas32` with no plotfiles (`plt = 0`) | Their DMD needs the pair to be rerun. Edit `campaign_twins.txt` as its header says (ordinary perturbed + `.base` lines). |
| `meas08` and `meas08.base` with use = `DMD` | Already DMD-ready. Nothing to run; the analysis job picks the pair up. |
| any `sw*`, `lin*`, `dts*`, `dom06_16`, `rhog10_16`, `mug10_16`, `stab110_16` already `done = yes` with a record | Skipped automatically: the runner skips a case whose record exists. |
| a case with `use = PART` (stopped early) | Resumed automatically from its newest complete checkpoint. |
| `res*`, `disp*`, `domain06`, `pinch*` plotfiles | Not needed by this campaign. Once their records and bundles are in `runs/records` and `runs/bundles`, the plotfiles can be deleted to free quota (Step 9). |

## 3. Build and test (once, on the login node)

```bash
cd $LSA
make -j8 && make test
```

The tests must end with `ALL TEST PROGRAMS PASSED` (291 assertions). The solver itself must be the optimised MPI build at commit `0b8df42`, as before. Never use a `DEBUG` build for production, because it is several times slower:

```bash
cd $AII && git log -1 --format=%h        # must print 0b8df42
ls $AII/NS_fluids_lib/amr2d.gnu.MPI.ex   # must exist; not amr2d.gnu.DEBUG.ex
```

## 4. Estimate, then smoke-test one case

Print the cost table for each file and check the wall-clock requests:

```bash
cd $LSA
scripts/estimate_cost.sh campaign_16_wide.txt 32
scripts/estimate_cost.sh campaign_16.txt 16
scripts/estimate_cost.sh campaign_twins.txt 32
```

A ten-minute smoke test confirms that the decks, the solver and the launcher work together before hours are committed. It starts `sw070_16` and stops it after the first steps:

```bash
cd $LSA
printf 'smoke_16 0.7 2.5e-3 16 4.0 4.3 160 --eps-cells 0.04\n' > /tmp/smoke_$USER.txt
srun --pty -t 00:10:00 -n 8 -A quicktest bash -c "
  module purge; module load gnu/13; module load openmpi
  LAUNCHER=srun RUNROOT=runs timeout 300 ./scripts/run_all.sh /tmp/smoke_$USER.txt 8"
grep -m3 '^STEP' runs/smoke_16/solver.out && rm -rf runs/smoke_16 runs/records/smoke_16.dat*
```

Lines beginning `STEP` mean it works. Anything else is diagnosed from `runs/smoke_16/solver.err`, before the campaign is submitted.

## 5. Submit the campaign

One command submits every array and the analysis job that waits for them:

```bash
cd $LSA
TWINS_RANKS=16 scripts/submit_campaign.sh
```

**Set `TWINS_RANKS` to the rank count that `meas16` and `meas32` used** (the `ranks` column of the inventory). If the two differ, submit the twins by hand, one line per file, each on its partner's rank count:

```bash
grep meas16.base campaign_twins.txt > twins16.txt
grep meas32.base campaign_twins.txt > twins32.txt
WALLTIME=03:00:00 scripts/submit_hpc_array.sh twins16.txt <ranks of meas16>
WALLTIME=14:00:00 scripts/submit_hpc_array.sh twins32.txt <ranks of meas32>
```

If the meas plotfiles are gone, leave `TWINS_RANKS` unset (Step 2). To add the optional long box, put `LONGBOX=1` before the command.

**What makes it fast** (all are defaults of `submit_campaign.sh`; change them with environment variables):

| Setting | Default | Why |
|---|---|---|
| `WIDE_RANKS` | 32 | `sw020`–`sw040` have 64–128 boxes of 16 × 16 and need 11 000–20 000 steps; 32 ranks keep the slowest pair under about 9 h. |
| `MAIN_RANKS` | 16 | The 64 × 96 to 96 × 144 grids have 24–54 boxes; more ranks than about one per box gains nothing. |
| `THROTTLE` | 8 | At most 8 tasks per array at once (128–256 cores), so the queue grants the arrays quickly; raising it rarely finishes sooner on a shared machine. |
| `PACK` | unset | `PACK=1` keeps each task on one node, so it runs faster but waits longer in the queue. Worth trying for the 32-rank array if the queue is short. |
| `WIDE_TIME`, `MAIN_TIME`, `TWINS_TIME` | 13, 6, 14 h | 1.5 × the estimate for the longest task. A time-out is not fatal: resubmitting resumes from the newest checkpoint. |
| solver tolerances | 1e-10 | Unchanged from the archived runs, so new and old results compare directly. `SOLVER_OPTS="mac.mac_abs_tol=1.0e-8 mac.visc_abs_tol=1.0e-8"` roughly halves the cost, but a twin must then use the same setting as its partner, and the new runs would no longer match `meas*`. |
| account | `genacc_q` | 14-day limit. `backfill2` (4 h, pre-emptible) suits only the short tasks; set `ACCOUNT=backfill2 MAIN_TIME=04:00:00` if the general queue is long, and keep `CHECK_INT` small (`export CHECK_INT=20`). |

## 6. Follow progress

```bash
squeue --me
sacct -X --starttime today --format=JobID%20,JobName%18,State,Elapsed,ExitCode
tail -f runs/array/run_<arrayjob>_<task>.log          # one task's runner log
grep -h '^\[' runs/array/run_*.log | tail -20          # all tasks, latest lines
```

A task reported `incomplete` in its summary stopped short of `stop_time`, usually at the wall-clock limit. Resubmit the same file; finished cases are skipped and unfinished ones resume:

```bash
WALLTIME=13:00:00 scripts/submit_hpc_array.sh campaign_16_wide.txt 32
```

## 7. The analysis job

It starts by itself when the arrays end (`runs/array/post-<id>.out`). To run it again by hand, for example after resubmitted tasks have finished, use the command below. Each step skips outputs that already exist; `FORCE=1` redoes them.

```bash
cd $LSA
sbatch -A genacc_q -n 1 -c 4 --mem=16G -t 04:00:00 -o runs/array/post-%j.out scripts/_post_task.sh
```

It writes `runs/analysis/`:

| Output | Content |
|---|---|
| `records/<label>.txt`, `.csv` | admissible-window growth rate of every record: window, samples, e-folds, start-time sensitivity, departure from exact viscous |
| `<label>/export/` | the matched perturbation sequence Q_p − Q_b, lossless (`perturbation.bin` + header + times) |
| `<label>/dmd/` | DMD over the same window as the interface fit: `summary.txt` (rate, rank, residual), `singular_values.txt`, `eigenvalues.txt`, `modes.bin` (10 leading modes) |
| `<label>/converge.csv` | DMD sensitivity: start offset × snapshot count × stride (1, 2, 4) × rank (4, 8, 16, by tolerance), with the residual of each |
| `linearity_16.txt` | full-state proportionality of ε = 2.5e-3, 5e-3, 1e-2 at k r₀ = 0.7 |
| `summary.csv` | one line per case: interface rate, DMD rate, residual, theory |

The same tools on single cases, for checks by hand:

```bash
./bin/run_lsa record --record runs/records/sw070_16.dat --kr0 0.7 --starts-t 8,9,10,11
./bin/run_lsa analyse --from-export runs/analysis/sw070_16/export --kr0 0.7 --weight volume --skip 100 --max-snapshots 40 --archive /tmp/dmd_test
./bin/run_lsa converge --from-export runs/analysis/sw070_16/export --kr0 0.7 --starts 60,80,100 --strides 1,2,4 --ranks 4,8,0 --csv /tmp/conv.csv
```

## 8. Bring the results home and draw the figures

`runs/analysis`, `runs/records` and `runs/bundles` are small (exports are a few MB to about 70 MB each). Copy them, not the plotfiles. On the cluster, pack them:

```bash
cd $LSA && tar -czf ~/lsa_results_$(date +%Y%m%d).tgz runs/analysis runs/records runs/bundles runs/summary.tsv runs/*/manifest.txt
```

Then fetch and unpack them in PowerShell:

```powershell
cd "C:\Users\abelo\OneDrive - Florida State University\01 FSU Grad School\03_2 FSU Spring 2023\phd program codes\LSA_Rayleigh_complete\LSA_Rayleigh_Fortran"
scp "$env:USERNAME@hpc-login.rcc.fsu.edu:~/lsa_results_*.tgz" .
tar -xzf (Get-ChildItem lsa_results_*.tgz | Sort-Object LastWriteTime | Select-Object -Last 1).Name
```

Then, on the workstation, run the figure scripts:

```bash
python plotting/plot_dispersion_sweep.py --summary runs/summary.tsv --cases 'sw0[0-9]+_16$'
python plotting/fit_stable_band.py runs/records/stab110_16.dat --kr0 1.1 --t-min 0.5 --plot figures/stable_band.pdf
python plotting/plot_results.py --help        # interface and field figures from runs/bundles
```

## 9. Free the disk once the analysis is done

When the plotfiles have been exported and `runs/analysis/<label>/dmd/summary.txt` exists, the plotfiles are no longer needed. Records, bundles, exports, decks, manifests and logs are kept, and these hold everything the thesis figures use. Delete the plotfiles only after checking the analysis:

```bash
cd $LSA
for d in runs/*/; do
  l=$(basename $d)
  if [[ -s runs/records/$l.dat && ( -s runs/analysis/$l/export/perturbation.bin || $l == *.base ) ]]; then
    echo "would remove plotfiles of $l ($(du -sh $d | cut -f1))"
    # rm -rf $d/nddataPLT* $d/MOF_PLT*        # uncomment after checking the list
  fi
done
```

Checkpoints (`chk*`) of finished cases can go as well; keep the newest one of any case marked `incomplete`.

## 10. What changed in the code for this campaign

| Feature | Where | Old-report source |
|---|---|---|
| Admissible-window growth rate of a record, with start-time sensitivity | `run_lsa record`, `src/record_mod.f90` | §5.3–5.4, §6.3 |
| Lossless matched perturbation export; DMD from it after the plotfiles are gone | `run_lsa export`, `--export`, `--from-export`, `src/archive_mod.f90` | §10, §11.1 |
| DMD archive (singular values, rank, eigenvalues, amplitudes, modes) and the reduced-map residual | `--archive`, `dmd_mod` | §11.1 |
| DMD sensitivity over start, snapshot count, stride and rank | `run_lsa converge --starts --strides --ranks --csv` | §11.1 |
| Volume-weighted (r) inner product | `--weight volume` | §10 (Euclidean norm is not energy) |
| Signed Fourier coefficients and mean(r²) in every record | `bin/dump_amplitude` (6 columns) | §8.3, §9.2 |
| Stable-band frequency and damping | `plotting/fit_stable_band.py` | §8.3 |
| ε = c Δr (dissertation eq:4_norm) | `make_inputs --eps-cells` | §5.4 |
| Long axial box of several wavelengths | `make_inputs --n-waves`, `campaign_longbox.txt` | user request ([0, 9] × [0, 72]) |
| Per-run provenance (solver commit and checksum, ranks, deck checksum, modules, job IDs) | `runs/<label>/manifest.txt` | §11.4 |
| Twin of an existing run, made from its own deck | `--twin-of` in a case line | §10 (no twin for `meas32`) |
| Any `make_inputs` option per case | extra columns in case files | §11.3 (dt, gas, wall one at a time) |
| What is on disk, before running | `scripts/inventory.sh` | — |
| Cost and wall time per case | `scripts/estimate_cost.sh` | §12.3 cost scaling |
| One-command submission plus a dependent analysis job | `scripts/submit_campaign.sh`, `scripts/analyse_campaign.sh` | — |
| Code delivered by git: private repository, clone on the cluster, install into the solver tree without touching runs | `PUBLISH_TO_GITHUB.md`, `scripts/install_into_solver_tree.sh`, `SOLVER_EXE` in `run_all.sh` | — |
