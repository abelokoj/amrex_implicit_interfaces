#!/bin/bash
# =====================================================================
# Slurm submit script for the FSU Research Computing Center HPC.
# =====================================================================
# Submits the whole sweep as one batch job, so that every case in full_analysis.txt is advanced without further intervention.
#
# Submit from amrex_implicit_interfaces/NS_fluids_lib/LSA_Rayleigh_Fortran:
#
#     sbatch scripts/submit_hpc.sh
#     sbatch scripts/submit_hpc.sh my_subset.txt
#
# Then: squeue --me to watch it, scancel JOBID to stop it, and tail runs/run_all.log to follow progress.
#
# An interactive job through srun --pty is the wrong instrument for this. It ties the calculation to a live terminal, so a dropped connection ends it, and the interactive queues carry short time limits. Interactive work is for the smoke test of Step 4 and for inspecting output, not for a sweep that runs for hours or days.
#
# Two choices below deserve comment. The launcher is srun rather than mpirun, which is what the RCC documentation recommends, because srun inherits the allocation from the scheduler; this also avoids the singleton failure mode in which a launcher that cannot reach a process manager starts independent single-rank copies instead of one job. And the number of ranks is taken from SLURM_NTASKS rather than written twice, so that the value requested from the scheduler and the value passed to the solver cannot drift apart.
# ---------------------------------------------------------------------
#SBATCH --job-name=lsa_rayleigh
#SBATCH --ntasks=16
#SBATCH --time=48:00:00
# The logs go to the submission directory, not to runs/. Slurm opens these files before the first line of the script executes, so a path inside runs/ fails on a fresh checkout where runs/ does not yet exist, and the job then dies with no log to explain why. %x is the job name.
#SBATCH --output=slurm-%x-%j.out
#SBATCH --error=slurm-%x-%j.err
#SBATCH --mail-type=END,FAIL

# Slurm account. genacc_q is the general access account and allows up to fourteen days; backfill and backfill2 are limited to four hours and backfill2 may be pre-empted, so neither suits a long sweep. Replace this with an owner-based account if the group holds one.
#SBATCH --account=genacc_q

set -euo pipefail

# No "nested allocation" guard here. Slurm sets SLURM_JOB_ID inside every batch job, including this one, so the guard that previously stood here stopped every submission at once. That check belongs in scripts/submit_hpc_array.sh, which runs on the login node. What the guard was protecting against, step-level variables inherited from an outer allocation misdirecting srun, is handled instead by removing those variables, exactly as scripts/_array_task.sh does.
unset SLURM_STEP_ID SLURM_STEPID SLURM_STEP_NUM_TASKS SLURM_STEP_NODELIST
unset SLURM_PMI_FD SLURM_PMI_KVS_NO_DUP_KEYS SLURM_SRUN_COMM_HOST SLURM_SRUN_COMM_PORT

CASEFILE="${1:-full_analysis.txt}"

# The job begins in the directory from which it was submitted, which the instructions above fix as LSA_Rayleigh_Fortran. Every path below is relative to it, and every file the job writes stays inside it.
mkdir -p runs

# Load the same toolchain the solver was built with. A solver built against one MPI implementation and launched under another is a common cause of failures that appear at run time rather than at link time, so these must match what was used for 'make -j16' in NS_fluids_lib. Adjust the module names to whatever 'module list' reports on the build node.
# The module names are those confirmed on the login node with 'module avail'. They must match what was loaded when the solver was compiled, since a solver built against one MPI and launched under another fails at run time rather than at link time. Drop the version suffix to take the current default.
# Lmod's shell functions read variables that may be unset, which aborts under set -u, so nounset is lifted for the module commands only.
set +u
module purge
module load gnu/13
module load openmpi
set -u

echo "job $SLURM_JOB_ID on $SLURM_JOB_NUM_NODES node(s), $SLURM_NTASKS task(s)"
echo "started $(date)"
echo "case file: $CASEFILE"

# The analysis tools should be built once on the login node ('make'), before submission. Building here is only a fallback for a missing build, because a rebuild inside a job rewrites bin/ and build/ while any other job using this directory, such as a running array sweep, may be executing those binaries.
if [[ ! -x bin/make_inputs || ! -x bin/run_lsa || ! -x bin/dump_amplitude || ! -x bin/dump_profiles ]]; then
  echo "analysis tools missing; building them on the compute node"
  make
elif [[ -n "$(find src -name '*.f90' -newer bin/run_lsa 2>/dev/null)" ]]; then
  echo "warning: bin/ is older than the sources; results use the existing build. Run 'make' on the login node and resubmit if the change matters." >&2
fi

# LAUNCHER is read by run_all.sh in place of mpirun. SLURM_NTASKS carries the rank count granted by the scheduler.
# The status of the sweep is captured rather than left to set -e, so that the closing lines are still printed and the job is then reported to Slurm as failed when any case failed.
status=0
LAUNCHER=srun ./scripts/run_all.sh "$CASEFILE" "$SLURM_NTASKS" || status=$?

echo "finished $(date), status $status"
echo "summary written to runs/summary.tsv"
exit $status
