#!/bin/sh
# Run a Snakemake target inside whole-node SLURM jobs, one after another.
#
# Each job drives Snakemake with profiles/local on the GPUs it was given. The
# job submits its successor first, held until this job ends. Before the time
# limit, SLURM sends SIGINT to this script, which passes it to Snakemake and
# its jobs. Snakemake exits without a stale lock, and the successor reruns the
# jobs that were cut off. When Snakemake ends on its own, the job cancels its
# successor and the chain stops.
#
# usage: scripts/node_chain.sh <sbatch options> -- <snakemake arguments>
#   e.g. scripts/node_chain.sh -p gpuh200 --gres=gpu:8 -c 64 -t 1-0 -- \
#          train --configfile config/<run_id>/config.yaml
# Request the GPUs explicitly (--gres=gpu:N). Where cgroups hide GPUs a job did
# not request, an exclusive node alone leaves nvidia-smi with none to list.
# CHAIN_GRACE (seconds, default 300) is how long before the limit SIGINT comes.
# SLURM may send it up to a minute late.
#
# POSIX sh. Beyond POSIX it needs setsid (util-linux) and env --default-signal
# (GNU coreutils 8.31 or later).
set -u

newline='
'

# chain_sbatch <job name> <n> <n Snakemake arguments> [sbatch options]
# Submit this script with the chain's sbatch options, then the given ones.
chain_sbatch() {
	job_name=$1
	n_snakemake=$2
	shift 2
	set -- "$@" \
		--job-name="$job_name" \
		--output=logs/chain/%x.%j.out \
		--signal="B:INT@${CHAIN_GRACE:-300}" \
		"$CHAIN_SCRIPT"
	while [ "$n_snakemake" -gt 0 ]; do
		set -- "$@" "$1"
		shift
		n_snakemake=$((n_snakemake - 1))
	done
	n_rest=$#
	old_ifs=$IFS
	IFS=$newline
	set -f
	for option in $CHAIN_SBATCH_OPTIONS; do
		set -- "$@" "$option"
	done
	set +f
	IFS=$old_ifs
	while [ "$n_rest" -gt 0 ]; do
		set -- "$@" "$1"
		shift
		n_rest=$((n_rest - 1))
	done
	sbatch "$@"
}

if [ -z "${SLURM_JOB_ID:-}" ]; then
	CHAIN_SBATCH_OPTIONS=
	while [ $# -gt 0 ] && [ "$1" != -- ]; do
		CHAIN_SBATCH_OPTIONS=$CHAIN_SBATCH_OPTIONS$1$newline
		shift
	done
	[ "${1:-}" = -- ] || {
		echo "usage: $0 <sbatch options> -- <snakemake arguments>" >&2
		exit 2
	}
	shift
	mkdir -p logs/chain
	CHAIN_SCRIPT=$(cd "$(dirname "$0")" && pwd -P)/$(basename "$0")
	export CHAIN_SCRIPT CHAIN_SBATCH_OPTIONS
	chain_sbatch "${CHAIN_NAME:-node-chain}" $# "$@"
	exit
fi

cd "$SLURM_SUBMIT_DIR" || exit 1

successor=$(chain_sbatch "$SLURM_JOB_NAME" $# "$@" \
	--parsable --dependency="afterany:$SLURM_JOB_ID")
echo "[chain] job $SLURM_JOB_ID on $(uname -n), successor $successor"

# `pixi run` does not pass SIGINT on, so Snakemake runs from the activated env.
# pixi has no sh hook. Its bash hook is exports plus one unused function.
eval "$(pixi shell-hook --shell bash)"

n_gpus=$(($(nvidia-smi -L | wc -l)))
# sh starts a background command with SIGINT ignored, and a shell cannot undo
# that for its child. env restores the default. setsid gives Snakemake its own
# process group, so one kill reaches its jobs too.
setsid env --default-signal=INT snakemake "$@" \
	--profile profiles/local \
	--resources "gpu=$n_gpus" \
	--cores "${SLURM_CPUS_PER_TASK:-$(nproc)}" &
driver=$!

interrupted=false
trap 'interrupted=true; echo "[chain] time limit near, stopping Snakemake"; kill -s INT -- "-$driver"' INT
while kill -0 "$driver" 2>/dev/null; do
	wait "$driver"
	status=$?
done
echo "[chain] Snakemake exited with $status, interrupted=$interrupted"

if ! $interrupted; then
	scancel "$successor"
	echo "[chain] chain ends, cancelled successor $successor"
fi
exit "$status"
