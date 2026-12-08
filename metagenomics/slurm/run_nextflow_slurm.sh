#!/bin/bash
#SBATCH --job-name=nf_head
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=7-00:00:00          # must be longer than the whole pipeline; check your partition's max
#SBATCH --output=nf_head_%j.log
# Partition/account for THIS head job: either uncomment and edit the next lines,
# or pass them when submitting, e.g.  sbatch -p long -A myaccount run_nextflow_slurm.sh ...
##SBATCH --partition=your_partition
##SBATCH --account=your_account

# ---------------------------------------------------------------------------
# Generic launcher: runs ANY Nextflow pipeline as a Slurm job. Nextflow then submits
# each pipeline task as its own Slurm job (see the 'slurm' profile in nextflow.config).
# Per-process resources (cpus/memory/time) are set in the pipeline's .nf file.
#
# Usage:
#   sbatch [sbatch options] run_nextflow_slurm.sh [options] [-- extra nextflow args]
#
# Options:
#   -s FILE   Pipeline script to run (default: main.nf in the submit directory).
#   -e ENV    Conda environment (name or full path) containing the pipeline's tools.
#             If it also contains nextflow, the head job uses that too. Optional.
#   -t TOOLS  Space-separated list of executables to check for in the env, e.g.
#             "fastp metaphlan multiqc". Only gives a warning. Optional.
#   -q PART   Slurm partition for the pipeline tasks. Optional; defaults to the
#             partition the head job itself runs in.
#   -a ACCT   Slurm account for the pipeline tasks. Optional.
#   -h        Show this help (run it directly: bash run_nextflow_slurm.sh -h).
#
# Anything after "--" is passed straight to nextflow (pipeline parameters, an extra
# config with -c, etc.). A "--" is REQUIRED before such arguments.
#
# Examples:
#   sbatch run_nextflow_slurm.sh -s metaphlan.nf -e ~/miniconda3/envs/metaphlan
#   sbatch -p long run_nextflow_slurm.sh -s metaphlan.nf -e metaphlan \
#          -t "fastp metaphlan multiqc" -q general -a mylab \
#          -- --data_dir /proj/gibbons/data --single_end true -c my_resources.config
#
# Resume: if the run is interrupted, submit the same command again; -resume is
# always on, so finished tasks are not repeated. Don't delete work/ mid-project.
# ---------------------------------------------------------------------------

set -eo pipefail

usage() {
    sed -n '/^# Usage:/,/^# ----/p' "${BASH_SOURCE[0]}" | sed '$d' | sed 's/^# \{0,1\}//'
}

CONDA_ENV_ARG=""
TOOLS=""
TASK_QUEUE=""
TASK_ACCOUNT=""
PIPELINE="main.nf"

while getopts ":s:e:t:q:a:h" opt; do
    case "$opt" in
        s) PIPELINE="$OPTARG" ;;
        e) CONDA_ENV_ARG="$OPTARG" ;;
        t) TOOLS="$OPTARG" ;;
        q) TASK_QUEUE="$OPTARG" ;;
        a) TASK_ACCOUNT="$OPTARG" ;;
        h) usage; exit 0 ;;
        \?) echo "ERROR: unknown option -$OPTARG" >&2; usage >&2; exit 1 ;;
        :)  echo "ERROR: option -$OPTARG requires an argument" >&2; exit 1 ;;
    esac
done
shift $((OPTIND - 1))
# Everything left in "$@" (after "--") is passed to nextflow.

# Slurm starts the job in the directory you submitted from; work/ and .nextflow/ live here.
cd "${SLURM_SUBMIT_DIR:-$PWD}"

if [[ ! -f "$PIPELINE" ]]; then
    echo "ERROR: pipeline script '$PIPELINE' not found in $PWD (use -s to point to it)" >&2
    exit 1
fi

# --- Conda environment (optional) -------------------------------------------
if [[ -n "$CONDA_ENV_ARG" ]]; then
    if ! command -v conda >/dev/null 2>&1; then
        # Batch shells often don't load ~/.bashrc, so look in the usual install spots.
        for d in "$HOME/miniconda3" "$HOME/miniforge3" "$HOME/mambaforge" "$HOME/anaconda3" /opt/conda; do
            if [[ -f "$d/etc/profile.d/conda.sh" ]]; then
                export PATH="$d/bin:$PATH"
                break
            fi
        done
    fi
    if ! command -v conda >/dev/null 2>&1; then
        echo "ERROR: conda not found. Load it (e.g. 'module load miniconda') before running sbatch," >&2
        echo "       or submit from a shell where conda is initialised." >&2
        exit 1
    fi

    # shellcheck disable=SC1091
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "$CONDA_ENV_ARG"

    # Nextflow's conda directive needs the env's full path, so resolve it
    # (this also lets -e accept a plain env name).
    RESOLVED_ENV="$CONDA_PREFIX"

    for tool in $TOOLS; do
        if ! command -v "$tool" >/dev/null 2>&1; then
            echo "WARNING: '$tool' not found in conda env '$CONDA_ENV_ARG'" >&2
        fi
    done
fi

# --- Nextflow itself -----------------------------------------------------------
if ! command -v nextflow >/dev/null 2>&1; then
    if type module >/dev/null 2>&1; then
        module load nextflow || true
    fi
fi
if ! command -v nextflow >/dev/null 2>&1; then
    echo "ERROR: nextflow not found. Install it in your conda env, or make it available" >&2
    echo "       via 'module load nextflow' / your PATH." >&2
    exit 1
fi

export NXF_OPTS='-Xms512m -Xmx4g'
export NXF_ANSI_LOG=false

# --- Build the nextflow command ---------------------------------------------
NF_ARGS=(run "$PIPELINE" -profile slurm -resume)

# Tasks run in the same partition as this head job unless -q says otherwise, so they
# land on nodes that can see the same data/environments.
TASK_QUEUE="${TASK_QUEUE:-${SLURM_JOB_PARTITION:-}}"

[[ -n "${RESOLVED_ENV:-}" ]] && NF_ARGS+=(--conda_env "$RESOLVED_ENV")
[[ -n "$TASK_QUEUE"       ]] && NF_ARGS+=(--queue "$TASK_QUEUE")
[[ -n "$TASK_ACCOUNT"     ]] && NF_ARGS+=(--account "$TASK_ACCOUNT")

# Pass through any extra arguments (pipeline params, -c extra.config, etc.)
NF_ARGS+=("$@")

echo "=== $(date) | job ${SLURM_JOB_ID:-local} on $(hostname) ==="
echo "Working dir : $PWD"
echo "Pipeline    : $PIPELINE"
echo "Conda env   : ${RESOLVED_ENV:-<none; tools must be on PATH or set in the .nf>}"
echo "Nextflow    : $(nextflow -v 2>&1 | tail -n1)"
echo "Command     : nextflow ${NF_ARGS[*]}"
echo "==========================================================="

nextflow "${NF_ARGS[@]}"
