#!/bin/bash

#######################################################################
# Grid worker script for running spineplot (systematics + plotting)
# on FermiGrid via jobsub_submit.
#
# Usage: submit_spineplot.sh --project=PROJECT --input=INPUT
#                            [--experiment=sbnd|icarus]
#                            [--tag=TAG | --use-local]
#                            [--venv-tar=PNFS_TAR]
#                            [--njobs=N] [--workers=W]
#                            [--chunk-size=C]
#                            [--all-variables] [--all-systematics]
#                            [--force]
#######################################################################

usage() {
  echo "Usage: submit_spineplot.sh --project=PROJECT --input=INPUT [options]"
  echo ""
  echo "Options:"
  echo "  --project=PROJECT       : Staging/output project directory on /pnfs"
  echo "  --input=INPUT           : Path to input ROOT file (typically on /pnfs)"
  echo "  --experiment=EXP        : Experiment setup: sbnd (default) or icarus"
  echo "  --tag=TAG               : Git ref to clone/checkout from medulla repo"
  echo "  --use-local             : Unpack \$PROJECT/spineplot_bundle.tar.gz instead of git clone"
  echo "  --venv-tar=PATH         : Optional pre-packed Python venv tarball on /pnfs"
  echo "  --njobs=N               : Total sharded jobs (default: 1 = full run + plots)"
  echo "  --workers=W             : Parallel worker processes inside this job (default: 1)"
  echo "  --chunk-size=C          : Optional streaming chunk size for systematic trees"
  echo "  --all-variables         : Compute systematics for all valid configured variables"
  echo "  --all-systematics       : Compute all raw systematic branches"
  echo "  --force                 : Overwrite pre-existing outputs at destination"
}

PROJECT=""
INPUT=""
EXPERIMENT="sbnd"
TAG="develop"
USE_LOCAL=""
VENV_TAR=""
NJOBS="1"
WORKERS="1"
CHUNK_SIZE=""
ALL_VARIABLES=""
ALL_SYSTEMATICS=""
FORCE=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --project=*)       PROJECT="${1#*=}"; shift ;;
    --project)         PROJECT="$2"; shift 2 ;;
    --input=*)         INPUT="${1#*=}"; shift ;;
    --input)           INPUT="$2"; shift 2 ;;
    --experiment=*)    EXPERIMENT="${1#*=}"; shift ;;
    --experiment)      EXPERIMENT="$2"; shift 2 ;;
    --tag=*)           TAG="${1#*=}"; shift ;;
    --tag)             TAG="$2"; shift 2 ;;
    --use-local)       USE_LOCAL=1; shift ;;
    --venv-tar=*)      VENV_TAR="${1#*=}"; shift ;;
    --venv-tar)        VENV_TAR="$2"; shift 2 ;;
    --njobs=*)         NJOBS="${1#*=}"; shift ;;
    --njobs)           NJOBS="$2"; shift 2 ;;
    --workers=*)       WORKERS="${1#*=}"; shift ;;
    --workers)         WORKERS="$2"; shift 2 ;;
    --chunk-size=*)    CHUNK_SIZE="${1#*=}"; shift ;;
    --chunk-size)      CHUNK_SIZE="$2"; shift 2 ;;
    --all-variables)   ALL_VARIABLES=1; shift ;;
    --all-systematics) ALL_SYSTEMATICS=1; shift ;;
    --force)           FORCE=1; shift ;;
    -h|--help)         usage; exit 0 ;;
    --)                shift; break ;;
    *)                 echo "Unknown option: $1" >&2; usage; exit 1 ;;
  esac
done

missing_args=()
[[ -z "$PROJECT" ]] && missing_args+=("--project")
[[ -z "$INPUT" ]] && missing_args+=("--input")
if [[ ${#missing_args[@]} -gt 0 ]]; then
  echo "Error: Missing required argument(s): ${missing_args[*]}" >&2
  usage
  exit 1
fi

#######################################################################
# Initial Setup
#######################################################################

export IFDH_CP_MAXRETRIES=0
export IFDH_WEB_TIMEOUT=100
export MPLBACKEND=Agg

WORKDIR="$PWD"
export MPLCONFIGDIR="$WORKDIR/mplconfig"
mkdir -p "$MPLCONFIGDIR"

copy_output() {
  local src="$1"
  local dst="$2"
  if [[ -n "$FORCE" ]]; then
    ifdh rm "$dst" 2>/dev/null || true
  fi
  ifdh cp "$src" "$dst"
}

# Source CVMFS experiment software stack (provides ifdh and python3)
if [[ "$EXPERIMENT" == "icarus" ]]; then
  source /cvmfs/icarus.opensciencegrid.org/products/icarus/setup_icarus.sh
else
  source /cvmfs/sbnd.opensciencegrid.org/products/sbnd/setup_sbnd.sh
fi
setup sbnana v10_01_04 -q e26:prof
ups active

set -e

#######################################################################
# Stage spineplot code & configuration
#######################################################################

if [[ -n "$USE_LOCAL" ]]; then
  echo "[INFO] Staging local spineplot bundle from $PROJECT/spineplot_bundle.tar.gz"
  ifdh cp "$PROJECT/spineplot_bundle.tar.gz" "$WORKDIR/spineplot_bundle.tar.gz"
  mkdir -p "$WORKDIR/spineplot"
  tar -xzf "$WORKDIR/spineplot_bundle.tar.gz" -C "$WORKDIR/spineplot"
else
  echo "[INFO] Cloning medulla repository at ref $TAG"
  git clone https://github.com/justinjmueller/medulla.git "$WORKDIR/medulla"
  (cd "$WORKDIR/medulla" && git checkout "$TAG")
  ln -s "$WORKDIR/medulla/spineplot" "$WORKDIR/spineplot"
fi

echo "[INFO] Staging spineplot configuration from $PROJECT/spineplot_config.toml"
ifdh cp "$PROJECT/spineplot_config.toml" "$WORKDIR/job_config.toml"

#######################################################################
# Setup Python environment
#######################################################################

if [[ -n "$VENV_TAR" ]]; then
  echo "[INFO] Staging pre-packed Python venv from $VENV_TAR"
  ifdh cp "$VENV_TAR" "$WORKDIR/spineplot_venv.tar.gz"
  mkdir -p "$WORKDIR/spineplot_venv"
  tar -xzf "$WORKDIR/spineplot_venv.tar.gz" -C "$WORKDIR/spineplot_venv"
  source "$WORKDIR/spineplot_venv/bin/activate"
else
  echo "[INFO] Creating Python virtual environment and installing requirements"
  python3 -m venv "$WORKDIR/spineplot_venv"
  source "$WORKDIR/spineplot_venv/bin/activate"
  pip install --no-cache-dir --upgrade pip
  pip install --no-cache-dir -r "$WORKDIR/spineplot/requirements.txt"
fi

python3 -c "import uproot, awkward, numpy, pandas, matplotlib, toml, scipy; print('[INFO] Python env ready:', uproot.__version__, numpy.__version__)"

#######################################################################
# Stage input ROOT file to local worker scratch
#######################################################################

echo "[INFO] Staging input ROOT file: $INPUT"
ifdh cp "$INPUT" "$WORKDIR/input.root"
ls -lh "$WORKDIR/input.root"

if [[ ! -s "$WORKDIR/input.root" ]]; then
  echo "Error: staged input.root is missing or empty." >&2
  exit 1
fi

#######################################################################
# Run spineplot
#######################################################################

cd "$WORKDIR/spineplot"

EXTRA_ARGS=()
[[ -n "$CHUNK_SIZE" ]] && EXTRA_ARGS+=("--chunk-size" "$CHUNK_SIZE")
[[ -n "$ALL_VARIABLES" ]] && EXTRA_ARGS+=("--all-variables")
[[ -n "$ALL_SYSTEMATICS" ]] && EXTRA_ARGS+=("--all-systematics")

if [[ "$NJOBS" -gt 1 ]]; then
  SHARD_IDX="${PROCESS:-0}"
  printf -v SHARD_NAME "systematics_shard_%04d.npz" "$SHARD_IDX"
  echo "[INFO] Running sharded systematics job: shard ${SHARD_IDX}/${NJOBS} (workers=${WORKERS})"

  python3 spineplot.py \
    --config "$WORKDIR/job_config.toml" \
    --input "$WORKDIR/input.root" \
    --workers "$WORKERS" \
    --shard "${SHARD_IDX}/${NJOBS}" \
    --systematics-only \
    --save-systematics "$WORKDIR/$SHARD_NAME" \
    "${EXTRA_ARGS[@]}"

  ls -lh "$WORKDIR/$SHARD_NAME"
  copy_output "$WORKDIR/$SHARD_NAME" "$PROJECT/output/$SHARD_NAME"
  echo "[INFO] Copied shard output to $PROJECT/output/$SHARD_NAME"
else
  echo "[INFO] Running full spineplot job (workers=${WORKERS})"
  mkdir -p "$WORKDIR/figures"

  python3 spineplot.py \
    --config "$WORKDIR/job_config.toml" \
    --input "$WORKDIR/input.root" \
    --workers "$WORKERS" \
    --output-dir "$WORKDIR/figures" \
    --save-systematics "$WORKDIR/systematics.npz" \
    "${EXTRA_ARGS[@]}"

  ls -lh "$WORKDIR/systematics.npz" "$WORKDIR/figures"
  tar -czf "$WORKDIR/figures.tar.gz" -C "$WORKDIR/figures" .

  copy_output "$WORKDIR/systematics.npz" "$PROJECT/output/systematics.npz"
  copy_output "$WORKDIR/figures.tar.gz" "$PROJECT/output/figures.tar.gz"
  echo "[INFO] Copied figures.tar.gz and systematics.npz to $PROJECT/output/"
fi
