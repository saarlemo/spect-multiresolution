#!/usr/bin/env bash
# Run XCAT full-FOV, truncated-FOV, and 1x/2x/4x/8x models concurrently on LUMI-G.
# Submit with: sbatch --account=project_<your-project> this-file.slurm
# A standard-g allocation bills a whole node (8 GCDs); six workers use six GCDs.
# Provide OMEGA_XCAT_GROUND_TRUTH_FILE and either OMEGA_XCAT_DATA_DIR or both
# OMEGA_XCAT_SPECT_DIR and OMEGA_XCAT_CT_DIR in the submission environment.
#
#SBATCH --partition=standard-g
#SBATCH --nodes=1
#SBATCH --ntasks=6
#SBATCH --ntasks-per-node=6
#SBATCH --gpus-per-node=8
#SBATCH --cpus-per-task=7
#SBATCH --mem=128G
#SBATCH --time=12:00:00
#SBATCH --output=xcat-multires-%j.out
#SBATCH --error=xcat-multires-%j.err

set -euo pipefail

SUITE_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
SCRIPT_PATH="${SUITE_ROOT}/python/nema_mr.py"
OMEGA_REPO_ROOT="$(realpath -e "${OMEGA_REPO_ROOT:?Set OMEGA_REPO_ROOT to the remote OMEGA checkout}")"
OMEGA_PYTHON_ROOT="$(realpath -e "${OMEGA_PYTHON_ROOT:-${OMEGA_REPO_ROOT}/source/Python}")"
VERITON_PROJECT_ROOT="$(realpath -e "${VERITON_PROJECT_ROOT:?Set VERITON_PROJECT_ROOT to the remote VeritonCT checkout}")"
OMEGA_CONTAINER="$(realpath -e "${OMEGA_CONTAINER:?Set OMEGA_CONTAINER to a LUMI ROCm Python container}")"
RESULTS_ROOT_INPUT="${OMEGA_PYTHON_RESULTS_DIR:?Set OMEGA_PYTHON_RESULTS_DIR to a writable project/scratch directory}"
mkdir -p "${RESULTS_ROOT_INPUT}"
RESULTS_ROOT="$(realpath -e "${RESULTS_ROOT_INPUT}")"

OMEGA_XCAT_GROUND_TRUTH_FILE="$(realpath -e "${OMEGA_XCAT_GROUND_TRUTH_FILE:?Set OMEGA_XCAT_GROUND_TRUTH_FILE to the prepared XCAT activity MAT file}")"
[[ -f "${OMEGA_XCAT_GROUND_TRUTH_FILE}" ]] || {
    echo "Not a file: ${OMEGA_XCAT_GROUND_TRUTH_FILE}" >&2
    exit 2
}

if [[ -n "${OMEGA_XCAT_DATA_DIR:-}" ]]; then
    OMEGA_XCAT_DATA_DIR="$(realpath -e "${OMEGA_XCAT_DATA_DIR}")"
    [[ -d "${OMEGA_XCAT_DATA_DIR}" ]] || {
        echo "Not a directory: ${OMEGA_XCAT_DATA_DIR}" >&2
        exit 2
    }
elif [[ -z "${OMEGA_XCAT_SPECT_DIR:-}" || -z "${OMEGA_XCAT_CT_DIR:-}" ]]; then
    echo "Set OMEGA_XCAT_DATA_DIR or both OMEGA_XCAT_SPECT_DIR and OMEGA_XCAT_CT_DIR." >&2
    exit 2
fi

if [[ -n "${OMEGA_XCAT_SPECT_DIR:-}" ]]; then
    OMEGA_XCAT_SPECT_DIR="$(realpath -e "${OMEGA_XCAT_SPECT_DIR}")"
    [[ -d "${OMEGA_XCAT_SPECT_DIR}" ]] || {
        echo "Not a directory: ${OMEGA_XCAT_SPECT_DIR}" >&2
        exit 2
    }
fi
if [[ -n "${OMEGA_XCAT_CT_DIR:-}" ]]; then
    OMEGA_XCAT_CT_DIR="$(realpath -e "${OMEGA_XCAT_CT_DIR}")"
    [[ -d "${OMEGA_XCAT_CT_DIR}" ]] || {
        echo "Not a directory: ${OMEGA_XCAT_CT_DIR}" >&2
        exit 2
    }
fi
export OMEGA_XCAT_DATA_DIR="${OMEGA_XCAT_DATA_DIR:-}"
export OMEGA_XCAT_SPECT_DIR="${OMEGA_XCAT_SPECT_DIR:-}"
export OMEGA_XCAT_CT_DIR="${OMEGA_XCAT_CT_DIR:-}"
export OMEGA_XCAT_GROUND_TRUTH_FILE

RUN_ROOT="${RESULTS_ROOT%/}/${SLURM_JOB_ID:?Run this script through sbatch}"
mkdir -p "${RUN_ROOT}/runtime"

BIND_PATHS=("${SUITE_ROOT}" "${OMEGA_REPO_ROOT}" "${VERITON_PROJECT_ROOT}" "${RUN_ROOT}")
[[ -n "${OMEGA_XCAT_DATA_DIR}" ]] && BIND_PATHS+=("${OMEGA_XCAT_DATA_DIR}")
[[ -n "${OMEGA_XCAT_SPECT_DIR}" ]] && BIND_PATHS+=("${OMEGA_XCAT_SPECT_DIR}")
[[ -n "${OMEGA_XCAT_CT_DIR}" ]] && BIND_PATHS+=("${OMEGA_XCAT_CT_DIR}")
BIND_PATHS+=("$(dirname "${OMEGA_XCAT_GROUND_TRUTH_FILE}")")
binds=""
declare -A seen_bind_paths=()
for bind_path in "${BIND_PATHS[@]}"; do
    [[ -n "${seen_bind_paths[${bind_path}]:-}" ]] && continue
    seen_bind_paths["${bind_path}"]=1
    binds="${binds:+${binds},}${bind_path}:${bind_path}"
done

module purge
module load Local-LAIF lumi-aif-singularity-bindings

cp "${SCRIPT_PATH}" "${RUN_ROOT}/submitted_nema_mr.py"
cp "${BASH_SOURCE[0]}" "${RUN_ROOT}/submitted_job.slurm"

export OMP_NUM_THREADS=6
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export PYTHONUNBUFFERED=1
export OMEGA_PYTHON_ROOT
export VERITON_PROJECT_ROOT
export SINGULARITYENV_PYTHONPATH="${OMEGA_PYTHON_ROOT}:${VERITON_PROJECT_ROOT}:${PYTHONPATH:-}"
export SINGULARITYENV_OMEGA_PYTHON_ROOT="${OMEGA_PYTHON_ROOT}"
export SINGULARITYENV_VERITON_PROJECT_ROOT="${VERITON_PROJECT_ROOT}"
export SINGULARITYENV_OMP_NUM_THREADS="${OMP_NUM_THREADS}"
export SINGULARITYENV_MKL_NUM_THREADS="${MKL_NUM_THREADS}"
export SINGULARITYENV_OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS}"
export SINGULARITYENV_PYTHONUNBUFFERED="1"
export SINGULARITYENV_OMEGA_XCAT_DATA_DIR="${OMEGA_XCAT_DATA_DIR}"
export SINGULARITYENV_OMEGA_XCAT_SPECT_DIR="${OMEGA_XCAT_SPECT_DIR}"
export SINGULARITYENV_OMEGA_XCAT_CT_DIR="${OMEGA_XCAT_CT_DIR}"
export SINGULARITYENV_OMEGA_XCAT_GROUND_TRUTH_FILE="${OMEGA_XCAT_GROUND_TRUTH_FILE}"
export SINGULARITYENV_VERITON_PSF_PATH="${VERITON_PROJECT_ROOT}/psf/99mTc.mat"

CPU_BIND="cores"

WORKER_WRAPPER="${RUN_ROOT}/runtime/run_worker.sh"
cat > "${WORKER_WRAPPER}" <<'WRAPPER'
#!/usr/bin/env bash
set -euo pipefail
mode="$1"
shift
export ROCR_VISIBLE_DEVICES="${SLURM_LOCALID:-0}"
export SINGULARITYENV_ROCR_VISIBLE_DEVICES="${ROCR_VISIBLE_DEVICES}"
case "${mode}" in
    calibrate|reconstruct|reconstruct-baseline|summarize)
        exec singularity exec --bind "${MULTIRES_BINDS}" "${MULTIRES_CONTAINER}" \
            python "${MULTIRES_SCRIPT_PATH}" "${mode}" --case xcat "$@"
        ;;
    *)
        echo "Unknown worker mode: ${mode}" >&2
        exit 2
        ;;
esac
WRAPPER
chmod 700 "${WORKER_WRAPPER}"

export MULTIRES_SCRIPT_PATH="${SCRIPT_PATH}"
export MULTIRES_BINDS="${binds}"
export MULTIRES_CONTAINER="${OMEGA_CONTAINER}"
export MULTIRES_RUN_ROOT="${RUN_ROOT}"
export MULTIRES_WORKER_WRAPPER="${WORKER_WRAPPER}"

# One full-FOV calibration is shared by all six reconstruction workers.
srun --ntasks=1 --ntasks-per-node=1 --cpus-per-task=7 \
    --cpu-bind="mask_cpu:fe000000000000" \
    "${WORKER_WRAPPER}" calibrate \
        --output "${RUN_ROOT}/projection_calibration.json"

export MULTIRES_CALIBRATION_FILE="${RUN_ROOT}/projection_calibration.json"

# Each task is pinned to its local GCD by ROCR_VISIBLE_DEVICES in the wrapper.
srun --ntasks=6 --ntasks-per-node=6 --cpus-per-task=7 --cpu-bind="${CPU_BIND}" \
    bash -c '
        case "${SLURM_LOCALID}" in
            0) method=full_fov ;;
            1) method=truncated ;;
            2) factor=1 ;;
            3) factor=2 ;;
            4) factor=4 ;;
            5) factor=8 ;;
            *) echo "Unexpected local rank ${SLURM_LOCALID}" >&2; exit 2 ;;
        esac
        if [[ -n "${method:-}" ]]; then
            exec "${MULTIRES_WORKER_WRAPPER}" reconstruct-baseline \
                --method "${method}" \
                --calibration-file "${MULTIRES_CALIBRATION_FILE}" \
                --output-dir "${MULTIRES_RUN_ROOT}"
        else
            exec "${MULTIRES_WORKER_WRAPPER}" reconstruct \
                --factor "${factor}" \
                --calibration-file "${MULTIRES_CALIBRATION_FILE}" \
                --output-dir "${MULTIRES_RUN_ROOT}"
        fi
    '

# Merge per-model metrics and timings after all six workers finish.
srun --ntasks=1 --ntasks-per-node=1 --cpus-per-task=7 \
    --cpu-bind="mask_cpu:fe000000000000" \
    "${WORKER_WRAPPER}" summarize --output-dir "${RUN_ROOT}"
