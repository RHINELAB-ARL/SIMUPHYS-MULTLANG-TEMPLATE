#!/usr/bin/env bash
# ==============================================================================
# One-Go Physics Simulation Stack Installer
# Targets:
#   1. C++20 Physics Libraries & Structures (Eigen3, Boost, SUNDIALS, FFTW3, MPI, HDF5)
#   2. Python Simulation Basis (Symplectic/RK/PDE/FEM/Numba/Taichi + nanobind)
#   3. Modelica & FMI Co-Simulation (OpenModelica omc, OMPython, FMPy)
# ==============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG_FILE="${SCRIPT_DIR}/config/physics_env.conf"

VENV_DIR=".venv-physics"
CONDA_ENV=""
PYTHON_BIN="python3"
PROFILES="all"
INSTALLER_MODE="auto"
CUDA_MODE="auto"
INSTALL_CPP_SYSTEM_LIBS=true
CPP_BUILD_TYPE="release"
BUILD_CPP_EXAMPLES=true
INSTALL_OPENMODELICA=false
OPENMODELICA_BRANCH="stable"
OPENMODELICA_GUI=false
LOG_DIR="logs"
LOG_FILE=""
DRY_RUN=false
VERIFY_ONLY=false

usage() {
    cat <<EOF
Usage: $(basename "$0") [OPTIONS]

Options:
  --config FILE            Load defaults from config file (default: config/physics_env.conf)
  --profile LIST           all | comma-separated: cpp,python,modelica (default: all)
  --venv DIR               Virtual environment path (default: .venv-physics)
  --conda NAME             Use/create Conda environment instead of venv
  --with-openmodelica      Add official OpenModelica APT repo and install omc (Linux)
  --om-gui                 Install full OpenModelica GUI (OMEdit) instead of headless omc
  --no-cpp-sys             Skip OS-level C++ library installation (Eigen, SUNDIALS, Boost, etc.)
  --cpp-preset NAME        CMake preset: release | debug-asan | hpc-openmp (default: release)
  --no-cpp-build           Skip building C++ physics library & tests
  --dry-run                Print resolved configuration and exit
  --verify-only            Run scripts/verify_physics_stack.py only
  -h, --help               Show this help message
EOF
}

ARGS=("$@")
for ((i=0; i<${#ARGS[@]}; i++)); do
    if [[ "${ARGS[$i]}" == "--config" && $((i+1)) -lt ${#ARGS[@]} ]]; then
        CONFIG_FILE="${ARGS[$((i+1))]}"
    fi
done
[[ -f "$CONFIG_FILE" ]] && source "$CONFIG_FILE"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --config)            CONFIG_FILE="$2"; shift 2 ;;
        --profile)           PROFILES="$2"; shift 2 ;;
        --venv)              VENV_DIR="$2"; shift 2 ;;
        --conda)             CONDA_ENV="$2"; shift 2 ;;
        --with-openmodelica) INSTALL_OPENMODELICA=true; shift ;;
        --om-gui)            OPENMODELICA_GUI=true; INSTALL_OPENMODELICA=true; shift ;;
        --no-cpp-sys)        INSTALL_CPP_SYSTEM_LIBS=false; shift ;;
        --cpp-preset)        CPP_BUILD_TYPE="$2"; shift 2 ;;
        --no-cpp-build)      BUILD_CPP_EXAMPLES=false; shift ;;
        --dry-run)           DRY_RUN=true; shift ;;
        --verify-only)       VERIFY_ONLY=true; shift ;;
        -h|--help)           usage; exit 0 ;;
        *)                   echo "Unknown option: $1" >&2; usage; exit 1 ;;
    esac
done

mkdir -p "${SCRIPT_DIR}/${LOG_DIR}"
LOG_FILE="${LOG_FILE:-${SCRIPT_DIR}/${LOG_DIR}/physics_install_$(date +%Y%m%d_%H%M%S).log}"
if [[ "$DRY_RUN" == false ]]; then
    exec > >(tee -a "$LOG_FILE") 2>&1
fi

log()  { printf "\n\033[1;34m==>\033[0m \033[1m%s\033[0m\n" "$*"; }
warn() { printf "\033[1;33m[WARN]\033[0m %s\n" "$*"; }

if [[ "$DRY_RUN" == true ]]; then
    cat <<EOF
[DRY RUN] Physics Simulation Stack Configuration:
  Profiles:            ${PROFILES}
  Env Mode:            $( [[ -n "$CONDA_ENV" ]] && echo "conda (${CONDA_ENV})" || echo "venv (${VENV_DIR})" )
  C++ System Libs:     ${INSTALL_CPP_SYSTEM_LIBS}
  C++ CMake Preset:    ${CPP_BUILD_TYPE} (build=${BUILD_CPP_EXAMPLES})
  OpenModelica (omc):  ${INSTALL_OPENMODELICA} (branch=${OPENMODELICA_BRANCH}, gui=${OPENMODELICA_GUI})
  Log File:            ${LOG_FILE}
EOF
    exit 0
fi

has_profile() {
    local target="$1"
    [[ "$PROFILES" == "all" ]] || [[ ",${PROFILES}," == *",${target},"* ]]
}

install_cpp_system_libs() {
    log "Installing C++ physics libraries & build toolchain..."
    if command -v apt-get >/dev/null 2>&1; then
        sudo apt-get update
        sudo apt-get install -y --no-install-recommends \
            build-essential cmake ninja-build pkg-config git \
            clang-format clang-tidy gdb valgrind \
            libeigen3-dev libarmadillo-dev libboost-all-dev \
            libsundials-dev libgsl-dev libfftw3-dev \
            libopenblas-dev liblapack-dev \
            openmpi-bin libopenmpi-dev libhdf5-dev libnetcdf-dev
    elif command -v dnf >/dev/null 2>&1; then
        sudo dnf install -y \
            gcc-c++ cmake ninja-build pkgconfig git \
            eigen3-devel armadillo-devel boost-devel \
            sundials-devel gsl-devel fftw-devel openblas-devel \
            openmpi-devel hdf5-devel netcdf-devel
    elif command -v brew >/dev/null 2>&1; then
        brew install cmake ninja eigen armadillo boost sundials gsl fftw open-mpi hdf5 netcdf
    else
        warn "Unsupported OS package manager. Install Eigen3, Boost, SUNDIALS, FFTW3, OpenMPI, and HDF5 manually."
    fi
}

install_openmodelica_apt() {
    if ! command -v apt-get >/dev/null 2>&1; then
        warn "Automated OpenModelica install only supports Debian/Ubuntu APT. See https://openmodelica.org/download/"
        return
    fi
    log "Adding official OpenModelica APT repository (${OPENMODELICA_BRANCH})..."
    sudo apt-get update
    sudo apt-get install -y --no-install-recommends ca-certificates curl gnupg
    curl -fsSL https://build.openmodelica.org/apt/openmodelica.asc | \
        sudo gpg --dearmor --yes -o /usr/share/keyrings/openmodelica-keyring.gpg
    sudo chmod a+r /usr/share/keyrings/openmodelica-keyring.gpg

    local codename arch
    codename="$(. /etc/os-release && echo "${VERSION_CODENAME:-noble}")"
    arch="$(dpkg --print-architecture)"
    echo "deb [arch=${arch} signed-by=/usr/share/keyrings/openmodelica-keyring.gpg] https://build.openmodelica.org/apt ${codename} ${OPENMODELICA_BRANCH}" | \
        sudo tee /etc/apt/sources.list.d/openmodelica.list >/dev/null

    sudo apt-get update
    if [[ "$OPENMODELICA_GUI" == true ]]; then
        sudo apt-get install -y openmodelica
    else
        sudo apt-get install -y --no-install-recommends omc
    fi
}

if [[ "$VERIFY_ONLY" == false ]]; then
    if has_profile "cpp" && [[ "$INSTALL_CPP_SYSTEM_LIBS" == true ]]; then
        install_cpp_system_libs
    fi
    if has_profile "modelica" && [[ "$INSTALL_OPENMODELICA" == true ]]; then
        install_openmodelica_apt
    fi
fi

# Setup Python environment
if [[ -n "$CONDA_ENV" ]]; then
    CONDA_BIN=$(command -v mamba || command -v conda)
    if [[ "$VERIFY_ONLY" == false ]] && ! "$CONDA_BIN" env list | awk '{print $1}' | grep -qx "$CONDA_ENV"; then
        "$CONDA_BIN" create -y -n "$CONDA_ENV" python=3.11
    fi
    eval "$(conda shell.bash hook)"
    conda activate "$CONDA_ENV"
else
    if [[ "$VERIFY_ONLY" == false && ! -d "$VENV_DIR" ]]; then
        log "Creating virtual environment at ${VENV_DIR}..."
        "$PYTHON_BIN" -m venv "$VENV_DIR"
    fi
    # shellcheck disable=SC1091
    source "${VENV_DIR}/bin/activate"
fi

if [[ "$VERIFY_ONLY" == false ]]; then
    if [[ "$INSTALLER_MODE" == "uv" ]] || { [[ "$INSTALLER_MODE" == "auto" ]] && command -v uv >/dev/null 2>&1; }; then
        uv pip install -r "${SCRIPT_DIR}/requirements.txt"
    else
        python -m pip install --upgrade pip setuptools wheel
        python -m pip install -r "${SCRIPT_DIR}/requirements.txt"
    fi

    if has_profile "cpp" && [[ "$BUILD_CPP_EXAMPLES" == true ]] && command -v cmake >/dev/null 2>&1; then
        log "Configuring & building C++20 physics library (preset: ${CPP_BUILD_TYPE})..."
        cmake -S "${SCRIPT_DIR}/cpp" --preset "${CPP_BUILD_TYPE}"
        cmake --build --preset "${CPP_BUILD_TYPE}" -j
        ctest --preset "${CPP_BUILD_TYPE}" --output-on-failure
    fi
fi

log "Running Python & Stack Verification..."
python "${SCRIPT_DIR}/scripts/verify_physics_stack.py"
log "Done! Log saved to: ${LOG_FILE}"
