# Source from the repository root before creating or activating the environment.
export ACTX_ROOT="$PWD"
export HOME="$PWD/.local/home" XDG_CACHE_HOME="$PWD/.local/cache" TMPDIR="$PWD/.local/tmp"
export MPLCONFIGDIR="$PWD/.local/mpl" MPLBACKEND=Agg PIP_CACHE_DIR="$PWD/.local/cache/pip"
export CONDA_ENVS_PATH="$PWD/.local/envs" CONDA_PKGS_DIRS="$PWD/.local/pkgs"
export CUDA_CACHE_PATH="$PWD/.local/cuda-cache" NUMBA_CACHE_DIR="$PWD/.local/cache/numba"
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1
export PIP_DISABLE_PIP_VERSION_CHECK=1 PIP_ONLY_BINARY=:all:
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p "$HOME" "$XDG_CACHE_HOME" "$TMPDIR" "$MPLCONFIGDIR" "$CONDA_ENVS_PATH" "$CONDA_PKGS_DIRS"
