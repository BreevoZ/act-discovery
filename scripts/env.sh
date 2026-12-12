# Source at the repository root. All caches and temporary files stay local.
export ACTX_ROOT="$PWD"
export HOME="$PWD/.local/home" XDG_CACHE_HOME="$PWD/.local/cache" TMPDIR="$PWD/.local/tmp"
export MPLCONFIGDIR="$PWD/.local/mpl" MPLBACKEND=Agg PIP_CACHE_DIR="$PWD/.local/cache/pip"
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$PWD/src"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export PATH="$PWD/.venv/bin:$PATH"
mkdir -p "$HOME" "$XDG_CACHE_HOME" "$TMPDIR" "$MPLCONFIGDIR"
