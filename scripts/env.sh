# Source at the repository root, after creating the named environment.
source scripts/workspace.sh || return 1
source "$(conda info --base)/etc/profile.d/conda.sh" || return 1
conda activate act-research || return 1
if [[ "$CONDA_PREFIX" != "$CONDA_ENVS_PATH/act-research" || "$(command -v python)" != "$CONDA_PREFIX/bin/python" ]]; then
    echo 'Refusing to use a different environment.' >&2
    return 1
fi
export PYTHONPATH="$PWD/src"
