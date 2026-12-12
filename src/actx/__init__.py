"""Reproducible ACT cluster experiments in the dedicated Conda environment."""
import os
from pathlib import Path
import sys


def verify_environment():
    prefix = Path(sys.prefix).resolve()
    if (prefix.name != "act-research" or not (prefix / "conda-meta").is_dir()
            or prefix != Path(os.environ.get("CONDA_PREFIX", "")).resolve()):
        raise RuntimeError("Activate the act-research Conda environment, see scripts/env.sh")


verify_environment()
