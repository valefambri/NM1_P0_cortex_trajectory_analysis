"""Seed control and session metadata."""

from __future__ import annotations

import importlib.metadata
import json
import os
import platform
import random
import subprocess
import sys
from pathlib import Path
from typing import Any

import numpy as np


def set_global_seeds(numpy_seed: int = 42, torch_seed: int = 0) -> None:
    """Seed Python, NumPy and PyTorch and request deterministic CUDA behavior."""
    os.environ.setdefault("PYTHONHASHSEED", str(numpy_seed))
    random.seed(numpy_seed)
    np.random.seed(numpy_seed)

    try:
        import torch
    except ImportError:
        return

    torch.manual_seed(torch_seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(torch_seed)
    if hasattr(torch.backends, "cudnn"):
        torch.backends.cudnn.deterministic = True
        torch.backends.cudnn.benchmark = False


def package_versions(packages: list[str]) -> dict[str, str]:
    """Return installed versions without importing analysis packages."""
    versions: dict[str, str] = {}
    for package in packages:
        try:
            versions[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            versions[package] = "not installed"
    return versions


def session_info() -> dict[str, Any]:
    """Collect software, hardware and git metadata for an analysis run."""
    packages = [
        "anndata",
        "h5py",
        "leidenalg",
        "matplotlib",
        "numpy",
        "pandas",
        "python-igraph",
        "PyYAML",
        "scanpy",
        "scdecipher",
        "scikit-learn",
        "scipy",
        "seaborn",
        "torch",
        "tqdm",
    ]
    try:
        commit = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], stderr=subprocess.DEVNULL, text=True
        ).strip()
    except (OSError, subprocess.CalledProcessError):
        commit = "not a git checkout"

    gpu: dict[str, Any] = {"available": False}
    try:
        import torch

        gpu["available"] = bool(torch.cuda.is_available())
        if gpu["available"]:
            gpu["count"] = torch.cuda.device_count()
            gpu["devices"] = [
                torch.cuda.get_device_name(index) for index in range(torch.cuda.device_count())
            ]
            gpu["cuda_runtime"] = torch.version.cuda
    except ImportError:
        pass

    return {
        "python": sys.version,
        "platform": platform.platform(),
        "machine": platform.machine(),
        "packages": package_versions(packages),
        "gpu": gpu,
        "git_commit": commit,
    }


def write_session_info(path: str | Path) -> None:
    """Write :func:`session_info` as formatted JSON."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(session_info(), indent=2) + "\n", encoding="utf-8")

