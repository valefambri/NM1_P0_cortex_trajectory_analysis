"""Configuration loading and validation."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import yaml


def load_config(path: str | Path) -> dict[str, Any]:
    """Load the YAML configuration and attach its repository root."""
    path = Path(path).resolve()
    with path.open("r", encoding="utf-8") as handle:
        config = yaml.safe_load(handle)
    config["_config_path"] = str(path)
    config["_repo_root"] = str(path.parent.parent)
    return config


def resolve_project_path(config: dict[str, Any], value: str | Path) -> Path:
    """Resolve a path relative to the repository root."""
    path = Path(value)
    if path.is_absolute():
        return path
    return Path(config["_repo_root"]) / path


def get_lineage(config: dict[str, Any], lineage: str) -> dict[str, Any]:
    """Return one lineage definition with a clear error for invalid names."""
    try:
        return config["lineages"][lineage]
    except KeyError as exc:
        valid = ", ".join(sorted(config.get("lineages", {})))
        raise KeyError(f"Unknown lineage '{lineage}'. Choose one of: {valid}") from exc

