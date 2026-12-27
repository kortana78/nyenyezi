"""Configuration loading and validation for reproducible experiments.

Configurations are plain YAML files stored in ``configs/``. Every numerical
threshold used by the pipeline is expected to be declared in a configuration
file rather than hidden in code, so that experiments can be reproduced and
ablations documented.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import yaml


DEFAULT_CONFIG_PATH = Path(__file__).resolve().parents[2] / "configs" / "astra001.yaml"


def load_config(path: str | Path | None = None) -> dict[str, Any]:
    """Load an experiment configuration from YAML.

    Parameters
    ----------
    path :
        Path to the YAML file. Defaults to ``configs/astra001.yaml``.

    Returns
    -------
    dict
        Parsed configuration dictionary.
    """
    cfg_path = Path(path) if path is not None else DEFAULT_CONFIG_PATH
    with cfg_path.open("r", encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    if not isinstance(cfg, dict):
        raise ValueError(f"Configuration file {cfg_path} must contain a YAML mapping")
    return cfg


def get_section(cfg: dict[str, Any], name: str) -> dict[str, Any]:
    """Return a named configuration section, raising on absence or bad type."""
    section = cfg.get(name)
    if section is None:
        raise KeyError(f"Missing configuration section: {name}")
    if not isinstance(section, dict):
        raise ValueError(f"Configuration section {name} must be a mapping")
    return section
