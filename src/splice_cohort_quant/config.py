"""Stack the config layers the way Snakemake's ``--configfile`` does, for tools and tests."""

from __future__ import annotations

import os
from pathlib import Path

import yaml

__all__ = ["CONFIG_PATH", "ConfigError", "load_config", "overlay_paths", "require"]

CONFIG_PATH = Path("config/config.yaml")
_FROM_ENV = object()


class ConfigError(ValueError):
    """Missing config file, or a required key that is unset."""


def overlay_paths() -> tuple[Path, ...]:
    """``config/refs/$REF.yaml`` then ``config/runs/$RUN.yaml``, for whichever are set."""
    paths = []
    if os.environ.get("REF"):
        paths.append(Path(f"config/refs/{os.environ['REF']}.yaml"))
    if os.environ.get("RUN"):
        paths.append(Path(f"config/runs/{os.environ['RUN']}.yaml"))
    return tuple(paths)


def load_config(path: str | Path = CONFIG_PATH, local=_FROM_ENV) -> dict:
    """Read ``path`` and apply ``local`` overlays in order, later winning. ``local`` is one path,
    several, ``None`` for none, or omitted for :func:`overlay_paths`; applied ones go under ``_overlays``."""
    path = Path(path)
    if not path.is_file():
        raise ConfigError(f"{path} not found; run from the repository root")
    cfg = yaml.safe_load(path.read_text()) or {}
    if not isinstance(cfg, dict):
        raise ConfigError(f"{path} did not parse to a mapping")

    if local is _FROM_ENV:
        overlays: tuple = overlay_paths()
    elif local is None:
        overlays = ()
    elif isinstance(local, (str, Path)):
        overlays = (local,)
    else:
        overlays = tuple(local)

    applied = []
    for overlay_path in overlays:
        if not Path(overlay_path).is_file():
            continue
        overlay = yaml.safe_load(Path(overlay_path).read_text()) or {}
        if not isinstance(overlay, dict):
            raise ConfigError(f"{overlay_path} did not parse to a mapping")
        cfg.update(overlay)
        applied.append(str(overlay_path))
    if applied:
        cfg["_overlays"] = applied
    return cfg


def require(cfg: dict, key: str) -> object:
    """Fetch a key that must be set; a null is an unmade decision, not a default."""
    if key not in cfg:
        raise ConfigError(f"config key {key!r} is absent")
    value = cfg[key]
    if value is None:
        raise ConfigError(f"config key {key!r} is null and has no default; set it in the run layer")
    return value
