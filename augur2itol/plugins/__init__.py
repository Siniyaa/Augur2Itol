"""Annotation plugins.

A plugin is a module exposing ``NAME``, ``DATASET_TYPE``, ``DESCRIPTION`` and a
``generate(context)`` function returning ``{filename: file_contents}``. Modules
in this package are discovered automatically, and third-party plugins may be
registered through the ``augur2itol.plugins`` entry-point group, so the set of
annotations is extensible without modifying the core.
"""

from __future__ import annotations

import importlib
import pkgutil
from types import ModuleType
from typing import Dict, List

_CACHE: Dict[str, ModuleType] = {}


def _builtin_modules() -> Dict[str, ModuleType]:
    found: Dict[str, ModuleType] = {}
    for info in pkgutil.iter_modules(__path__):
        if info.name.startswith("_"):
            continue
        module = importlib.import_module(f"{__name__}.{info.name}")
        if hasattr(module, "generate"):
            found[getattr(module, "NAME", info.name)] = module
    return found


def _entry_point_modules() -> Dict[str, ModuleType]:
    found: Dict[str, ModuleType] = {}
    try:
        from importlib.metadata import entry_points
    except ImportError:  # pragma: no cover - Python < 3.8
        return found
    try:
        selected = entry_points(group="augur2itol.plugins")
    except TypeError:  # pragma: no cover - Python 3.8/3.9 API
        selected = entry_points().get("augur2itol.plugins", [])
    for entry in selected:
        try:
            module = entry.load()
        except Exception:  # pragma: no cover - a broken third-party plugin
            continue
        if hasattr(module, "generate"):
            found[getattr(module, "NAME", entry.name)] = module
    return found


def available() -> Dict[str, ModuleType]:
    if not _CACHE:
        _CACHE.update(_builtin_modules())
        _CACHE.update(_entry_point_modules())
    return dict(_CACHE)


def names() -> List[str]:
    return sorted(available())


def load(name: str) -> ModuleType:
    plugins = available()
    if name not in plugins:
        raise KeyError(f"Unknown plugin {name!r}. Available: {', '.join(sorted(plugins))}")
    return plugins[name]


def describe() -> List[dict]:
    rows = []
    for name, module in sorted(available().items()):
        rows.append({
            "name": name,
            "dataset_type": getattr(module, "DATASET_TYPE", ""),
            "description": getattr(module, "DESCRIPTION", "").strip(),
        })
    return rows
