"""Configuration.

Settings reach the plugins through one object, assembled from four sources in
increasing order of precedence: built-in defaults, a JSON configuration file,
the legacy ``ITOL_*`` environment variables, and ``--set key=value`` on the
command line. Recording the resolved configuration alongside the output is what
makes a run reproducible; ``Config.provenance`` reports where each value came
from.
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional

DEFAULTS: Dict[str, Any] = {
    # introduction analysis
    "focal_trait": "country",
    "focal_values": [],
    "intro_min_confidence": 0.8,
    # colour strip
    "colorstrip_attr": "country",
    "colorstrip_label": None,
    "colorstrip_top_n": 20,
    "colorstrip_force_keep": [],
    "colorstrip_include_missing": True,
    # heatmap
    "heatmap_attr": "num_date",
    "heatmap_label": None,
    "heatmap_color": "#3b6fb6",
    # symbols
    "symbol_attr": "",
    "symbol_label": None,
    "symbol_size": 4,
    # tree colours and labels
    "tree_colors_attr": "region",
    "label_attrs": ["date", "region"],
    # mutations and structure
    "gene": "",
    "cumulative_mutations": True,
    "structure_url": "",
    "structure_offset": 0,
    "viewer_url": "",
    "mutation_index_url": "mutations_index.json",
    "mutation_index_file": "",
    "popup_internal_nodes": True,
    "popup_max_mutations": 12,
}

#: Legacy environment variables, kept so that existing scripts keep working.
ENV_ALIASES: Dict[str, str] = {
    "ITOL_FOCAL_COUNTRY": "focal_values",
    "ITOL_INTRO_TRAIT": "focal_trait",
    "ITOL_INTRO_MIN_CONF": "intro_min_confidence",
    "ITOL_COLORSTRIP_ATTR": "colorstrip_attr",
    "ITOL_COLORSTRIP_LABEL": "colorstrip_label",
    "ITOL_COLORSTRIP_TOP_N": "colorstrip_top_n",
    "ITOL_COLORSTRIP_FORCE_KEEP": "colorstrip_force_keep",
    "ITOL_COLORSTRIP_INCLUDE_NA": "colorstrip_include_missing",
    "ITOL_HEATMAP_ATTR": "heatmap_attr",
    "ITOL_HEATMAP_LABEL": "heatmap_label",
    "ITOL_HEATMAP_COLOR": "heatmap_color",
    "ITOL_SYMBOL_ATTR": "symbol_attr",
    "ITOL_SYMBOL_LABEL": "symbol_label",
    "ITOL_SYMBOL_SIZE": "symbol_size",
}

_LIST_KEYS = {"focal_values", "colorstrip_force_keep", "label_attrs"}
_BOOL_KEYS = {"colorstrip_include_missing", "cumulative_mutations", "popup_internal_nodes"}
_INT_KEYS = {"colorstrip_top_n", "symbol_size", "popup_max_mutations"}
#: Either one integer or per-chain pairs such as ``A=0,B=12``.
_OFFSET_KEYS = {"structure_offset"}
_FLOAT_KEYS = {"intro_min_confidence"}


def _coerce(key: str, value: Any) -> Any:
    if value is None:
        return None
    if key in _LIST_KEYS:
        if isinstance(value, (list, tuple)):
            return [str(v).strip() for v in value if str(v).strip()]
        return [part.strip() for part in str(value).split(",") if part.strip()]
    if key in _BOOL_KEYS:
        if isinstance(value, bool):
            return value
        return str(value).strip().lower() not in {"0", "false", "no", ""}
    if key in _INT_KEYS:
        return int(float(value))
    if key in _OFFSET_KEYS:
        from .structure import parse_offset
        text = str(value).strip()
        parsed = parse_offset(text)           # raises on anything unusable
        return parsed if isinstance(parsed, int) else text
    if key in _FLOAT_KEYS:
        return float(value)
    return value


@dataclass
class Config:
    values: Dict[str, Any] = field(default_factory=lambda: dict(DEFAULTS))
    provenance: Dict[str, str] = field(default_factory=dict)

    def __post_init__(self) -> None:
        for key in self.values:
            self.provenance.setdefault(key, "default")

    # ----------------------------------------------------------- construction
    @classmethod
    def assemble(
        cls,
        path: Optional[Path] = None,
        overrides: Optional[List[str]] = None,
        environ: Optional[Dict[str, str]] = None,
        use_env: bool = True,
    ) -> "Config":
        cfg = cls()
        if path:
            raw = json.loads(Path(path).read_text(encoding="utf-8"))
            if not isinstance(raw, dict):
                raise ValueError(f"{path}: expected a JSON object of settings.")
            for key, value in raw.items():
                cfg.set(key, value, source=f"file:{Path(path).name}")
        if use_env:
            environ = os.environ if environ is None else environ
            for env_key, key in ENV_ALIASES.items():
                if env_key in environ and environ[env_key] != "":
                    cfg.set(key, environ[env_key], source=f"env:{env_key}")
        for item in overrides or []:
            if "=" not in item:
                raise ValueError(f"--set expects key=value, got {item!r}")
            key, value = item.split("=", 1)
            cfg.set(key.strip(), value, source="cli")
        return cfg

    # ------------------------------------------------------------- accessors
    def set(self, key: str, value: Any, source: str = "cli") -> None:
        if key not in DEFAULTS:
            raise KeyError(f"Unknown setting {key!r}. Known settings: {', '.join(sorted(DEFAULTS))}")
        self.values[key] = _coerce(key, value)
        self.provenance[key] = source

    def get(self, key: str, default: Any = None) -> Any:
        value = self.values.get(key, default)
        if value is None:
            return default
        return value

    def __getitem__(self, key: str) -> Any:
        return self.values[key]

    def as_dict(self) -> Dict[str, Any]:
        return dict(self.values)

    def non_default(self) -> Dict[str, Any]:
        return {k: v for k, v in self.values.items() if self.provenance.get(k) != "default"}
