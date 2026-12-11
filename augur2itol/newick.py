"""Newick export.

Auspice stores cumulative divergence (``div``) and, for time-resolved trees, a
numeric date (``num_date``) on every node. A branch length is the difference
between a node and its parent, so both a divergence tree and a time tree can be
written from the same document. Topology-only output remains available but is
not the default: a tree without branch lengths is a cladogram, and distances
read off it are meaningless.
"""

from __future__ import annotations

from typing import Optional

from .auspice import AuspiceDataset, get_number, is_leaf, node_name

#: Characters that terminate or delimit a token in the Newick grammar.
_SPECIAL = set(" \t\n,:;()[]'")

BRANCH_LENGTH_CHOICES = ("divergence", "time", "none")


def escape_name(name: str) -> str:
    """Quote a label if the Newick grammar requires it.

    Unquoted labels may not contain whitespace or the structural characters.
    Single quotes inside a quoted label are doubled, per the Newick convention.
    """
    name = str(name)
    if name == "":
        return ""
    if any(ch in _SPECIAL for ch in name):
        return "'" + name.replace("'", "''") + "'"
    return name



def format_length(length: float, precision: int = 8) -> str:
    """Fixed-point branch length with trailing zeros removed, never empty."""
    text = f"{length:.{precision}f}".rstrip("0").rstrip(".")
    return text if text else "0"


def _length(node: dict, parent: Optional[dict], mode: str) -> Optional[float]:
    if mode == "none" or parent is None:
        return None
    key = "div" if mode == "divergence" else "num_date"
    child_value = get_number(node, key)
    parent_value = get_number(parent, key)
    if child_value is None or parent_value is None:
        return None
    return max(0.0, child_value - parent_value)


def to_newick(
    dataset: AuspiceDataset,
    branch_lengths: str = "divergence",
    internal_names: bool = True,
    precision: int = 8,
) -> str:
    """Serialise ``dataset`` to a Newick string terminated by a semicolon."""
    if branch_lengths not in BRANCH_LENGTH_CHOICES:
        raise ValueError(
            f"branch_lengths must be one of {BRANCH_LENGTH_CHOICES}, got {branch_lengths!r}"
        )

    def render(node: dict, parent: Optional[dict]) -> str:
        children = node.get("children") or []
        if children:
            inner = ",".join(render(child, node) for child in children)
            label = escape_name(node_name(node)) if internal_names else ""
            text = f"({inner}){label}"
        else:
            text = escape_name(node_name(node))
        length = _length(node, parent, branch_lengths)
        if length is not None:
            text += ":" + format_length(length, precision)
        return text

    return render(dataset.tree, None) + ";"


def missing_branch_lengths(dataset: AuspiceDataset, mode: str) -> int:
    """Count non-root nodes for which ``mode`` yields no branch length."""
    if mode == "none":
        return 0
    missing = 0
    for node in dataset.iter_nodes():
        parent = dataset.parent_of(node)
        if parent is None:
            continue
        if _length(node, parent, mode) is None:
            missing += 1
    return missing


def tip_count(dataset: AuspiceDataset) -> int:
    return sum(1 for node in dataset.iter_nodes() if is_leaf(node))
