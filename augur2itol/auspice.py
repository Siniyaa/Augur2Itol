"""Reading and traversing Auspice v2 JSON documents."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, Iterator, List, Optional, Tuple


class AuspiceError(ValueError):
    """Raised when a file is not a usable Auspice dataset."""


class AuspiceDataset:
    """An Auspice v2 dataset with the derived indices augur2itol needs.

    The class is deliberately thin: it parses the document once and exposes the
    node list, the parent map and attribute access, so that every plugin sees
    the same traversal order and the same notion of a tip.
    """

    def __init__(self, data: Dict[str, Any], source: Optional[Path] = None):
        if "tree" not in data:
            raise AuspiceError(
                "No top-level 'tree' key. Expected the output of 'augur export v2'."
            )
        tree = data["tree"]
        if isinstance(tree, list):  # some exports wrap the root in a list
            if len(tree) != 1:
                raise AuspiceError("Unsupported 'tree' value: expected one root node.")
            tree = tree[0]
        self.data = data
        self.meta = data.get("meta", {}) or {}
        self.tree = tree
        self.source = source
        self.nodes: List[dict] = []
        self.parent: Dict[int, Optional[dict]] = {}
        self._index()

    # ------------------------------------------------------------------ setup
    @classmethod
    def from_path(cls, path) -> "AuspiceDataset":
        path = Path(path)
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
        except json.JSONDecodeError as exc:
            raise AuspiceError(f"{path} is not valid JSON: {exc}") from exc
        return cls(data, source=path)

    def _index(self) -> None:
        stack: List[Tuple[dict, Optional[dict]]] = [(self.tree, None)]
        while stack:
            node, parent = stack.pop()
            self.nodes.append(node)
            self.parent[id(node)] = parent
            for child in reversed(node.get("children") or []):
                stack.append((child, node))

    # -------------------------------------------------------------- traversal
    def __len__(self) -> int:
        return len(self.nodes)

    def iter_nodes(self) -> Iterator[dict]:
        return iter(self.nodes)

    @property
    def leaves(self) -> List[dict]:
        return [n for n in self.nodes if is_leaf(n)]

    @property
    def internals(self) -> List[dict]:
        return [n for n in self.nodes if not is_leaf(n)]

    def parent_of(self, node: dict) -> Optional[dict]:
        return self.parent.get(id(node))

    def tips_below(self, node: dict) -> int:
        """Number of tips descending from ``node`` (``node`` itself if a tip)."""
        if is_leaf(node):
            return 1
        total = 0
        stack = list(node.get("children") or [])
        while stack:
            cur = stack.pop()
            kids = cur.get("children") or []
            if kids:
                stack.extend(kids)
            else:
                total += 1
        return total

    # ------------------------------------------------------------- attributes
    def attribute_keys(self) -> Dict[str, int]:
        counts: Dict[str, int] = {}
        for node in self.nodes:
            for key in (node.get("node_attrs") or {}):
                counts[key] = counts.get(key, 0) + 1
        return counts

    def genes(self) -> List[str]:
        names = set()
        for node in self.nodes:
            muts = ((node.get("branch_attrs") or {}).get("mutations") or {})
            names.update(muts.keys())
        return sorted(names)

    def reference_sequence(self, gene: str) -> Optional[str]:
        """Root sequence of one gene, where ``augur export v2`` has written it.

        The amino-acid sequence of the reference is what allows a residue offset
        to be derived from the document rather than supplied by the analyst.
        """
        sequences = self.data.get("root_sequence") or {}
        value = sequences.get(gene)
        return value if isinstance(value, str) and value else None


def is_leaf(node: dict) -> bool:
    return not (node.get("children") or [])


def get_attr(node: dict, key: str, default: str = "") -> str:
    """Value of a categorical/scalar node attribute, or ``default``.

    Auspice writes most attributes as ``{"value": ..., "confidence": ...}`` but
    some, notably ``div``, as a bare number; both forms are accepted.
    """
    entry = (node.get("node_attrs") or {}).get(key)
    if isinstance(entry, dict):
        value = entry.get("value")
    elif isinstance(entry, (str, int, float)):
        value = entry
    else:
        value = None
    if value is None or str(value).strip() == "":
        return default
    return str(value)


def get_number(node: dict, key: str) -> Optional[float]:
    """Numeric node attribute, accepting both the object and bare-value forms."""
    entry = (node.get("node_attrs") or {}).get(key)
    if isinstance(entry, dict):
        entry = entry.get("value")
    try:
        return float(entry)
    except (TypeError, ValueError):
        return None


def get_confidence(node: dict, key: str, state: str) -> Optional[float]:
    """Posterior support for ``state`` of trait ``key``, when augur traits wrote one."""
    entry = (node.get("node_attrs") or {}).get(key)
    if not isinstance(entry, dict):
        return None
    conf = entry.get("confidence")
    if not isinstance(conf, dict):
        return None
    try:
        return float(conf[state])
    except (KeyError, TypeError, ValueError):
        return None


def node_name(node: dict) -> str:
    return str(node.get("name") or "")
