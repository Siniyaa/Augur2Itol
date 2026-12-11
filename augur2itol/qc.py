"""The quality-control report.

Run before anything is uploaded: it states how many tips carry each annotated
attribute, whether identifiers are unique and safe, and whether branch lengths
survived the export. Silent gaps in these are the usual cause of an iTOL figure
that looks finished but shows the wrong thing.
"""

from __future__ import annotations

from typing import Dict, List, Optional, Sequence

from .auspice import AuspiceDataset, get_attr, is_leaf, node_name
from .newick import missing_branch_lengths


def collect(
    dataset: AuspiceDataset,
    attributes: Sequence[str],
    branch_lengths: str = "divergence",
) -> Dict[str, object]:
    leaves = dataset.leaves
    names = [node_name(n) for n in leaves]
    duplicates = sorted({n for n in names if names.count(n) > 1}) if len(set(names)) != len(names) else []
    report: Dict[str, object] = {
        "nodes_total": len(dataset),
        "tips_total": len(leaves),
        "internal_nodes": len(dataset) - len(leaves),
        "tips_unnamed": sum(1 for n in names if not n),
        "tips_duplicate_names": len(duplicates),
        "duplicate_examples": duplicates[:10],
        "branch_length_mode": branch_lengths,
        "nodes_missing_branch_length": missing_branch_lengths(dataset, branch_lengths),
    }
    for attribute in attributes:
        if not attribute:
            continue
        present = sum(1 for n in leaves if get_attr(n, attribute))
        report[f"tips_with_{attribute}"] = present
        report[f"tips_missing_{attribute}"] = len(leaves) - present
    return report


def write_report(report: Dict[str, object], path) -> None:
    lines = ["metric\tvalue"]
    for key, value in report.items():
        if isinstance(value, list):
            value = "; ".join(str(v) for v in value) if value else "none"
        lines.append(f"{key}\t{value}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def warnings(report: Dict[str, object]) -> List[str]:
    out: List[str] = []
    if report.get("tips_unnamed"):
        out.append(f"{report['tips_unnamed']} tips have no name and cannot be annotated.")
    if report.get("tips_duplicate_names"):
        out.append(
            f"{report['tips_duplicate_names']} tip names occur more than once; "
            "iTOL will apply annotations to every match."
        )
    missing = report.get("nodes_missing_branch_length") or 0
    if missing:
        out.append(
            f"{missing} nodes have no branch length under mode "
            f"'{report.get('branch_length_mode')}'; the tree will render as a cladogram."
        )
    for key, value in report.items():
        if key.startswith("tips_missing_") and value:
            attribute = key[len("tips_missing_"):]
            out.append(f"{value} tips have no value for '{attribute}'.")
    return out
