"""Collapse clades that contain no tip of interest."""

from __future__ import annotations

from ..auspice import get_attr, is_leaf, node_name
from ..itol import collapse_dataset

NAME = "collapse"
DATASET_TYPE = "COLLAPSE"
DESCRIPTION = "Collapse subtrees holding no tip whose attribute matches the focal values."


def generate(context) -> dict:
    dataset = context["dataset"]
    config = context["config"]
    trait = config.get("focal_trait", "country")
    focal = {str(v) for v in config.get("focal_values", [])}
    if not focal:
        context["report"][NAME] = {"skipped": "no focal_values configured"}
        return {}

    keep: dict = {}

    def visit(node) -> bool:
        if is_leaf(node):
            matched = get_attr(node, trait) in focal
            keep[id(node)] = matched
            return matched
        matched = False
        for child in node.get("children") or []:
            matched = visit(child) or matched
        keep[id(node)] = matched
        return matched

    visit(dataset.tree)

    collapsed = []
    def mark(node) -> None:
        if is_leaf(node):
            return
        if not keep[id(node)]:
            name = node_name(node)
            if name:
                collapsed.append(name)
            return
        for child in node.get("children") or []:
            mark(child)

    mark(dataset.tree)
    context["report"][NAME] = {"collapsed_nodes": len(collapsed), "trait": trait}
    return {"dataset_collapse.txt": collapse_dataset(sorted(collapsed))}
