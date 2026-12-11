"""Branch colouring by a categorical attribute."""

from __future__ import annotations

from ..auspice import get_attr, node_name
from ..itol import MISSING_LABEL, assign_colors, tree_colors_dataset

NAME = "tree_colors"
DATASET_TYPE = "TREE_COLORS"
DESCRIPTION = "Colour terminal branches by a categorical attribute."


def generate(context) -> dict:
    dataset = context["dataset"]
    attribute = context["config"].get("tree_colors_attr", "region")
    values = [get_attr(leaf, attribute) or MISSING_LABEL for leaf in dataset.leaves]
    colors = assign_colors(sorted(set(values)))
    rows = []
    for leaf, value in zip(dataset.leaves, values):
        identifier = node_name(leaf)
        if identifier:
            rows.append((identifier, "branch", colors[value], "normal"))
    context["report"][NAME] = {"attribute": attribute, "categories": len(colors)}
    return {f"dataset_tree_colors_{attribute}.txt": tree_colors_dataset(rows)}
