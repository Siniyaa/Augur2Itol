"""Symbols at tips for a categorical attribute."""

from __future__ import annotations

from collections import Counter

from ..auspice import get_attr, node_name
from ..itol import MISSING_LABEL, PALETTE

NAME = "symbol"
DATASET_TYPE = "DATASET_SYMBOL"
DESCRIPTION = "Shape-and-colour symbols at tips for a categorical attribute."

#: iTOL shape codes: 1 square, 2 circle, 3 star, 4 right triangle, 5 left triangle, 6 checkmark.
SHAPES = ("2", "1", "3", "4", "5", "6")


def generate(context) -> dict:
    from ..itol import symbol_dataset

    dataset = context["dataset"]
    config = context["config"]
    attribute = config.get("symbol_attr", "")
    if not attribute:
        context["report"][NAME] = {"skipped": "no symbol_attr configured"}
        return {}
    label = config.get("symbol_label") or attribute
    size = int(config.get("symbol_size", 4))

    values = []
    for leaf in dataset.leaves:
        identifier = node_name(leaf)
        if not identifier:
            continue
        values.append((identifier, get_attr(leaf, attribute) or MISSING_LABEL))

    counts = Counter(value for _, value in values)
    categories = [value for value, _ in counts.most_common()]
    shapes = {c: SHAPES[i % len(SHAPES)] for i, c in enumerate(categories)}
    colors = {c: PALETTE[i % len(PALETTE)] for i, c in enumerate(categories)}
    for category in categories:
        if category == MISSING_LABEL:
            colors[category] = "#9e9e9e"

    rows = [
        (identifier, shapes[value], size, colors[value], "1", "1", value)
        for identifier, value in values
    ]
    context["report"][NAME] = {"attribute": attribute, "categories": len(categories)}
    return {
        f"dataset_symbol_{attribute}.txt": symbol_dataset(
            rows,
            label=label,
            legend_title=label,
            legend_labels=categories,
            legend_colors=[colors[c] for c in categories],
            legend_shapes=[shapes[c] for c in categories],
        )
    }
