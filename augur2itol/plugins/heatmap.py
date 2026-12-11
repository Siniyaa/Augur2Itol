"""Heatmap strip for a numeric attribute, such as the inferred date."""

from __future__ import annotations

from ..auspice import get_number, node_name
from ..itol import heatmap_dataset

NAME = "heatmap"
DATASET_TYPE = "DATASET_HEATMAP"
DESCRIPTION = "Single-field heatmap for a numeric attribute."


def generate(context) -> dict:
    dataset = context["dataset"]
    config = context["config"]
    attribute = config.get("heatmap_attr", "num_date")
    label = config.get("heatmap_label") or attribute
    color = config.get("heatmap_color", "#3b6fb6")

    rows = []
    for leaf in dataset.leaves:
        identifier = node_name(leaf)
        value = get_number(leaf, attribute)
        if identifier and value is not None:
            rows.append((identifier, f"{value:.4f}"))
    context["report"][NAME] = {"attribute": attribute, "tips_with_value": len(rows)}
    return {
        f"dataset_heatmap_{attribute}.txt": heatmap_dataset(
            rows, label=label, field_label=attribute, color=color
        )
    }
