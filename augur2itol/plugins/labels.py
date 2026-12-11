"""Readable tip labels assembled from node attributes.

The identifier is kept whole: abbreviating it risks making two tips share a
label, which is indistinguishable from a duplicate in the rendered figure.
"""

from __future__ import annotations

from ..auspice import get_attr, node_name
from ..itol import labels_dataset

NAME = "labels"
DATASET_TYPE = "LABELS"
DESCRIPTION = "Replace identifiers with a label built from chosen attributes."


def generate(context) -> dict:
    dataset = context["dataset"]
    attributes = context["config"].get("label_attrs", [])
    rows = []
    for leaf in dataset.leaves:
        identifier = node_name(leaf)
        if not identifier:
            continue
        parts = [identifier]
        for attribute in attributes:
            value = get_attr(leaf, attribute)
            if value:
                parts.append(value)
        rows.append((identifier, " | ".join(parts)))
    return {"dataset_labels.txt": labels_dataset(rows)}
