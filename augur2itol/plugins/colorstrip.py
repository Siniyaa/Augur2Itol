"""Colour strip for a categorical attribute, with category control.

Trees commonly carry more categories than a legend can distinguish. The
``colorstrip_top_n`` setting keeps the most frequent categories and groups the
remainder, and ``colorstrip_force_keep`` protects categories that matter to the
analysis even when they are rare.
"""

from __future__ import annotations

from collections import Counter

from ..auspice import get_attr, node_name
from ..itol import MISSING_LABEL, OTHER_LABEL, assign_colors, colorstrip_dataset

NAME = "colorstrip"
DATASET_TYPE = "DATASET_COLORSTRIP"
DESCRIPTION = "Colour strip for a categorical attribute, with top-N grouping."


def generate(context) -> dict:
    dataset = context["dataset"]
    config = context["config"]
    attribute = config.get("colorstrip_attr", "country")
    label = config.get("colorstrip_label") or attribute
    top_n = int(config.get("colorstrip_top_n", 20))
    force_keep = set(config.get("colorstrip_force_keep", []))
    include_missing = bool(config.get("colorstrip_include_missing", True))

    raw = []
    counts = Counter()
    for leaf in dataset.leaves:
        identifier = node_name(leaf)
        if not identifier:
            continue
        value = get_attr(leaf, attribute)
        if not value:
            if not include_missing:
                continue
            value = MISSING_LABEL
        raw.append((identifier, value))
        counts[value] += 1

    keep = {value for value, _ in counts.most_common(top_n)} | force_keep
    if include_missing:
        keep.add(MISSING_LABEL)

    rows_mapped = [(i, v if v in keep else OTHER_LABEL) for i, v in raw]
    ordered = sorted({v for _, v in rows_mapped}, key=lambda v: (-counts.get(v, 0), v))
    colors = assign_colors(ordered)
    rows = [(i, colors[v], v) for i, v in rows_mapped]
    context["report"][NAME] = {
        "attribute": attribute,
        "categories_present": len(counts),
        "categories_shown": len(ordered),
        "grouped_as_other": sum(1 for _, v in rows_mapped if v == OTHER_LABEL),
    }
    return {
        f"dataset_colorstrip_{attribute}.txt": colorstrip_dataset(
            rows, label=label, legend_title=label, legend=colors
        )
    }
