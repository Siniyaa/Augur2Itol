"""Writers for the iTOL annotation file formats.

Every dataset type iTOL accepts is a header block followed by a ``DATA``
section. Centralising the header construction here is what keeps the plugins
short and keeps field order consistent with the templates published with iTOL.
"""

from __future__ import annotations

from typing import Dict, Iterable, List, Optional, Sequence

SEPARATOR = "\t"

#: Qualitative palette (Vega category20, reordered so adjacent entries differ in
#: hue as well as lightness; grey reserved for 'other', near-white for missing).
PALETTE: Sequence[str] = (
    "#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
    "#8c564b", "#e377c2", "#17becf", "#bcbd22", "#393b79",
    "#637939", "#8c6d31", "#843c39", "#7b4173", "#3182bd",
    "#31a354", "#756bb1", "#e6550d", "#6baed6", "#fd8d3c",
    "#74c476", "#9e9ac8", "#fb6a4a", "#c7c7c7", "#dbdb8d",
)
OTHER_COLOR = "#bdbdbd"
MISSING_COLOR = "#f0f0f0"

OTHER_LABEL = "Other"
MISSING_LABEL = "Not recorded"


def assign_colors(categories: Iterable[str]) -> Dict[str, str]:
    """Stable colour per category; reserved colours for 'other' and missing."""
    colors: Dict[str, str] = {}
    index = 0
    for category in categories:
        if category in colors:
            continue
        if category == OTHER_LABEL:
            colors[category] = OTHER_COLOR
        elif category == MISSING_LABEL:
            colors[category] = MISSING_COLOR
        else:
            colors[category] = PALETTE[index % len(PALETTE)]
            index += 1
    return colors


def _legend(labels: Sequence[str], colors: Sequence[str], shapes: Optional[Sequence[str]] = None) -> List[str]:
    if not labels:
        return []
    shapes = list(shapes) if shapes else ["1"] * len(labels)
    return [
        "LEGEND_SHAPES" + SEPARATOR + SEPARATOR.join(shapes),
        "LEGEND_COLORS" + SEPARATOR + SEPARATOR.join(colors),
        "LEGEND_LABELS" + SEPARATOR + SEPARATOR.join(labels),
    ]


def _block(kind: str, label: str, color: str, extra: Sequence[str], data: Sequence[str]) -> str:
    lines = [kind, "SEPARATOR TAB", f"DATASET_LABEL{SEPARATOR}{label}", f"COLOR{SEPARATOR}{color}"]
    lines.extend(extra)
    lines.append("DATA")
    lines.extend(data)
    return "\n".join(lines) + "\n"


def labels_dataset(rows: Sequence[Sequence[str]]) -> str:
    """LABELS: replacement display names, ``(id, label)``."""
    lines = ["LABELS", "SEPARATOR TAB", "DATA"]
    lines.extend(f"{i}{SEPARATOR}{text}" for i, text in rows)
    return "\n".join(lines) + "\n"


def tree_colors_dataset(rows: Sequence[Sequence[str]]) -> str:
    """TREE_COLORS: ``(id, type, colour, style_or_label)``."""
    lines = ["TREE_COLORS", "SEPARATOR TAB", "DATA"]
    for row in rows:
        lines.append(SEPARATOR.join(str(x) for x in row))
    return "\n".join(lines) + "\n"


def colorstrip_dataset(
    rows: Sequence[Sequence[str]],
    label: str,
    legend_title: str,
    legend: Optional[Dict[str, str]] = None,
    strip_width: int = 25,
    show_internal: bool = False,
) -> str:
    extra = [
        f"STRIP_WIDTH{SEPARATOR}{strip_width}",
        f"MARGIN{SEPARATOR}2",
        f"BORDER_WIDTH{SEPARATOR}0",
        f"SHOW_INTERNAL{SEPARATOR}{1 if show_internal else 0}",
        f"LEGEND_TITLE{SEPARATOR}{legend_title}",
    ]
    if legend:
        extra.extend(_legend(list(legend.keys()), list(legend.values())))
    data = [f"{i}{SEPARATOR}{color}{SEPARATOR}{text}" for i, color, text in rows]
    return _block("DATASET_COLORSTRIP", label, "#000000", extra, data)


def heatmap_dataset(rows: Sequence[Sequence[str]], label: str, field_label: str, color: str) -> str:
    extra = [
        f"FIELD_LABELS{SEPARATOR}{field_label}",
        f"FIELD_COLORS{SEPARATOR}{color}",
        f"COLOR_MIN{SEPARATOR}#f7fbff",
        f"COLOR_MAX{SEPARATOR}{color}",
        f"USE_MID_COLOR{SEPARATOR}0",
    ]
    data = [f"{i}{SEPARATOR}{value}" for i, value in rows]
    return _block("DATASET_HEATMAP", label, "#000000", extra, data)


def symbol_dataset(
    rows: Sequence[Sequence[str]],
    label: str,
    legend_title: str,
    legend_labels: Sequence[str],
    legend_colors: Sequence[str],
    legend_shapes: Sequence[str],
) -> str:
    extra = [f"LEGEND_TITLE{SEPARATOR}{legend_title}", f"MAXIMUM_SIZE{SEPARATOR}10"]
    extra.extend(_legend(legend_labels, legend_colors, legend_shapes))
    data = [SEPARATOR.join(str(x) for x in row) for row in rows]
    return _block("DATASET_SYMBOL", label, "#000000", extra, data)


def piechart_dataset(
    rows: Sequence[Sequence[str]],
    label: str,
    field_labels: Sequence[str],
    field_colors: Sequence[str],
    legend_title: str,
    maximum_size: int = 25,
) -> str:
    extra = [
        f"FIELD_LABELS{SEPARATOR}" + SEPARATOR.join(field_labels),
        f"FIELD_COLORS{SEPARATOR}" + SEPARATOR.join(field_colors),
        f"MAXIMUM_SIZE{SEPARATOR}{maximum_size}",
        f"LEGEND_TITLE{SEPARATOR}{legend_title}",
    ]
    extra.extend(_legend(list(field_labels), list(field_colors)))
    data = [SEPARATOR.join(str(x) for x in row) for row in rows]
    return _block("DATASET_PIECHART", label, "#000000", extra, data)


def popup_dataset(rows: Sequence[Sequence[str]]) -> str:
    """POPUP_INFO: ``(id, title, html)``; the HTML must not contain tabs."""
    lines = ["POPUP_INFO", "SEPARATOR TAB", "DATA"]
    for node_id, title, html in rows:
        lines.append(f"{node_id}{SEPARATOR}{title}{SEPARATOR}{html}")
    return "\n".join(lines) + "\n"


def collapse_dataset(node_ids: Sequence[str]) -> str:
    lines = ["COLLAPSE", "DATA"]
    lines.extend(node_ids)
    return "\n".join(lines) + "\n"
