"""Introduction events into a focal set of trait values.

Definition used here. Let ``T`` be a discrete trait reconstructed by
``augur traits`` and ``F`` the set of focal values. A node ``n`` with parent
``p`` is an *introduction* when

1. ``T(n)`` is in ``F``,
2. ``T(p)`` is not in ``F``, and
3. the posterior support for ``T(n)`` is at least ``intro_min_confidence``.

Each introduction is reported with its inferred source, its support and the
number of tips descending from it, so that a single imported tip and a large
established clade are not presented as equivalent events. Accepting a *set* of
focal values matters whenever one place is recorded under more than one label,
for example when locally sequenced and publicly deposited genomes from the same
country carry different trait strings.
"""

from __future__ import annotations

from ..auspice import get_attr, get_confidence, node_name
from ..itol import colorstrip_dataset, piechart_dataset

NAME = "introductions"
DATASET_TYPE = "DATASET_COLORSTRIP + DATASET_PIECHART"
DESCRIPTION = "Mark inferred introductions into a focal set of trait values."

INTRO_COLOR = "#d73027"
RESIDUAL_COLOR = "#d9d9d9"


def reconstruction_quality(dataset, trait) -> dict:
    """How far the trait has actually been reconstructed onto internal nodes.

    Counting state changes is only meaningful when the trait exists at internal
    nodes, which is what ``augur traits`` produces. A tip-only metadata column
    leaves every internal node empty, so every focal tip looks like a separate
    introduction. This is reported, and warned about, rather than silently
    producing a large and meaningless count.
    """
    internals = dataset.internals
    with_value = sum(1 for node in internals if get_attr(node, trait))
    with_support = 0
    for node in internals:
        value = get_attr(node, trait)
        if value and get_confidence(node, trait, value) is not None:
            with_support += 1
    total = len(internals) or 1
    return {
        "internal_nodes": len(internals),
        "internal_with_value": with_value,
        "internal_with_support": with_support,
        "reconstructed_fraction": round(with_value / total, 4),
        "support_fraction": round(with_support / total, 4),
    }


def find_introductions(dataset, trait, focal, min_confidence):
    focal_set = {str(value) for value in focal}
    events = []
    for node in dataset.iter_nodes():
        parent = dataset.parent_of(node)
        if parent is None:
            continue
        name = node_name(node)
        if not name:
            continue
        value = get_attr(node, trait)
        if value not in focal_set:
            continue
        if get_attr(parent, trait) in focal_set:
            continue  # already inside the focal set: the same introduction
        support = get_confidence(node, trait, value)
        if support is not None and support < min_confidence:
            continue
        events.append({
            "node": name,
            "value": value,
            "source": get_attr(parent, trait) or "unresolved",
            "support": support,
            "tips": dataset.tips_below(node),
            "is_tip": not (node.get("children") or []),
        })
    events.sort(key=lambda e: (-e["tips"], e["node"]))
    return events


def generate(context) -> dict:
    dataset = context["dataset"]
    config = context["config"]
    trait = config.get("focal_trait", "country")
    focal = config.get("focal_values", [])
    min_confidence = float(config.get("intro_min_confidence", 0.8))

    if not focal:
        context["report"][NAME] = {"skipped": "no focal_values configured"}
        return {}

    quality = reconstruction_quality(dataset, trait)
    events = find_introductions(dataset, trait, focal, min_confidence)
    title = "Introductions into " + ", ".join(focal)

    strip_rows = [
        (event["node"], INTRO_COLOR,
         "from {source} (support {support}, {tips} tips)".format(
             source=event["source"],
             support="n/a" if event["support"] is None else f"{event['support']:.2f}",
             tips=event["tips"]))
        for event in events
    ]
    legend = {f"Introduction (support >= {min_confidence:g})": INTRO_COLOR}

    pie_rows = []
    for event in events:
        support = 1.0 if event["support"] is None else event["support"]
        pie_rows.append((event["node"], "1", f"{event['tips'] ** 0.5:.3f}",
                         f"{support:.3f}", f"{max(0.0, 1.0 - support):.3f}"))

    slug = "_".join(value.replace(" ", "-") for value in focal)[:60] or "focal"
    notes = []
    if quality["reconstructed_fraction"] < 0.9:
        notes.append(
            "the trait '{t}' is present on only {p:.0%} of internal nodes; run "
            "'augur traits' so that ancestral states exist, or these counts are "
            "not introduction events".format(t=trait, p=quality["reconstructed_fraction"])
        )
    if quality["support_fraction"] < 0.5:
        notes.append(
            "no posterior support is available for '{t}' on most internal nodes, "
            "so the confidence threshold could not be applied".format(t=trait)
        )

    context["report"][NAME] = {
        "trait": trait,
        "reconstruction": quality,
        "notes": notes,
        "focal_values": list(focal),
        "min_confidence": min_confidence,
        "introductions": len(events),
        "introductions_leading_to_one_tip": sum(1 for e in events if e["tips"] == 1),
        "largest_introduced_clade_tips": max((e["tips"] for e in events), default=0),
        "tips_explained": sum(e["tips"] for e in events),
        "sources": sorted({e["source"] for e in events}),
        "events": events,
    }
    return {
        f"dataset_introductions_{slug}.txt": colorstrip_dataset(
            strip_rows, label=title, legend_title="Introduction", legend=legend,
            strip_width=14, show_internal=True,
        ),
        f"dataset_introductions_{slug}_support.txt": piechart_dataset(
            pie_rows, label=title + " (support)",
            field_labels=["support", "residual"],
            field_colors=[INTRO_COLOR, RESIDUAL_COLOR],
            legend_title="Posterior support",
        ),
    }
