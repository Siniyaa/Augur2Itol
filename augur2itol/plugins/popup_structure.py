"""Node popups carrying mutations and a link to the structure viewer.

The popup is the junction between the tree and the structure: it lists the
amino-acid substitutions indexed for that node and links to a viewer that
highlights the corresponding residues. The mutation index is supplied by the
caller, so a popup either shows real substitutions or states plainly that none
were indexed; it never silently reports zero because a file was not found.
"""

from __future__ import annotations

from html import escape
from urllib.parse import quote

from ..auspice import get_attr, is_leaf, node_name
from ..itol import popup_dataset

NAME = "popup_structure"
DATASET_TYPE = "POPUP_INFO"
DESCRIPTION = "Popup with node metadata, indexed mutations and a 3D viewer link."

FIELDS = ("date", "country", "region", "division", "clade")


def _viewer_link(config, node_id: str) -> str:
    viewer = str(config.get("viewer_url", "") or "").strip()
    if not viewer:
        return ""
    parameters = [
        ("node", node_id),
        ("index", str(config.get("mutation_index_url", "mutations_index.json"))),
        ("offset", str(config.get("structure_offset", 0))),
    ]
    structure = str(config.get("structure_url", "") or "").strip()
    if structure:
        parameters.insert(0, ("pdb", structure))
    query = "&".join(f"{key}={quote(str(value), safe='')}" for key, value in parameters)
    return f"{viewer}?{query}"


def generate(context) -> dict:
    dataset = context["dataset"]
    config = context["config"]
    index = context.get("mutation_index") or {}
    gene = str(config.get("gene", "") or "")
    maximum = int(config.get("popup_max_mutations", 12))
    include_internal = bool(config.get("popup_internal_nodes", True))

    nodes = dataset.nodes if include_internal else dataset.leaves
    rows = []
    with_mutations = 0
    for node in nodes:
        node_id = node_name(node)
        if not node_id:
            continue
        record = index.get(node_id, {})
        mutations = list(record.get("mutations") or [])
        if gene:
            mutations = [m for m in mutations if m.startswith(f"{gene}:")]
        if mutations:
            with_mutations += 1

        details = []
        for field in FIELDS:
            value = get_attr(node, field)
            if value:
                details.append(
                    "<tr><td style='padding:3px 10px 3px 0;color:#6b7280'>"
                    f"{escape(field.title())}</td><td style='padding:3px 0'>{escape(value)}</td></tr>"
                )
        kind = "Tip" if is_leaf(node) else "Internal node"
        details.append(
            "<tr><td style='padding:3px 10px 3px 0;color:#6b7280'>Node</td>"
            f"<td style='padding:3px 0'>{kind}</td></tr>"
        )

        if mutations:
            shown = mutations[:maximum]
            text = ", ".join(escape(m) for m in shown)
            if len(mutations) > maximum:
                text += f", and {len(mutations) - len(shown)} more"
            convention = record.get("convention", "")
            mutation_block = (
                f"<div style='margin-top:8px'><b>{len(mutations)} amino-acid "
                f"substitution{'s' if len(mutations) != 1 else ''}</b>"
                f"<div style='color:#6b7280;font-size:12px'>{escape(convention)}</div>"
                f"<div style='margin-top:4px'>{text}</div></div>"
            )
        else:
            mutation_block = (
                "<div style='margin-top:8px;color:#6b7280'>No amino-acid substitutions "
                "indexed for this node.</div>"
            )

        link = _viewer_link(config, node_id)
        button = ""
        if link and mutations:
            button = (
                f"<div style='margin-top:10px'><a href='{escape(link)}' target='_blank' "
                "style='display:inline-block;background:#2563eb;color:#fff;padding:6px 10px;"
                "border-radius:6px;text-decoration:none;font-size:13px'>"
                "View these residues on the structure</a></div>"
            )

        html = (
            "<div style='font-family:Arial,sans-serif;max-width:460px;line-height:1.3'>"
            f"<div style='font-size:16px;font-weight:700'>{escape(node_id)}</div>"
            f"<table style='font-size:13px;margin-top:6px'>{''.join(details)}</table>"
            f"{mutation_block}{button}</div>"
        ).replace("\t", " ")
        rows.append((node_id, node_id, html))

    context["report"][NAME] = {
        "popups": len(rows),
        "popups_with_mutations": with_mutations,
        "viewer_configured": bool(str(config.get("viewer_url", "") or "").strip()),
        "gene": gene or "all",
    }
    return {"dataset_popup_info.txt": popup_dataset(rows)}
