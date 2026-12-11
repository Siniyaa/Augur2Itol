"""The per-node mutation index.

Auspice records amino-acid substitutions on the branch *leading to* a node. For
structural interpretation the useful quantity is usually the set of
substitutions separating a node from the root, which is the union along the
path; branch-only indexing leaves most tips empty. Both are produced here, and
the index records which convention was used so that a figure can state it.
"""

from __future__ import annotations

import re
from typing import Dict, Iterable, List, Optional, Sequence

from .auspice import AuspiceDataset, is_leaf, node_name

#: ``S145N`` and ``145N``; ``*`` denotes a stop codon in Auspice output.
MUTATION_RE = re.compile(r"^(?P<from>[A-Z*-]?)(?P<pos>\d+)(?P<to>[A-Z*-]?)$")


def parse_position(mutation: str) -> Optional[int]:
    match = MUTATION_RE.match(str(mutation).strip())
    return int(match.group("pos")) if match else None


def build_index(
    dataset: AuspiceDataset,
    genes: Optional[Sequence[str]] = None,
    cumulative: bool = True,
) -> Dict[str, dict]:
    """Map node name to its mutations, positions and the convention used.

    ``genes`` defaults to every gene with amino-acid mutations, excluding the
    nucleotide pseudo-gene ``nuc``.
    """
    if genes is None:
        genes = [g for g in dataset.genes() if g != "nuc"]
    genes = list(genes)

    index: Dict[str, dict] = {}
    root = dataset.tree

    def branch_mutations(node: dict) -> Dict[str, List[str]]:
        muts = ((node.get("branch_attrs") or {}).get("mutations") or {})
        return {g: list(muts.get(g) or []) for g in genes}

    stack = [(root, {g: [] for g in genes})]
    while stack:
        node, inherited = stack.pop()
        own = branch_mutations(node)
        if cumulative:
            current = {g: inherited[g] + own[g] for g in genes}
        else:
            current = own
        name = node_name(node)
        if name:
            flat: List[str] = []
            positions: Dict[str, List[int]] = {}
            for gene in genes:
                for mutation in current[gene]:
                    flat.append(f"{gene}:{mutation}")
                    pos = parse_position(mutation)
                    if pos is not None:
                        positions.setdefault(gene, []).append(pos)
            index[name] = {
                "mutations": flat,
                "by_gene": {g: list(current[g]) for g in genes if current[g]},
                "residue_positions": {g: sorted(set(p)) for g, p in positions.items()},
                "is_tip": is_leaf(node),
                "convention": "cumulative-from-root" if cumulative else "branch-only",
            }
        for child in node.get("children") or []:
            stack.append((child, {g: list(current[g]) for g in genes}))
    return index


def flatten_positions(record: dict, gene: Optional[str] = None) -> List[int]:
    positions = record.get("residue_positions") or {}
    if gene:
        return list(positions.get(gene) or [])
    out: List[int] = []
    for value in positions.values():
        out.extend(value)
    return sorted(set(out))


def summarise(index: Dict[str, dict], gene: Optional[str] = None) -> dict:
    """Counts used in the quality-control report and the manuscript."""
    tips = [r for r in index.values() if r["is_tip"]]
    internals = [r for r in index.values() if not r["is_tip"]]
    def with_mutations(records: Iterable[dict]) -> int:
        return sum(1 for r in records if flatten_positions(r, gene))
    all_positions = sorted({p for r in index.values() for p in flatten_positions(r, gene)})
    return {
        "nodes": len(index),
        "tips": len(tips),
        "internal_nodes": len(internals),
        "tips_with_mutations": with_mutations(tips),
        "internal_with_mutations": with_mutations(internals),
        "distinct_positions": len(all_positions),
        "position_range": [all_positions[0], all_positions[-1]] if all_positions else [],
        "gene": gene or "all",
    }
