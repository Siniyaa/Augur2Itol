"""A small synthetic dataset, so the tests need no study data."""

from __future__ import annotations

import json
from pathlib import Path


def tiny_auspice() -> dict:
    """Six tips, two countries, one introduction, mutations in gene ``E``."""
    def node(name, div, date, country, region, muts=None, children=None, confidence=None):
        attrs = {
            "div": div,
            "num_date": {"value": date},
            "country": {"value": country},
            "region": {"value": region},
        }
        if confidence is not None:
            attrs["country"]["confidence"] = confidence
        entry = {"name": name, "node_attrs": attrs}
        if muts:
            entry["branch_attrs"] = {"mutations": {"E": list(muts)}}
        if children:
            entry["children"] = children
        return entry

    return {
        "version": "v2",
        "meta": {"updated": "2026-01-01", "genome_annotations": {"nuc": {}, "E": {}}},
        "tree": node(
            "ROOT", 0.0, 2020.0, "Elsewhere", "Region B",
            children=[
                node("TIP_A", 0.001, 2020.5, "Elsewhere", "Region B", muts=["A10T"]),
                node(
                    "NODE_1", 0.002, 2020.6, "Focalia", "Region A", muts=["S20N"],
                    confidence={"Focalia": 0.95, "Elsewhere": 0.05},
                    children=[
                        node("TIP_B", 0.004, 2021.0, "Focalia", "Region A", muts=["D30E"],
                             confidence={"Focalia": 0.99}),
                        node("TIP C (odd:name)", 0.005, 2021.2, "Focalia", "Region A",
                             confidence={"Focalia": 0.99}),
                        node(
                            "NODE_2", 0.003, 2020.9, "Elsewhere", "Region B",
                            children=[
                                node("TIP_D", 0.006, 2021.5, "Elsewhere", "Region B", muts=["K40R"]),
                                node("TIP_E", 0.007, 2021.6, "Focalia", "Region A",
                                     muts=["Y50F"], confidence={"Focalia": 0.60}),
                            ],
                        ),
                    ],
                ),
            ],
        ),
    }


def write_tiny(directory) -> Path:
    path = Path(directory) / "tiny.json"
    path.write_text(json.dumps(tiny_auspice()), encoding="utf-8")
    return path


#: Two residues of a made-up chain, enough to exercise the structure reader.
MINI_PDB = """\
ATOM      1  N   SER A  20      11.104  13.207  10.000  1.00 20.00           N
ATOM      2  CA  SER A  20      12.560  13.300  10.100  1.00 20.00           C
ATOM      3  N   ASP A  30      14.104  15.207  11.000  1.00 20.00           N
ATOM      4  CA  ASP A  30      15.560  15.300  11.100  1.00 20.00           C
ATOM      5  N   ALA A  10      16.104  17.207  12.000  1.00 20.00           N
ATOM      6  CA  ALA A  10      17.560  17.300  12.100  1.00 20.00           C
END
"""


def write_mini_pdb(directory) -> Path:
    path = Path(directory) / "mini.pdb"
    path.write_text(MINI_PDB, encoding="utf-8")
    return path


#: Two proteins in one file, each numbered from 1, as a virion structure is.
#: Chain A is the gene of interest; chain B is a different protein that reuses
#: the same residue numbers, which is what a single shared offset cannot handle.
TWO_CHAIN_SEQUENCES = {"A": "MKVLATSGDE", "B": "WWWWWWWWWW"}


def write_two_chain_pdb(directory) -> Path:
    lines = []
    serial = 0
    for chain_id, sequence in sorted(TWO_CHAIN_SEQUENCES.items()):
        for number, code in enumerate(sequence, start=1):
            three = {v: k for k, v in {
                "ALA": "A", "ASP": "D", "GLU": "E", "GLY": "G", "LEU": "L",
                "LYS": "K", "MET": "M", "SER": "S", "THR": "T", "TRP": "W",
                "VAL": "V",
            }.items()}[code]
            serial += 1
            lines.append(
                f"ATOM  {serial:5d}  CA  {three} {chain_id}{number:4d}"
                f"      0.000   0.000   0.000  1.00  0.00           C"
            )
    lines.append("END")
    path = Path(directory) / "two_chain.pdb"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path
