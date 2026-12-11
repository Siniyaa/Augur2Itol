"""Mapping mutated residues onto a deposited structure, and checking the map.

A phylogeny numbers residues in the coordinate system of the reference coding
sequence; a PDB entry numbers them in whatever system its authors chose. The
two rarely coincide, so a constant ``offset`` is applied::

    structure_residue = sequence_position + offset

An offset is only as good as the evidence for it. Two independent checks are
provided. The weaker one asks how many positions land on a residue that is
present in the model at all. The stronger one asks whether the amino acid
observed at that residue is the one the mutation says should be there: a
substitution written ``S145N`` asserts serine at 145 in the reference, so a
structure of the right protein, correctly offset, should show serine. Identity
agreement near chance is the signature of a wrong structure or a wrong offset,
and is the check whose absence allowed an unrelated protein to be used as a
default in an earlier version of this software.
"""

from __future__ import annotations

import difflib
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
    "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
    "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V", "SEC": "U", "PYL": "O", "MSE": "M",
}


@dataclass
class Structure:
    """Residues actually observed in a PDB-format coordinate file."""

    path: Optional[Path] = None
    chains: Dict[str, Dict[int, str]] = field(default_factory=dict)

    @property
    def chain_ids(self) -> List[str]:
        return sorted(self.chains)

    def residues(self, chains: Optional[Sequence[str]] = None) -> Dict[int, str]:
        """Residue number to one-letter code, merged over the chosen chains."""
        merged: Dict[int, str] = {}
        for chain_id in (chains or self.chain_ids):
            for number, code in self.chains.get(chain_id, {}).items():
                merged.setdefault(number, code)
        return merged

    def sequence(self, chain: str) -> Tuple[str, List[int]]:
        """Observed sequence of one chain, with the residue number of each position."""
        residues = self.chains.get(chain, {})
        numbers = sorted(residues)
        return "".join(residues[n] for n in numbers), numbers

    def span(self, chain: str) -> Tuple[int, int]:
        numbers = sorted(self.chains.get(chain, {}))
        return (numbers[0], numbers[-1]) if numbers else (0, 0)


def read_structure(path) -> Structure:
    """Read a PDB-format file, keeping the first conformer of each residue."""
    path = Path(path)
    chains: Dict[str, Dict[int, str]] = {}
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if not (line.startswith("ATOM") or line.startswith("HETATM")):
                continue
            resname = line[17:20].strip().upper()
            code = THREE_TO_ONE.get(resname)
            if code is None:
                continue
            chain_id = line[21].strip() or "_"
            try:
                number = int(line[22:26])
            except ValueError:
                continue
            chains.setdefault(chain_id, {}).setdefault(number, code)
    return Structure(path=path, chains=chains)


def offset_from_sequence(reference: str, structure: Structure, chain: str) -> Optional[int]:
    """Offset implied by aligning the chain's observed sequence to ``reference``.

    The longest exactly matching block fixes the correspondence, which is
    adequate when the structure is of the same protein; it returns ``None`` when
    no block of at least ten residues matches, rather than guessing.
    """
    observed, numbers = structure.sequence(chain)
    if not observed or not reference:
        return None
    matcher = difflib.SequenceMatcher(None, reference, observed, autojunk=False)
    block = matcher.find_longest_match(0, len(reference), 0, len(observed))
    if block.size < 10:
        return None
    reference_position = block.a + 1          # 1-based position in the reference
    structure_residue = numbers[block.b]      # residue number in the model
    return structure_residue - reference_position


@dataclass
class MappingReport:
    offset: int
    chains: List[str]
    positions_total: int = 0
    positions_in_model: int = 0
    positions_outside_model: List[int] = field(default_factory=list)
    identity_checked: int = 0
    identity_agree: int = 0
    disagreements: List[dict] = field(default_factory=list)

    @property
    def coverage(self) -> float:
        return self.positions_in_model / self.positions_total if self.positions_total else 0.0

    @property
    def identity_agreement(self) -> float:
        return self.identity_agree / self.identity_checked if self.identity_checked else 0.0

    def verdict(self, threshold: float = 0.9) -> str:
        if self.identity_checked == 0:
            return "unverified: no mutation carried a reference amino acid to check"
        if self.identity_agreement >= threshold:
            return "consistent: reference residues match the model"
        if self.identity_agreement >= 0.5:
            return "doubtful: fewer than {:.0%} of reference residues match".format(threshold)
        return "inconsistent: the structure or the offset is wrong"

    def as_dict(self) -> dict:
        return {
            "offset": self.offset,
            "chains": self.chains,
            "positions_total": self.positions_total,
            "positions_in_model": self.positions_in_model,
            "coverage": round(self.coverage, 4),
            "positions_outside_model": self.positions_outside_model,
            "identity_checked": self.identity_checked,
            "identity_agree": self.identity_agree,
            "identity_agreement": round(self.identity_agreement, 4),
            "disagreements": self.disagreements[:50],
            "verdict": self.verdict(),
        }


def validate_mapping(
    mutations: Iterable[str],
    structure: Structure,
    offset: int = 0,
    chains: Optional[Sequence[str]] = None,
) -> MappingReport:
    """Check an offset against every supplied mutation.

    ``mutations`` are strings such as ``S145N`` or ``ENV:S139N``; the leading
    amino acid, where present, is the reference residue to verify.
    """
    from .mutations import MUTATION_RE

    residues = structure.residues(chains)
    report = MappingReport(offset=offset, chains=list(chains or structure.chain_ids))
    seen: Dict[int, str] = {}
    for raw in mutations:
        text = str(raw).split(":")[-1].strip()
        match = MUTATION_RE.match(text)
        if not match:
            continue
        position = int(match.group("pos"))
        reference_aa = match.group("from")
        if position not in seen:
            seen[position] = reference_aa
        elif reference_aa and not seen[position]:
            seen[position] = reference_aa

    for position, reference_aa in sorted(seen.items()):
        report.positions_total += 1
        target = position + offset
        observed = residues.get(target)
        if observed is None:
            report.positions_outside_model.append(position)
            continue
        report.positions_in_model += 1
        if reference_aa and reference_aa in THREE_TO_ONE.values():
            report.identity_checked += 1
            if observed == reference_aa:
                report.identity_agree += 1
            else:
                report.disagreements.append(
                    {"position": position, "residue": target,
                     "expected": reference_aa, "observed": observed}
                )
    return report


def scan_offsets(
    mutations: Sequence[str],
    structure: Structure,
    candidates: Iterable[int],
    chains: Optional[Sequence[str]] = None,
) -> List[MappingReport]:
    """Rank candidate offsets by identity agreement, then by coverage.

    Maximising agreement is evidence, not proof: an offset chosen this way must
    still be reconciled with the numbering convention stated by the structure's
    depositors.
    """
    reports = [validate_mapping(mutations, structure, offset, chains) for offset in candidates]
    reports.sort(key=lambda r: (r.identity_agreement, r.coverage), reverse=True)
    return reports
