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
from typing import Dict, Iterable, List, Mapping, Optional, Sequence, Tuple, Union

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


def identity_to_reference(
    reference: str,
    structure: Structure,
    offsets: Mapping[str, int],
) -> Dict[str, Dict[str, float]]:
    """How far each chain's modelled sequence has diverged from the reference.

    The agreement reported by :func:`validate_mapping` is taken over substituted
    positions alone, which says that the chain is of the right protein but
    little about how close it is to the sequences analysed. Comparing every
    modelled residue answers that: a chain of the same protein from a distant
    strain shows a lower identity here while still passing the offset check.
    Residues modelled outside the reference, such as an expression tag, are not
    counted.
    """
    summary: Dict[str, Dict[str, float]] = {}
    for chain_id, offset in sorted(offsets.items()):
        same = compared = 0
        for number, code in sorted(structure.chains.get(chain_id, {}).items()):
            position = number - offset
            if 1 <= position <= len(reference):
                compared += 1
                same += code == reference[position - 1]
        summary[chain_id] = {
            "matching": same,
            "compared": compared,
            "identity": round(same / compared, 4) if compared else 0.0,
        }
    return summary


def parse_offset(text: Union[int, str]) -> Union[int, Dict[str, int]]:
    """Read an offset written as ``12`` or per chain as ``A=0,B=12``."""
    if isinstance(text, int):
        return text
    text = str(text).strip()
    if "=" not in text:
        try:
            return int(text)
        except ValueError:
            raise ValueError(f"offset {text!r} is neither an integer nor CHAIN=OFFSET pairs")
    per_chain: Dict[str, int] = {}
    for part in text.split(","):
        chain_id, _, value = part.partition("=")
        chain_id = chain_id.strip()
        if not chain_id or not value.strip():
            raise ValueError(f"offset {part!r} should be written CHAIN=OFFSET")
        try:
            per_chain[chain_id] = int(value)
        except ValueError:
            raise ValueError(f"offset {value.strip()!r} for chain {chain_id} is not an integer")
    return per_chain


def offsets_by_chain(
    reference: str,
    structure: Structure,
    chains: Optional[Sequence[str]] = None,
) -> Dict[str, int]:
    """Offset of every chain whose observed sequence aligns to ``reference``.

    Each chain is aligned on its own, so a structure whose chains are numbered
    independently of one another needs no single offset to hold across all of
    them. A chain that does not align is left out rather than given a guessed
    offset, so a structure containing more than one protein yields only the
    chains of the protein that ``reference`` describes; mapping that reference
    onto those chains therefore cannot read a residue off a different protein
    that happens to carry the same residue number.
    """
    derived: Dict[str, int] = {}
    for chain_id in (chains or structure.chain_ids):
        offset = offset_from_sequence(reference, structure, chain_id)
        if offset is not None:
            derived[chain_id] = offset
    return derived


@dataclass
class MappingReport:
    offset: Optional[int]
    chains: List[str]
    offsets: Optional[Dict[str, int]] = None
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
        payload = {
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
        if self.offsets is not None:
            payload["offsets"] = dict(sorted(self.offsets.items()))
        return payload


def validate_mapping(
    mutations: Iterable[str],
    structure: Structure,
    offset: Union[int, Mapping[str, int]] = 0,
    chains: Optional[Sequence[str]] = None,
) -> MappingReport:
    """Check an offset against every supplied mutation.

    ``mutations`` are strings such as ``S145N`` or ``ENV:S139N``; the leading
    amino acid, where present, is the reference residue to verify.

    ``offset`` is either one integer applied to every chosen chain, in which
    case the chains are merged into a single residue table, or a mapping of
    chain to offset, in which case each chain is read under its own offset and
    only the named chains are consulted. A position is counted as present when
    at least one of those chains carries it, and as agreeing when every chain
    that carries it shows the reference residue, so a chain set that mixes two
    proteins is reported as disagreement rather than silently resolved.
    """
    from .mutations import MUTATION_RE

    per_chain: Optional[Dict[str, int]] = None
    if isinstance(offset, Mapping):
        per_chain = {c: int(o) for c, o in offset.items() if c in structure.chains}
        if chains is not None:
            keep = set(chains)
            per_chain = {c: o for c, o in per_chain.items() if c in keep}
        values = set(per_chain.values())
        report = MappingReport(
            offset=values.pop() if len(values) == 1 else None,
            chains=sorted(per_chain),
            offsets=dict(sorted(per_chain.items())),
        )
        residues: Dict[int, str] = {}
    else:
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
        if per_chain is None:
            target = position + offset
            code = residues.get(target)
            found = {} if code is None else {"": code}
        else:
            target, found = _observed(structure, position, per_chain)
        if not found:
            report.positions_outside_model.append(position)
            continue
        report.positions_in_model += 1
        if reference_aa and reference_aa in THREE_TO_ONE.values():
            report.identity_checked += 1
            codes = set(found.values())
            if codes == {reference_aa}:
                report.identity_agree += 1
            else:
                entry = {"position": position, "residue": target,
                         "expected": reference_aa, "observed": "/".join(sorted(codes))}
                if per_chain is not None and len(codes) > 1:
                    entry["by_chain"] = dict(sorted(found.items()))
                report.disagreements.append(entry)
    return report


def _observed(
    structure: Structure,
    position: int,
    per_chain: Mapping[str, int],
) -> Tuple[Optional[int], Dict[str, str]]:
    """Residue number and the code each chain shows, under that chain's offset."""
    found: Dict[str, str] = {}
    number: Optional[int] = None
    for chain_id in sorted(per_chain):
        target = position + per_chain[chain_id]
        code = structure.chains.get(chain_id, {}).get(target)
        if code is not None:
            found[chain_id] = code
            if number is None:
                number = target
    return number, found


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
