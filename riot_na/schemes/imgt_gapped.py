"""
Decoder of IMGT gapped C domain strings (``gapped`` column of ``imgt_db/<species>/c_domains.tsv``).

An IMGT gapped C-DOMAIN string has one column per slot of the IMGT unique numbering, a dot where the domain has no
residue: the 95 positions (1-31, 34-45, 77-128; CHS adds 129, 130) and the insertion slots 1.8-1.1 (before 1),
15.1-15.3, 45.1-45.7, 84.1-84.7, 85.7-85.1 (before 85) and 96.1-96.2. Trailing dots are omitted. The slot of a column is
its index in `IMGT_GAPPED_SLOTS`, so a residue's position label is read off its column.
CHS positions 129, 130, ... follow 128.
"""

from dataclasses import dataclass
from typing import Final, Optional

from riot_na.data.scheme_definitions import IMGT_C_DOMAIN_POSITIONS


def _slots() -> tuple[str, ...]:
    slots: list[str] = [f"1.{i}" for i in range(8, 0, -1)]
    for position in IMGT_C_DOMAIN_POSITIONS:
        if position == "85":
            slots.extend(f"85.{i}" for i in range(7, 0, -1))
        slots.append(position)
        if position == "84":
            slots.extend(f"84.{i}" for i in range(1, 8))
        elif position in ("15", "96"):
            slots.extend(f"{position}.{i}" for i in range(1, 4 if position == "15" else 3))
        elif position == "45":
            slots.extend(f"45.{i}" for i in range(1, 8))
    return tuple(slots)


# slots of an IMGT C-DOMAIN in column order. CHS (CH3-CHS, CH4-CHS) continues with 129, 130, ... (up to 148 for the
# secretory / membrane tail of IGHM and IGHA)
IMGT_GAPPED_SLOTS: Final[tuple[str, ...]] = _slots()
MAX_TAIL_POSITION: Final[int] = 160


def gapped_slots(chs: bool = False) -> tuple[str, ...]:
    """Slots of the columns of a gapped string (with the CHS positions 129, 130, ... after 128 if chs)."""
    return IMGT_GAPPED_SLOTS + (tuple(str(i) for i in range(129, MAX_TAIL_POSITION)) if chs else ())


@dataclass(frozen=True)
class GappedDomain:
    """Decoded gapped string: hinge residues in front of the domain (H-CH2 of IGHA, IGHD: not numbered) and the domain."""

    hinge: str
    residues: tuple[tuple[str, str], ...]  # (IMGT position, residue)

    @property
    def mapping(self) -> dict[str, str]:
        """IMGT position -> residue."""
        return dict(self.residues)

    def conserved_cysteines(self) -> bool:
        """Cysteines at the conserved IMGT positions 23 and 104."""
        mapping = self.mapping
        return mapping.get("23") == "C" and mapping.get("104") == "C"


def decode_gapped(gapped: str, label: str) -> Optional[GappedDomain]:
    """
    Decode an IMGT gapped C domain string of the c_domains.tsv record with this label (CH1, CH2, H-CH2, CH3-CHS, ...).

    The residue in column i has the position IMGT_GAPPED_SLOTS[i]. In H-CH2 of IGHA and IGHD residues of the hinge
    precede the domain columns: tried as hinge first and kept if the conserved cysteines (IMGT 23 and 104) are then in
    place. Otherwise the first reading that fits the slots is returned (`conserved_cysteines()` tells whether the
    cysteines are in place: false for partial records and the few alleles that lack one). None if the string does not
    fit the slots.
    """
    slots = gapped_slots(chs="CHS" in label)
    candidates = [("", gapped)]
    if label == "H-CH2" and gapped and gapped[0] != ".":
        hinge = gapped[: gapped.index(".")] if "." in gapped else gapped
        candidates.insert(0, (hinge, gapped[len(hinge) :]))
    fitting = [
        GappedDomain(hinge, tuple((slots[i], r) for i, r in enumerate(columns) if r != "."))
        for hinge, columns in candidates
        if len(columns) <= len(slots)
    ]
    return next((d for d in fitting if d.conserved_cysteines()), fitting[0] if fitting else None)


def numbered_part(decoded: GappedDomain) -> tuple[str, str]:
    """
    Sequence of the residues of a decoded domain on IMGT positions 1-128 (insertions included; the hinge in front of
    the domain and the CHS tail 129+ are left out) and the scheme cigar over the 95 positions of
    IMGT_C_DOMAIN_POSITIONS: M residue on a position, D position without a residue, I residue on an insertion slot
    (1.x, 15.x, 45.x, 84.x, 85.x, 96.x; absent insertion slots are skipped). Same convention as the cigars of
    scheme_mappings/<species>/<c_scheme>/c_scheme_mapping.csv.
    """
    residues = decoded.mapping
    sequence, cigar = [], []
    for slot in IMGT_GAPPED_SLOTS:
        insertion = "." in slot
        if slot in residues:
            sequence.append(residues[slot])
            cigar.append("I" if insertion else "M")
        elif not insertion:
            cigar.append("D")
    return "".join(sequence), "".join(cigar)
