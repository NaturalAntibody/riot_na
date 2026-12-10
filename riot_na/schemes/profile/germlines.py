"""
Germlines projected onto scheme coordinates.

Germlines are stored ungapped (gene_db/aa_genes) with a per-scheme cigar over the scheme positions
(scheme_mappings/<organism>/<scheme>/scheme_mapping.csv): M = residue on a position, D = missing position,
I = residue inserted after the previous position. V mappings start at position 1, J mappings are right-anchored
on the last scheme position (see riot_na.schemes.scheme_alignment._get_j_gene_start_on_scheme).
"""

import csv
from dataclasses import dataclass
from functools import cache
from pathlib import Path
from typing import Literal, Optional

from riot_na.common.fasta import parse_fasta
from riot_na.config import GENE_DB_DIR
from riot_na.data.model import ChainType, Locus, Organism, Scheme
from riot_na.data.scheme_definitions import get_legal_positions
from riot_na.schemes.profile.segments import Coord, SegmentDef, segment_defs

GeneKind = Literal["V", "J"]


@dataclass(frozen=True)
class Germline:
    gene_id: str
    kind: GeneKind
    locus: Locus
    seq: str
    cigar: str
    first_position: int  # scheme position of the first M/D op
    last_position: int  # scheme position of the last M/D op
    residues: tuple[tuple[Coord, str], ...]  # residue coordinates in sequence order

    def covers(self, position: int) -> bool:
        return self.first_position <= position <= self.last_position


def project(seq: str, cigar: str, first_position: int) -> tuple[tuple[Coord, str], ...]:
    assert len(seq) == cigar.count("M") + cigar.count("I"), "germline length does not match its scheme cigar"
    residues: list[tuple[Coord, str]] = []
    position, insertion, i = first_position - 1, 0, 0
    for op in cigar:
        if op in "MD":
            position += 1
            insertion = 0
            if op == "M":
                residues.append(((position, 0), seq[i]))
                i += 1
        elif op == "I":
            insertion += 1
            residues.append(((position, insertion), seq[i]))
            i += 1
        else:
            raise ValueError(f"unknown scheme cigar op {op}")
    return tuple(residues)


def _read_fasta(path: Path, kind: GeneKind, sequences: dict[str, tuple[GeneKind, Locus, str]]) -> None:
    for record in parse_fasta(path):
        gene_id, locus, *_ = record.description.split()
        sequences[gene_id] = (kind, Locus(locus.lower()), record.seq)


@cache
def load_germlines(organism: Organism, scheme: Scheme, db_dir: Path = GENE_DB_DIR) -> tuple[Germline, ...]:
    gene_db = db_dir / "gene_db" / "aa_genes"
    sequences: dict[str, tuple[GeneKind, Locus, str]] = {}
    _read_fasta(gene_db / "v_genes" / f"{organism.value}.fasta", "V", sequences)
    for path in sorted((gene_db / "j_genes" / organism.value).glob("*.fasta")):
        _read_fasta(path, "J", sequences)

    germlines: list[Germline] = []
    mapping_path = db_dir / "scheme_mappings" / organism.value / scheme.value / "scheme_mapping.csv"
    with mapping_path.open() as handle:
        for row in csv.DictReader(handle):
            gene_id, cigar = row["gene_id"], row["scheme_cigar"]
            if gene_id not in sequences:
                continue
            kind, locus, seq = sequences[gene_id]
            span = cigar.count("M") + cigar.count("D")
            if kind == "V":
                first_position = 1
            else:
                first_position = get_legal_positions(ChainType.from_locus(locus), scheme) - span + 1
            germlines.append(
                Germline(
                    gene_id=gene_id,
                    kind=kind,
                    locus=locus,
                    seq=seq,
                    cigar=cigar,
                    first_position=first_position,
                    last_position=first_position + span - 1,
                    residues=project(seq, cigar, first_position),
                )
            )
    return tuple(germlines)


def germlines_for(
    organism: Organism, locus: Locus, scheme: Scheme, kind: Optional[GeneKind] = None
) -> tuple[Germline, ...]:
    return tuple(g for g in load_germlines(organism, scheme) if g.locus == locus and (kind is None or g.kind == kind))


def segment_of(coord: Coord, segments: tuple[SegmentDef, ...]) -> Optional[SegmentDef]:
    """Segment a residue coordinate belongs to: its positions and the insertions after positions start-1..end, the
    same residues riot's smooth_cdr_junctions buffers for a CDR (e.g. Kabat H35A/B, J residues inserted after L97)."""
    position, insertion = coord
    for segment in segments:
        if segment.contains(position) or (insertion and position == segment.start - 1):
            return segment
    return None


def segment_residues(germline: Germline, segment: SegmentDef) -> str:
    segments = (segment,)
    return "".join(residue for coord, residue in germline.residues if segment_of(coord, segments) is segment)


def framework_slots(germlines: tuple[Germline, ...], segments: tuple[SegmentDef, ...]) -> dict[int, int]:
    """Framework insertion slots seen in germlines: position -> max number of residues inserted after it."""
    slots: dict[int, int] = {}
    for germline in germlines:
        for (position, insertion), _ in germline.residues:
            if insertion and segment_of((position, insertion), segments) is None:
                slots[position] = max(slots.get(position, 0), insertion)
    return slots


def chain_segments(locus: Locus, scheme: Scheme, ranges_kind: str = "riot") -> tuple[SegmentDef, ...]:
    return segment_defs(scheme, ChainType.from_locus(locus), ranges_kind)
