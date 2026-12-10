"""
CDR segments: scheme regions where residue labels depend on the loop length.

A segment of n scheme positions holding L residues is laid out by the scheme rule: for L <= n some positions are
deleted, for L > n all positions are present and L - n residues are inserted after the indel position. The rule is
taken from riot's smoothing (riot_na/schemes/smooth_alignment.py), so the layouts here are exactly what
smooth_cdr_junctions produces, checked against the scheme definitions in docs/scheme_rules.md.
"""

from dataclasses import dataclass
from functools import cache

from riot_na.data.model import AlignmentString, ChainType, Scheme
from riot_na.data.scheme_definitions import get_indels_positions
from riot_na.data.scheme_regions import get_cdr_ranges
from riot_na.schemes.smooth_alignment import (
    reorder_buffer_imgt,
    reorder_buffer_other_schemes,
)

# (scheme position, insertion index): insertion 0 is the position itself, k > 0 the k-th residue inserted after it
Coord = tuple[int, int]


@dataclass(frozen=True)
class SegmentDef:
    name: str
    start: int  # first scheme position (1-based, inclusive)
    end: int  # last scheme position (inclusive)
    indel: int  # scheme position the insertions follow / deletions are placed around
    scheme: Scheme

    @property
    def n(self) -> int:
        return self.end - self.start + 1

    @property
    def relative_indel(self) -> int:
        return self.indel - self.start + 1

    def contains(self, position: int) -> bool:
        return self.start <= position <= self.end


# union of the Kabat and Chothia CDR definitions (bioinf.org.uk), per chain
UNION_RANGES = {
    ChainType.HEAVY: ((26, 35), (50, 65), (95, 102)),
    ChainType.LIGHT: ((24, 34), (50, 56), (89, 97)),
}


@cache
def segment_defs(scheme: Scheme, chain_type: ChainType, ranges_kind: str = "riot") -> tuple[SegmentDef, ...]:
    ranges = get_cdr_ranges(scheme, chain_type)
    if ranges_kind == "union" and scheme != Scheme.IMGT:
        ranges = list(UNION_RANGES[chain_type])
    indels = get_indels_positions(scheme, chain_type)
    return tuple(
        SegmentDef(name=f"cdr{i + 1}", start=start, end=end, indel=indel, scheme=scheme)
        for i, ((start, end), indel) in enumerate(zip(ranges, indels))
    )


@cache
def canonical_ops(segment: SegmentDef, length: int) -> AlignmentString:
    """Scheme-space ops (M/D/I) of a segment holding `length` residues, as laid out by the scheme rule."""
    if length <= segment.n:
        buffer = AlignmentString("M" * length + "D" * (segment.n - length))
    else:
        buffer = AlignmentString("M" * segment.n + "I" * (length - segment.n))
    reorder = reorder_buffer_imgt if segment.scheme == Scheme.IMGT else reorder_buffer_other_schemes
    ops = reorder(buffer, segment.relative_indel)
    assert ops.count("M") + ops.count("I") == length
    assert ops.count("M") + ops.count("D") == segment.n
    return ops


def ops_to_coords(ops: str, first_position: int) -> list[Coord]:
    """Coordinates of the residues of scheme-space ops starting at first_position."""
    coords: list[Coord] = []
    position = first_position - 1
    insertion = 0
    for op in ops:
        if op in "MD":
            position += 1
            insertion = 0
            if op == "M":
                coords.append((position, 0))
        else:
            insertion += 1
            coords.append((position, insertion))
    return coords


@cache
def canonical_coords(segment: SegmentDef, length: int) -> tuple[Coord, ...]:
    return tuple(ops_to_coords(canonical_ops(segment, length), segment.start))
