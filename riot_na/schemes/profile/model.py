"""
Profile HMM of a variable domain in a numbering scheme (docs/implementation_details.md, "Model structure").

The model is a DAG of states (plus self-loops on insert states), built left to right:

    N-flank -> B -> framework columns / CDR segments ... -> E -> C-flank       (glocal)
    B0 (query start only) -> any framework match state                        (truncated start)
    any framework match state -> E0 (query end only)                          (truncated end)

- Framework column (scheme position or a framework insertion slot seen in germlines, e.g. Kabat 82A): Plan7 match,
  delete and insert states.
- CDR segment: one linear chain of match states per loop length L, labelled by the scheme rule for that length, plus a
  branch with an unbounded insert state for loops longer than the longest chain. Every path through a segment is a
  scheme-legal layout of the loop.

Every state and edge carries the scheme-space ops (M/D/I/N) it contributes, so a Viterbi path converts directly into
the alignment string riot uses (riot_na.schemes.scheme_alignment.produce_numbering).
"""

# pylint: disable=too-many-instance-attributes,too-many-locals
from dataclasses import dataclass, field
from functools import cache
from math import log
from typing import Literal, Optional, Union

import numpy as np

from riot_na.data.model import ChainType, Locus, Organism, Scheme
from riot_na.data.scheme_definitions import get_legal_positions
from riot_na.schemes.profile.estimation import (
    ALPHABET,
    BACKGROUND,
    emission_probabilities,
    henikoff_weights,
    log_odds,
    residue_counts,
)
from riot_na.schemes.profile.germlines import (
    Germline,
    chain_segments,
    framework_slots,
    germlines_for,
    segment_of,
)
from riot_na.schemes.profile.params import DEFAULT_PARAMS, ProfileParams
from riot_na.schemes.profile.segments import (
    Coord,
    SegmentDef,
    canonical_coords,
    canonical_ops,
)

NEG_INF = float("-inf")
StateKind = Literal["M", "I", "D", "S", "B", "B0", "E", "E0"]
EMITTING_KINDS = ("M", "I")


@dataclass
class State:
    name: str
    kind: StateKind
    ops: str = ""
    # log-odds emission scores over ALPHABET (M states); I states emit background (log-odds 0)
    emission: Optional[np.ndarray] = None
    # log probability of the self transition (I states only)
    self_loop: float = NEG_INF
    # incoming edges: (predecessor index, log probability, ops emitted on the edge)
    preds: list[tuple[int, float, str]] = field(default_factory=list)
    coord: Optional[Coord] = None


@dataclass
class ProfileModel:
    organism: Organism
    locus: Locus
    scheme: Scheme
    params: ProfileParams
    states: list[State]
    begin: int
    begin_truncated: int
    end: int
    end_truncated: int
    n_positions: int

    def emission_matrix(self) -> np.ndarray:
        """States x (alphabet + unknown residue) log-odds scores."""
        matrix = np.zeros((len(self.states), len(ALPHABET) + 1))
        for i, state in enumerate(self.states):
            if state.emission is not None:
                matrix[i, : len(ALPHABET)] = state.emission
        return matrix


@dataclass(frozen=True)
class ColumnNode:
    coord: Coord

    @property
    def is_slot(self) -> bool:
        return self.coord[1] > 0


@dataclass(frozen=True)
class SegmentNode:
    segment: SegmentDef


Node = Union[ColumnNode, SegmentNode]


def layout(
    locus: Locus, scheme: Scheme, germlines: tuple[Germline, ...], segments: tuple[SegmentDef, ...]
) -> list[Node]:
    n_positions = get_legal_positions(ChainType.from_locus(locus), scheme)
    slots = framework_slots(germlines, segments)
    nodes: list[Node] = []
    for position in range(1, n_positions + 1):
        segment = next((s for s in segments if s.contains(position)), None)
        if segment:
            if position == segment.start:
                nodes.append(SegmentNode(segment))
            continue
        nodes.append(ColumnNode((position, 0)))
        nodes.extend(ColumnNode((position, k)) for k in range(1, slots.get(position, 0) + 1))
    return nodes


# ---------------------------------------------------------------------------------------------------------------------
# germline data


@dataclass
class GermlineData:
    germline: Germline
    weight: float
    framework: dict[Coord, str]  # residues on framework columns
    segments: dict[str, str]  # segment name -> residues in the segment (in sequence order)

    def column(self, coord: Coord) -> Optional[str]:
        """Residue on a framework column, '-' for a gap, None if the germline does not cover the column."""
        if not self.germline.covers(coord[0]):
            return None
        return self.framework.get(coord, "-")


def _loop_offset(j: int, length: int) -> tuple[str, int]:
    """Offset of the j-th loop residue from the nearer loop end."""
    return ("left", j) if j < (length + 1) // 2 else ("right", length - 1 - j)


def is_cdr3(segment: SegmentDef) -> bool:
    return segment.name == "cdr3"


def _segment_complete(germline: Germline, segment: SegmentDef) -> bool:
    """CDR1/CDR2 fully encoded by the germline. CDR3 is never germline-complete (V tail + N/D/P + J head)."""
    return not is_cdr3(segment) and germline.covers(segment.start - 1) and germline.covers(segment.end + 1)


def _henikoff_rows(data: list[GermlineData], segments: tuple[SegmentDef, ...]) -> list[dict]:
    rows = []
    for d in data:
        row: dict = dict(d.framework)
        for segment in segments:
            residues = d.segments.get(segment.name, "")
            if _segment_complete(d.germline, segment):
                row.update(zip(canonical_coords(segment, len(residues)), residues))
            elif d.germline.kind == "V":
                row.update(((segment.name, "v", j), r) for j, r in enumerate(residues))
            else:
                row.update(((segment.name, "j", j), r) for j, r in enumerate(reversed(residues)))
        rows.append(row)
    return rows


def germline_data(
    organism: Organism, locus: Locus, scheme: Scheme, params: ProfileParams
) -> tuple[list[GermlineData], tuple[SegmentDef, ...]]:
    segments = chain_segments(locus, scheme, params.segment_ranges)
    data: list[GermlineData] = []
    for germline in germlines_for(organism, locus, scheme):
        framework: dict[Coord, str] = {}
        segment_residues: dict[str, str] = {}
        for coord, residue in germline.residues:
            segment = segment_of(coord, segments)
            if segment is None:
                framework[coord] = residue
            else:
                segment_residues[segment.name] = segment_residues.get(segment.name, "") + residue
        data.append(GermlineData(germline, 0.0, framework, segment_residues))

    # V and J blocks are weighted independently (docs/implementation_details.md, C1)
    for kind in ("V", "J"):
        block = [d for d in data if d.germline.kind == kind]
        weights = henikoff_weights(_henikoff_rows(block, segments), params.weight_scaling)
        for d, weight in zip(block, weights):
            d.weight = float(weight)
    return data, segments


# ---------------------------------------------------------------------------------------------------------------------
# model building


def _normalize_log(values: dict[str, float]) -> dict[str, float]:
    total = sum(values.values())
    return {key: log(value / total) if value > 0 else NEG_INF for key, value in values.items()}


class _Builder:
    def __init__(self, organism: Organism, locus: Locus, scheme: Scheme, params: ProfileParams):
        self.organism, self.locus, self.scheme, self.params = organism, locus, scheme, params
        self.data, self.segments = germline_data(organism, locus, scheme, params)
        self.nodes = layout(locus, scheme, tuple(d.germline for d in self.data), self.segments)
        self.n_positions = get_legal_positions(ChainType.from_locus(locus), scheme)
        self.states: list[State] = []
        # states of truncated CDR chains, exiting to the truncated end E0
        self._truncated_exits: list[int] = []

    def _md_scale(self, coord: Coord) -> float:
        """Factor on the deletion prior of a framework column no germline has a deletion on."""
        scale = self.params.prior_md_unseen_scale
        width = self.params.boundary_width
        position = coord[0]
        if any(
            seg.start - width <= position < seg.start or seg.end < position <= seg.end + width for seg in self.segments
        ):
            scale = min(scale, self.params.boundary_md_scale)
        return scale

    def _mi_scale(self, coord: Coord) -> float:
        """Factor on the insertion prior of the insert state after a framework column."""
        scale = self.params.prior_mi_scale
        width = self.params.boundary_width
        position = coord[0]
        if any(
            seg.start - width <= position < seg.start or seg.end < position <= seg.end + width for seg in self.segments
        ):
            scale = min(scale, self.params.boundary_mi_scale)
        if any(position == seg.end + 1 for seg in self.segments):
            scale *= self.params.cdr_exit_mi_scale
        return scale

    def add(self, state: State) -> int:
        self.states.append(state)
        return len(self.states) - 1

    def edge(self, target: int, source: int, logp: float, ops: str = "") -> None:
        if logp > NEG_INF:
            self.states[target].preds.append((source, logp, ops))

    # --- framework columns

    def column_emission(self, coord: Coord) -> np.ndarray:
        counts = residue_counts([(d.framework[coord], d.weight) for d in self.data if coord in d.framework])
        present, gap = self.column_presence(coord)
        coverage = present / (present + gap) if present + gap else 0.0
        strength = None
        if self.params.anchor_emission_strength > 0 and counts.sum() > 0:
            top = int(counts.argmax())
            if ALPHABET[top] in "CW" and counts[top] / counts.sum() >= 0.99:
                strength = self.params.anchor_emission_strength
        return log_odds(emission_probabilities(counts, self.params, coverage, strength))

    def column_presence(self, coord: Coord) -> tuple[float, float]:
        """Weighted counts of germlines covering the column with a residue / with a gap."""
        present = gap = 0.0
        for d in self.data:
            residue = d.column(coord)
            if residue is None:
                continue
            if residue == "-":
                gap += d.weight
            else:
                present += d.weight
        return present, gap

    def column_transitions(self, a: Coord, b: Coord) -> dict[str, float]:
        """M/D -> M/D transition counts between consecutive framework columns: weighted germline fractions per source
        state, scaled to params.transition_strength."""
        counts = {"MM": 0.0, "MD": 0.0, "DM": 0.0, "DD": 0.0}
        for d in self.data:
            ra, rb = d.column(a), d.column(b)
            if ra is None or rb is None:
                continue
            counts[("D" if ra == "-" else "M") + ("D" if rb == "-" else "M")] += d.weight
        return self._scaled(counts, (("MM", "MD"), ("DM", "DD")))

    def _scaled(self, counts: dict[str, float], groups) -> dict[str, float]:
        scaled = dict(counts)
        for group in groups:
            total = sum(counts[key] for key in group)
            for key in group:
                scaled[key] = counts[key] / total * self.params.transition_strength if total else 0.0
            if not total and group[0] == "MM":
                # a match state no germline visits (e.g. lambda IMGT 10, light IMGT 128) continues like a typical
                # match; without this its insert/delete transitions were the bare priors (MI ~ -3.4 nats)
                scaled["MM"] = self.params.transition_strength
        return scaled

    # --- segments

    def segment_lengths(self, segment: SegmentDef) -> dict[int, float]:
        lengths: dict[int, float] = {}
        for d in self.data:
            if _segment_complete(d.germline, segment):
                length = len(d.segments.get(segment.name, ""))
                lengths[length] = lengths.get(length, 0.0) + d.weight
        return lengths

    def segment_emissions(self, segment: SegmentDef, length: int, coords: tuple[Coord, ...]) -> list[np.ndarray]:
        """
        CDR1/CDR2 emissions of a chain: germlines with this loop length (by scheme coordinate), shrunk towards
        germlines of all lengths pooled by offset from the nearer loop end. Offsets are structural for any scheme,
        unlike coordinates of non-structural layouts (e.g. Kabat H1 deletions at H35), so loops of lengths not seen
        in germlines keep their end residues in register (docs/implementation_details.md, v7).
        """
        if self.params.flat_cdr_loops:
            return [np.zeros(len(ALPHABET)) for _ in coords]
        per_length: dict[Coord, list[tuple[str, float]]] = {}
        by_offset: dict[tuple[str, int], list[tuple[str, float]]] = {}
        for d in self.data:
            if not _segment_complete(d.germline, segment):
                continue
            residues = d.segments.get(segment.name, "")
            for j, residue in enumerate(residues):
                by_offset.setdefault(_loop_offset(j, len(residues)), []).append((residue, d.weight))
            if len(residues) == length:
                for coord, residue in zip(canonical_coords(segment, length), residues):
                    per_length.setdefault(coord, []).append((residue, d.weight))
        emissions = []
        for j, coord in enumerate(coords):
            counts = residue_counts(per_length.get(coord, []))
            pooled_counts = residue_counts(by_offset.get(_loop_offset(j, len(coords)), []))
            if pooled_counts.sum() > 0:
                counts = counts + self.params.segment_shrinkage * pooled_counts / pooled_counts.sum()
            emissions.append(
                log_odds(emission_probabilities(counts, self.params, strength=self.params.segment_emission_strength))
            )
        return emissions

    def cdr3_offset_distributions(self, segment: SegmentDef):
        """Germline-encoded residue distributions by offset from the left (V tail) and right (J head) segment ends,
        with the fraction of germline weight covering each offset."""
        result = {}
        for kind in ("V", "J"):
            block = [d for d in self.data if d.germline.kind == kind]
            total = sum(d.weight for d in block)
            by_offset: dict[int, list[tuple[str, float]]] = {}
            for d in block:
                residues = d.segments.get(segment.name, "")
                if kind == "J":
                    residues = residues[::-1]
                for offset, residue in enumerate(residues):
                    by_offset.setdefault(offset, []).append((residue, d.weight))
            result[kind] = {
                offset: (
                    emission_probabilities(
                        residue_counts(entries), self.params, strength=self.params.segment_emission_strength
                    ),
                    sum(w for _, w in entries) / total if total else 0.0,
                )
                for offset, entries in by_offset.items()
            }
        return result

    def cdr3_emission(self, offsets, left: Optional[int], right: Optional[int]) -> np.ndarray:
        mixture = []
        if left is not None and left in offsets["V"]:
            p, coverage = offsets["V"][left]
            mixture.append((self.params.cdr3_v_trust * coverage, p))
        if right is not None and right in offsets["J"]:
            p, coverage = offsets["J"][right]
            mixture.append((self.params.cdr3_j_trust * coverage, p))
        total = sum(w for w, _ in mixture)
        if total > 1:
            mixture = [(w / total, p) for w, p in mixture]
            total = 1.0
        probabilities = (1 - total) * BACKGROUND + sum((w * p for w, p in mixture), np.zeros(len(ALPHABET)))
        return log_odds(probabilities)

    def build_segment(self, segment: SegmentDef) -> tuple[int, int]:
        """Adds the states of a segment, returns its (entry, exit) silent states."""
        params = self.params
        entry = self.add(State(f"{segment.name}_in", "S"))

        if is_cdr3(segment):
            offsets = self.cdr3_offset_distributions(segment)
            max_chain = segment.n + max(offsets["J"], default=-1) + 1
            priors = {length: (1 - params.cdr3_long_mass) / (max_chain + 1) for length in range(max_chain + 1)}
            long_mass, extend = params.cdr3_long_mass, params.cdr3_insert_extend
        else:
            germline_lengths = self.segment_lengths(segment)
            max_chain = max([segment.n, *germline_lengths]) + params.segment_extra_lengths
            total = sum(germline_lengths.values())
            novel = params.segment_novel_length_mass / (max_chain + 2)
            priors = {
                length: (1 - params.segment_novel_length_mass) * germline_lengths.get(length, 0.0) / total + novel
                for length in range(max_chain + 1)
            }
            long_mass, extend = novel, params.segment_insert_extend
            if params.flat_cdr_loops:
                # free-length loop: flat length prior, no germline emissions (D27); the framework columns around it decide
                # where it starts and ends
                priors = {length: (1 - params.cdr3_long_mass) / (max_chain + 1) for length in range(max_chain + 1)}
                long_mass, extend = params.cdr3_long_mass, params.cdr3_insert_extend
            offsets = None

        chain_ends: list[int] = []
        for length in range(max_chain + 1):
            chain_ends.append(self._build_chain(segment, length, entry, log(priors[length]), offsets))
        chain_ends.append(self._build_long_branch(segment, max_chain, entry, log(long_mass), extend, offsets))
        self._build_truncated_chain(segment, entry, offsets)

        exit_ = self.add(State(f"{segment.name}_out", "S"))
        for chain_end in chain_ends:
            self.edge(exit_, chain_end, 0.0)
        return entry, exit_

    def left_offset_emissions(self, segment: SegmentDef, count: int) -> list[np.ndarray]:
        """CDR1/CDR2 emissions by offset from the left loop end, pooled over germlines of all lengths."""
        if self.params.flat_cdr_loops:
            return [np.zeros(len(ALPHABET)) for _ in range(count)]
        by_offset: dict[int, list[tuple[str, float]]] = {}
        for d in self.data:
            if _segment_complete(d.germline, segment):
                for j, residue in enumerate(d.segments.get(segment.name, "")):
                    by_offset.setdefault(j, []).append((residue, d.weight))
        return [
            log_odds(
                emission_probabilities(
                    residue_counts(by_offset.get(j, [])), self.params, strength=self.params.segment_emission_strength
                )
            )
            for j in range(count)
        ]

    def _build_truncated_chain(self, segment: SegmentDef, entry: int, offsets) -> None:
        """
        Query ending inside the CDR (Q5, option B): the CDR length is unknown, so the scheme's gap rule cannot be
        applied. The residues are numbered from the left, following the convention of riot's germline mappings for V
        tails:
        - IMGT: consecutive positions from the CDR start (105, 106, ..., as IMGT numbers germline V-REGION CDR3s);
        - Kabat / Chothia / Martin: consecutive positions up to the indel site, then insertions after it (e.g. L89-L95,
          L95A, L95B, ...); positions after the indel site are left to the J side.
        Every state may exit to the truncated end E0 (only at the query end).
        """
        last = segment.end if segment.scheme == Scheme.IMGT else segment.indel
        positions = [(position, 0) for position in range(segment.start, last + 1)]
        if last < segment.end:
            # Kabat family: residues past the indel site are its insertions (95A, 95B, ...), up to the segment length
            positions += [(last, k) for k in range(1, segment.n - len(positions) + 1)]
        if offsets is None:
            emissions = self.left_offset_emissions(segment, len(positions))
        else:
            emissions = [self.cdr3_emission(offsets, j, None) for j in range(len(positions))]
        previous = entry
        for j, coord in enumerate(positions):
            state = self.add(
                State(
                    f"{segment.name}_trunc_{j}",
                    "M",
                    ops="I" if coord[1] else "M",
                    emission=emissions[j],
                    coord=coord,
                )
            )
            self.edge(state, previous, 0.0)
            self._truncated_exits.append(state)
            previous = state
        if last < segment.end:
            # even longer truncated tails: unbounded insertions after the indel site
            insert = self.add(
                State(
                    f"{segment.name}_trunc_ins",
                    "I",
                    ops="I",
                    self_loop=log(self.params.segment_insert_extend),
                    coord=(last, len(positions)),
                )
            )
            self.edge(insert, previous, 0.0)
            self._truncated_exits.append(insert)

    def _chain_emissions(self, segment, length, coords, offsets) -> list[np.ndarray]:
        if offsets is None:
            return self.segment_emissions(segment, length, coords)
        return [self.cdr3_emission(offsets, j, length - 1 - j) for j in range(length)]

    def _build_chain(self, segment: SegmentDef, length: int, entry: int, logp: float, offsets) -> int:
        ops = canonical_ops(segment, length)
        coords = canonical_coords(segment, length)
        emissions = self._chain_emissions(segment, length, coords, offsets)
        previous, edge_logp, pending = entry, logp, ""
        residue = 0
        for op in ops:
            if op == "D":
                pending += "D"
                continue
            state = self.add(
                State(
                    f"{segment.name}_L{length}_{residue}",
                    "M",
                    ops=pending + op,
                    emission=emissions[residue],
                    coord=coords[residue],
                )
            )
            self.edge(state, previous, edge_logp)
            previous, edge_logp, pending = state, 0.0, ""
            residue += 1
        chain_end = self.add(State(f"{segment.name}_L{length}_end", "S", ops=pending))
        self.edge(chain_end, previous, edge_logp)
        return chain_end

    def _build_long_branch(
        self, segment: SegmentDef, max_chain: int, entry: int, logp: float, extend: float, offsets
    ) -> int:
        """Loops longer than max_chain: the max_chain layout with an unbounded insert state after its insertions."""
        length = max_chain + 1
        ops = canonical_ops(segment, length)
        coords = canonical_coords(segment, length)
        assert "D" not in ops
        if offsets is None:
            # CDR1/CDR2: after the insertions of the longest chain (all insertion residues have the same op)
            insert_at = ops.rfind("I")
            emissions = self.segment_emissions(segment, length, coords)
        else:
            # CDR3: first in the run of insertions, so the residues after it keep their offsets from the J side
            insert_at = ops.find("I")
            emissions = [
                self.cdr3_emission(offsets, j, None) if j < insert_at else
                self.cdr3_emission(offsets, None, length - 1 - j) if j > insert_at else None
                for j in range(length)
            ]  # fmt: skip

        previous, edge_logp = entry, logp
        for j, op in enumerate(ops):
            if j == insert_at:
                state = self.add(
                    State(f"{segment.name}_long_ins", "I", ops="I", self_loop=log(extend), coord=coords[j])
                )
                self.edge(state, previous, edge_logp)
                previous, edge_logp = state, log(1 - extend)
                continue
            state = self.add(State(f"{segment.name}_long_{j}", "M", ops=op, emission=emissions[j], coord=coords[j]))
            self.edge(state, previous, edge_logp)
            previous, edge_logp = state, 0.0
        chain_end = self.add(State(f"{segment.name}_long_end", "S"))
        self.edge(chain_end, previous, edge_logp)
        return chain_end

    # --- whole model

    def build(self) -> ProfileModel:
        p = self.params
        begin = self.add(State("B", "B"))
        begin_truncated = self.add(State("B0", "B0"))

        # (match or exit, delete) states of the previous node; for a segment both are its exit state
        previous: Optional[tuple[int, int, Optional[Coord]]] = None
        match_states: list[tuple[int, Coord]] = []

        for index, node in enumerate(self.nodes):
            next_node = self.nodes[index + 1] if index + 1 < len(self.nodes) else None
            if isinstance(node, SegmentNode):
                entry, exit_ = self.build_segment(node.segment)
                if previous is None:
                    self.edge(entry, begin, 0.0)
                else:
                    self.edge(entry, previous[0], 0.0)
                    self.edge(entry, previous[1], 0.0)
                previous = (exit_, exit_, None)
                continue

            coord = node.coord
            name = f"{coord[0]}" + (f".{coord[1]}" if coord[1] else "")
            match = self.add(
                State(
                    f"M{name}", "M", ops="I" if node.is_slot else "M", emission=self.column_emission(coord), coord=coord
                )
            )
            delete = self.add(State(f"D{name}", "D", ops="" if node.is_slot else "D", coord=coord))
            match_states.append((match, coord))

            if previous is None or previous[2] is None:
                # after the begin state or a segment: enter by column presence in germlines
                present, gap = self.column_presence(coord)
                scaled = self._scaled({"M": present, "D": gap}, (("M", "D"),))
                logs = _normalize_log({"M": scaled["M"] + p.prior_mm, "D": scaled["D"] + p.prior_md})
                source = begin if previous is None else previous[0]
                self.edge(match, source, logs["M"])
                self.edge(delete, source, logs["D"])
            else:
                prev_match, prev_delete, prev_coord = previous
                counts = self.column_transitions(prev_coord, coord)
                prev_insert = getattr(self, "_pending_insert", None)
                from_match = _normalize_log(
                    {
                        "M": counts["MM"] + p.prior_mm,
                        "I": p.prior_mi * self._mi_scale(prev_coord) if prev_insert is not None else 0.0,
                        "D": counts["MD"] + p.prior_md * (self._md_scale(coord) if counts["MD"] <= 0 else 1.0),
                    }
                )
                from_delete = _normalize_log({"M": counts["DM"] + p.prior_dm, "D": counts["DD"] + p.prior_dd})
                self.edge(match, prev_match, from_match["M"])
                self.edge(delete, prev_match, from_match["D"])
                self.edge(match, prev_delete, from_delete["M"])
                self.edge(delete, prev_delete, from_delete["D"])
                if prev_insert is not None:
                    insert, insert_out = prev_insert
                    self.edge(insert, prev_match, from_match["I"])
                    self.edge(match, insert, insert_out)
            self._pending_insert = None  # pylint: disable=attribute-defined-outside-init

            # insert state after this column, unless a segment (which takes the loop residues) or the end follows
            if isinstance(next_node, ColumnNode):
                insert_logs = _normalize_log({"I": p.prior_ii, "M": p.prior_im})
                insert = self.add(State(f"I{name}", "I", ops="I", self_loop=insert_logs["I"], coord=coord))
                self._pending_insert = (insert, insert_logs["M"])  # pylint: disable=attribute-defined-outside-init
            previous = (match, delete, coord)

        assert previous is not None and previous[2] is not None, "the model has to end with a framework column"
        end = self.add(State("E", "E"))
        self.edge(end, previous[0], 0.0)
        self.edge(end, previous[1], 0.0)

        # truncated start / end: only at the query start / end (enforced in the decoder); start: cost per skipped position,
        # end: constant cost (Q5)
        end_truncated = self.add(State("E0", "E0"))
        cost = p.truncation_cost_per_position
        first_coord, last_coord = match_states[0][1], match_states[-1][1]
        for match, coord in match_states:
            if coord[1]:
                continue
            position = coord[0]
            if coord != first_coord:
                self.edge(match, begin_truncated, -cost * (position - 1), ops="N" * (position - 1))
            if coord != last_coord:
                self.edge(end_truncated, match, -p.truncated_end_cost - p.truncated_end_framework_cost)
        for state in self._truncated_exits:
            self.edge(end_truncated, state, -p.truncated_end_cost)

        return ProfileModel(
            organism=self.organism,
            locus=self.locus,
            scheme=self.scheme,
            params=p,
            states=self.states,
            begin=begin,
            begin_truncated=begin_truncated,
            end=end,
            end_truncated=end_truncated,
            n_positions=self.n_positions,
        )


@cache
def build_model(
    organism: Organism, locus: Locus, scheme: Scheme, params: ProfileParams = DEFAULT_PARAMS
) -> ProfileModel:
    return _Builder(organism, locus, scheme, params).build()
