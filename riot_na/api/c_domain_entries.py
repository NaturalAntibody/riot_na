"""AIRR entries of the C domains of a multiple domain query (C domain aligner mode of the multidomain API)."""

from typing import Optional, Sequence

from riot_na.airr.float_formatting import format_evalue_string_scientific
from riot_na.alignment.alignment_utils import align_sequences, unfold_cigar
from riot_na.alignment.c_domain_aligner import CDomainAlignment
from riot_na.data.model import (
    CScheme,
    Scheme,
    SegmentAlignmentsAA,
    SegmentedAirrRearrangementEntryAA,
)
from riot_na.schemes.c_domain_numbering import CDomainNumberer


def v_segment_end(segment: SegmentAlignmentsAA, c_domains: Sequence[CDomainAlignment]) -> int:
    """
    End of a V domain segment when C domains are aligned separately. A V segment otherwise runs to the next V domain; if
    a C domain starts inside it the segment ends with the J alignment (at the start of that C domain if no J was found),
    and what follows, up to the C domain alignment, belongs to the C domain (e.g. the first residues of CH1 that the
    local alignment left out). A C domain may overlap the end of the J alignment by a residue or two (J end and C start
    are ambiguous), the V and the C segment overlap by that much then.
    """
    end = segment.segment_end
    v, j = segment.alignments.v, segment.alignments.j
    if v is None:
        return end
    v_end = segment.segment_start + v.q_end
    starts = [d.alignment.q_start for d in c_domains if v_end <= d.alignment.q_start < end]
    if not starts:
        return end
    return min(end, v_end + j.q_end if j else min(starts))


def c_domain_segments(
    c_domains: Sequence[CDomainAlignment],
    v_segment_starts: Sequence[int],
    v_segment_ends: Sequence[int],
    query_length: int,
) -> list[tuple[int, int]]:
    """
    0-based [start, end) of the segment of every C domain (sorted by position), so that segments of V and C domains
    cover the query without gaps. A domain segment starts where the preceding V segment or C domain alignment ends
    (residues between domains, e.g. the hinge, belong to the following domain), a leading C domain at the query start,
    and the last domain of a run ends at the next V segment.
    """
    segments = []
    for i, domain in enumerate(c_domains):
        alignment = domain.alignment
        previous_end = c_domains[i - 1].alignment.q_end if i > 0 else 0
        preceding_v_ends = [e for e in v_segment_ends if previous_end <= e <= alignment.q_start]
        if preceding_v_ends:
            start = max(preceding_v_ends)
        elif i > 0:
            start = previous_end
        else:
            start = alignment.q_start if any(s < alignment.q_start for s in v_segment_starts) else 0
        next_start = c_domains[i + 1].alignment.q_start if i + 1 < len(c_domains) else None
        next_v = min((s for s in v_segment_starts if s >= alignment.q_end), default=query_length)
        end = next_v if (next_start is None or next_v <= next_start) else alignment.q_end
        segments.append((start, end))
    return segments


def build_c_domain_entry(  # pylint: disable=too-many-arguments,too-many-locals
    header: str,
    query: str,
    domain: CDomainAlignment,
    segment: tuple[int, int],
    scheme: Scheme,
    c_scheme: Optional[CScheme],
    numberer: Optional[CDomainNumberer],
) -> SegmentedAirrRearrangementEntryAA:
    """AIRR entry of a C domain: alignment of the domain to its target, optionally IMGT numbered."""
    start, end = segment
    alignment = domain.alignment
    sequence = query[start:end]
    offset = alignment.q_start - start  # position of the alignment in the segment

    entry = SegmentedAirrRearrangementEntryAA(
        sequence_header=header,
        sequence_aa=sequence,
        numbering_scheme=scheme.value,
        query_sequence=query,
        segment_start=start + 1,
        segment_end=end,
        domain_type="C",
        c_domain=domain.label,
        locus=alignment.locus.value,
        locus_species=alignment.species.value,
        c_call=",".join(domain.names),
    )
    c_sequence, c_germline = align_sequences(
        query[alignment.q_start : alignment.q_end],
        alignment.t_seq[alignment.t_start : alignment.t_end],
        unfold_cigar(alignment.cigar),
    )
    entry.c_sequence_alignment_aa = c_sequence
    entry.c_germline_alignment_aa = c_germline
    entry.c_score_aa = alignment.alignment_score
    entry.c_cigar_aa = alignment.cigar
    entry.c_support_aa = format_evalue_string_scientific(alignment.log10_e_value)
    entry.c_identity_aa = alignment.seq_identity
    entry.c_sequence_start_aa = offset + 1
    entry.c_sequence_end_aa = offset + alignment.q_end - alignment.q_start
    entry.c_germline_start_aa = alignment.t_start + 1
    entry.c_germline_end_aa = alignment.t_end

    if c_scheme is not None and numberer is not None:
        # the entry sequence is the window of the numbering; positions are relative to it
        numbering = numberer.number(
            sequence,
            (offset, offset + alignment.q_end - alignment.q_start),
            alignment.species,
            alignment.locus,
            domain.label,
            c_scheme,
        )
        if numbering:
            entry.c_numbering_scheme = c_scheme.value
            entry.c_scheme_residue_mapping, entry.c_positional_scheme_mapping = numbering
    return entry
