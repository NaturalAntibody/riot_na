from riot_na.alignment.segment_gene_aligner import adjust_segments_starts
from riot_na.data.model import (
    AlignmentEntryAA,
    AlignmentSegment,
    Cigar,
    Locus,
    Organism,
)

QUERY = "A" * 40 + "C" * 60 + "G" * 100


def v_alignment(target_id: str, segment_start: int, segment_end: int, q_start: int, log10_e_value: float):
    """V alignment of a segment, positions relative to the segment start"""
    return AlignmentEntryAA(
        target_id=target_id,
        alignment_score=1.0,
        seq_identity=1.0,
        log10_e_value=log10_e_value,
        q_start=q_start,
        q_end=q_start + 30,
        t_start=0,
        t_end=30,
        cigar=Cigar("30M"),
        species=Organism.HOMO_SAPIENS,
        locus=Locus.IGH,
        q_seq=QUERY[segment_start:segment_end],
        t_seq="A" * 30,
    )


def segment(start: int, end: int, *alignments: AlignmentEntryAA) -> AlignmentSegment:
    return AlignmentSegment(segment_start=start, segment_end=end, alignments=list(alignments), query=QUERY)


def assert_same_query_residues(moved: AlignmentSegment, original: AlignmentSegment):
    """alignment positions refer to the same query residues as before moving the segment start"""
    for moved_alignment in moved.alignments:
        original_alignment = next(a for a in original.alignments if a.target_id == moved_alignment.target_id)
        assert moved_alignment.q_seq == QUERY[moved.segment_start : moved.segment_end]
        assert moved.segment_start + moved_alignment.q_start == original.segment_start + original_alignment.q_start
        assert (
            moved_alignment.q_seq[moved_alignment.q_start : moved_alignment.q_end]
            == original_alignment.q_seq[original_alignment.q_start : original_alignment.q_end]
        )


def test_next_segment_starts_where_preceding_ends():
    # the preceding segment ends at the start of the best V alignment of the next segment (60 + 40 = 100)
    preceding = segment(0, 100, v_alignment("VH", 0, 100, 5, -20.0))
    best = v_alignment("VL", 60, 200, 40, -30.0)
    later = v_alignment("VL_LATER", 60, 200, 50, -10.0)
    earlier = v_alignment("VL_EARLIER", 60, 200, 20, -5.0)  # starts inside the preceding domain
    following = segment(60, 200, best, later, earlier)

    result = adjust_segments_starts([preceding, following])

    assert result[0] is preceding
    moved = result[1]
    assert (moved.segment_start, moved.segment_end) == (100, 200)
    assert moved.query == QUERY
    assert [alignment.target_id for alignment in moved.alignments] == ["VL", "VL_LATER"]
    assert moved.best_alignment.target_id == "VL"
    assert (moved.best_alignment.q_start, moved.best_alignment.q_end) == (0, 30)
    assert (moved.alignments[1].q_start, moved.alignments[1].q_end) == (10, 40)
    assert_same_query_residues(moved, following)


def test_first_segment_starts_at_query_start():
    first = segment(23, 100, v_alignment("VH", 23, 100, 5, -20.0))
    following = segment(100, 200, v_alignment("VL", 100, 200, 0, -30.0))

    result = adjust_segments_starts([first, following])

    moved = result[0]
    assert (moved.segment_start, moved.segment_end) == (0, 100)
    assert (moved.best_alignment.q_start, moved.best_alignment.q_end) == (28, 58)
    assert_same_query_residues(moved, first)
    assert result[1] is following


def test_segments_cover_whole_query():
    segments = adjust_segments_starts(
        [
            segment(10, 100, v_alignment("VH", 10, 100, 5, -20.0)),
            segment(60, 200, v_alignment("VL", 60, 200, 40, -30.0)),
        ]
    )

    assert "".join(QUERY[s.segment_start : s.segment_end] for s in segments) == QUERY


def test_adjacent_segments_from_query_start_are_not_changed():
    first = segment(0, 100, v_alignment("VH", 0, 100, 5, -20.0))
    following = segment(100, 200, v_alignment("VL", 100, 200, 0, -30.0))

    assert adjust_segments_starts([first, following]) == [first, following]
