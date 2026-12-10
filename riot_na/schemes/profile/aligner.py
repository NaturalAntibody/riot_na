"""
Scheme aligner backed by profile HMMs (docs/implementation_details.md, "Integration and query window").

Drop-in replacement of riot's SchemeAligner.align_to_scheme: organism and locus come from the SSW V alignment, the
query window is the V alignment's query (the whole query in single domain mode, the domain segment in multidomain
mode). Germline assignment and C region numbering stay with SSW (inherited).
"""

from pathlib import Path
from typing import Optional

from riot_na.config import GENE_DB_DIR
from riot_na.data.model import (
    AlignmentsAA,
    AlignmentString,
    Organism,
    Scheme,
    SchemeAlignment,
)
from riot_na.schemes.profile.model import build_model
from riot_na.schemes.profile.params import DEFAULT_PARAMS, ProfileParams
from riot_na.schemes.profile.viterbi import viterbi
from riot_na.schemes.scheme_alignment import SchemeAligner


class ProfileSchemeAligner(SchemeAligner):
    def __init__(
        self,
        allowed_species: Optional[tuple[Organism, ...]] = None,
        db_dir: Path = GENE_DB_DIR,
        params: ProfileParams = DEFAULT_PARAMS,
    ):
        super().__init__(allowed_species, db_dir)
        self.params = params

    def align_to_scheme(
        self, aa_alignments: AlignmentsAA, scheme: Scheme, extend_alignment: bool = True
    ) -> Optional[SchemeAlignment]:
        # extend_alignment is irrelevant: glocal decoding aligns the whole domain
        if not aa_alignments.v:
            return None
        v = aa_alignments.v
        start, end = self.window(aa_alignments)
        model = build_model(v.species, v.locus, scheme, self.params)
        result = viterbi(model, v.q_seq[start:end])
        return SchemeAlignment(
            target_id=scheme.value,
            q_start=start + result.q_start,
            q_end=start + result.q_end,
            alignment_str=AlignmentString(result.alignment_str),
        )

    def window(self, aa_alignments: AlignmentsAA) -> tuple[int, int]:
        """
        Query range of the domain SSW assigned: from where V germline position 1 would be to where the J germline ends,
        padded. The padding only adds free flank residues; a truncated domain start / end is still recognised at the
        query start / end only (docs/implementation_details.md, "Termini").
        """
        v, j = aa_alignments.v, aa_alignments.j
        assert v is not None
        if self.params.strict_scheme_alignment:
            # the span of the assigned germlines, nothing else: from where V germline position 1 would be to where the J germline
            # would end, or to where the V germline would end when SSW found no J (J coordinates are relative to the query after
            # the V alignment). No padding, no extension past the germline
            start = max(0, v.q_start - v.t_start)
            if j is not None:
                end = v.q_end + j.q_end + (len(j.t_seq) - j.t_end)
            else:
                end = v.q_end + (len(v.t_seq) - v.t_end)
            return start, min(len(v.q_seq), end)
        padding = self.params.window_padding
        start = v.q_start - v.t_start
        if j is not None:
            # J alignment coordinates are relative to the query after the V alignment
            end = v.q_end + j.q_end + (len(j.t_seq) - j.t_end)
        else:
            end = v.q_end + (len(v.t_seq) - v.t_end) + self.params.window_no_j_extension
        return max(0, start - padding), min(len(v.q_seq), end + padding)
