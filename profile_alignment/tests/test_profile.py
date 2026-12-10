# pylint: disable=missing-function-docstring,redefined-outer-name
from pathlib import Path

import pytest

from riot_na.data.model import AlignmentString, ChainType, Locus, Organism, Scheme
from riot_na.schemes.profile.aligner import ProfileSchemeAligner
from riot_na.schemes.profile.germlines import (
    chain_segments,
    germlines_for,
    load_germlines,
    segment_of,
)
from riot_na.schemes.profile.model import build_model
from riot_na.schemes.profile.params import ProfileParams
from riot_na.schemes.profile.segments import canonical_coords, segment_defs
from riot_na.schemes.profile.viterbi import viterbi
from riot_na.schemes.scheme_alignment import (
    fix_imgt_cdrs_numbering,
    get_scheme_residue_mapping,
    produce_numbering,
    sort_imgt_numbering,
)
from riot_na.schemes.smooth_alignment import smooth_cdr_junctions

HUMAN = Organism.HOMO_SAPIENS


def missing_positions(scheme: Scheme, chain: ChainType, cdr: int, length: int) -> list[int]:
    segment = segment_defs(scheme, chain)[cdr]
    present = {position for position, insertion in canonical_coords(segment, length) if not insertion}
    return [p for p in range(segment.start, segment.end + 1) if p not in present]


# IMGT V-domain gap orders (IMGTIGVLsuperfamily page, docs/scheme_rules.md)
@pytest.mark.parametrize(
    "cdr, order",
    [
        (0, [33, 32, 34, 31, 35, 30, 36]),
        (1, [61, 60, 62, 59, 63, 58, 64, 57, 65, 56]),
        (2, [111, 112, 110, 113, 109, 114, 108, 115, 107, 116, 106, 117, 105]),
    ],
)
def test_imgt_gap_order(cdr, order):
    segment = segment_defs(Scheme.IMGT, ChainType.HEAVY)[cdr]
    for deletions in range(len(order) + 1):
        if segment.n - deletions < 0:
            break
        assert sorted(missing_positions(Scheme.IMGT, ChainType.HEAVY, cdr, segment.n - deletions)) == sorted(
            order[:deletions]
        )


def test_imgt_cdr3_long_layout():
    segment = segment_defs(Scheme.IMGT, ChainType.HEAVY)[2]
    coords = canonical_coords(segment, 16)
    assert coords[6] == (111, 0) and coords[10] == (112, 0)
    assert [c for c in coords if c[1]] == [(111, 1), (111, 2), (111, 3)]  # split into 111.x / 112.x by riot's fix


def test_kabat_insertions_after_indel_position():
    segment = segment_defs(Scheme.KABAT, ChainType.HEAVY)[2]  # H95-H102, insertions after H100
    assert [c for c in canonical_coords(segment, 10) if c[1]] == [(100, 1), (100, 2)]
    # deletions at the indel position and leftwards (bioinf.org.uk: "(100)")
    assert missing_positions(Scheme.KABAT, ChainType.HEAVY, 2, 6) == [99, 100]


@pytest.mark.parametrize("organism", [Organism.HOMO_SAPIENS, Organism.MUS_MUSCULUS, Organism.VICUGNA_PACOS])
@pytest.mark.parametrize("scheme", list(Scheme))
def test_germlines_match_cigars(organism, scheme):
    for germline in load_germlines(organism, scheme):
        assert len(germline.residues) == len(germline.seq)


def number(query: str, organism: Organism, locus: Locus, scheme: Scheme):
    result = viterbi(build_model(organism, locus, scheme), query)
    numbering = produce_numbering(query, AlignmentString(result.alignment_str), result.q_start)
    if scheme == Scheme.IMGT:
        numbering = sort_imgt_numbering(fix_imgt_cdrs_numbering(numbering))
    return result, get_scheme_residue_mapping(numbering)


def germline(gene_id: str, scheme: Scheme = Scheme.IMGT, organism: Organism = HUMAN):
    return next(g for g in load_germlines(organism, scheme) if g.gene_id == gene_id)


VH = "IGHV3-23*01"
JH = "IGHJ4*02"
CDR3_TAIL = "DRGYSSGWY"  # random-ish D region


@pytest.fixture
def heavy() -> str:
    # V up to Cys104 + 2 tail residues, synthetic D, J
    v = germline(VH).seq
    return v + CDR3_TAIL + germline(JH).seq


def framework_labels(mapping: dict[str, str], scheme: Scheme, locus: Locus) -> dict[str, str]:
    segments = segment_defs(scheme, ChainType.from_locus(locus))
    return {
        label: residue
        for label, residue in mapping.items()
        if not any(s.start - 1 <= int(label.split(".")[0]) <= s.end for s in segments)
    }


@pytest.mark.parametrize("scheme", list(Scheme))
def test_germline_framework_numbered_as_in_mapping(heavy, scheme):
    result, mapping = number(heavy, HUMAN, Locus.IGH, scheme)
    assert result.q_start == 0 and result.q_end == len(heavy)
    assert smooth_cdr_junctions(AlignmentString(result.alignment_str), ChainType.HEAVY, scheme) == result.alignment_str
    v = germline(VH, scheme)
    expected = {(f"{p}.{k}" if k else f"{p}"): residue for (p, k), residue in v.residues if p < 90}  # FR1-FR3 core
    actual = framework_labels(mapping, scheme, Locus.IGH)
    for label, residue in framework_labels(expected, scheme, Locus.IGH).items():
        assert actual.get(label) == residue, (label, residue, actual.get(label))


def test_flanks_do_not_change_numbering(heavy):
    _, reference = number(heavy, HUMAN, Locus.IGH, Scheme.IMGT)
    leader = "MEFGLSWVFLVAILKGVQC"
    constant = "ASTKGPSVFPLAPSSKSTSGGTAALGCLVKDYFPEPVTVSWNSGALTSGVHTFPAVLQSSGLYSLSSVVTVPSSSLGTQTYICNVNHKPSNTKVDKKV"
    result, mapping = number(leader + heavy + constant, HUMAN, Locus.IGH, Scheme.IMGT)
    assert mapping == reference
    assert result.q_start == len(leader) and result.q_end == len(leader) + len(heavy)


@pytest.mark.parametrize("trim", [1, 2, 3, 5, 8, 12])
def test_truncated_start_keeps_register(heavy, trim):
    _, reference = number(heavy, HUMAN, Locus.IGH, Scheme.IMGT)
    result, mapping = number(heavy[trim:], HUMAN, Locus.IGH, Scheme.IMGT)
    assert result.q_start == 0, "a truncated start must not drop residues"
    expected = dict(list(reference.items())[trim:])
    assert mapping == expected


@pytest.mark.parametrize("trim", [1, 2, 4, 6])
def test_truncated_end_keeps_register(heavy, trim):
    _, reference = number(heavy, HUMAN, Locus.IGH, Scheme.IMGT)
    result, mapping = number(heavy[:-trim], HUMAN, Locus.IGH, Scheme.IMGT)
    assert result.q_end == len(heavy) - trim, "a truncated end must not drop residues"
    assert mapping == dict(list(reference.items())[:-trim])


@pytest.mark.parametrize("position", [0, 1, -1, -2])
@pytest.mark.parametrize("residue", ["W", "P", "C"])
def test_mutated_terminal_residue_is_numbered(heavy, position, residue):
    _, reference = number(heavy, HUMAN, Locus.IGH, Scheme.IMGT)
    mutated = list(heavy)
    mutated[position] = residue
    mutated = "".join(mutated)
    result, mapping = number(mutated, HUMAN, Locus.IGH, Scheme.IMGT)
    assert (result.q_start, result.q_end) == (0, len(heavy))
    assert list(mapping) == list(reference)


@pytest.mark.parametrize("cdr3", ["AR", "ARDY", "ARGGSYFDY", "ARDRGYSSGWYYYYYGMDV", "ARDLRGYSYGYYDSSGYYPGGYGWYFDL"])
@pytest.mark.parametrize("scheme", list(Scheme))
def test_cdr3_lengths_scheme_legal(cdr3, scheme):
    v = germline(VH).seq[:-2]  # up to Cys104
    query = v + cdr3 + "WGQGTLVTVSS"
    result, mapping = number(query, HUMAN, Locus.IGH, scheme)
    assert (result.q_start, result.q_end) == (0, len(query))
    assert smooth_cdr_junctions(AlignmentString(result.alignment_str), ChainType.HEAVY, scheme) == result.alignment_str
    if scheme == Scheme.IMGT:
        assert mapping["104"] == "C" and mapping["118"] == "W"
        assert sum(1 for label in mapping if 105 <= float(label) < 118) == len(cdr3)


@pytest.mark.parametrize("scheme", list(Scheme))
@pytest.mark.parametrize("locus", [Locus.IGK, Locus.IGL])
def test_light_germlines(scheme, locus):
    vs = germlines_for(HUMAN, locus, Scheme.IMGT, "V")
    js = germlines_for(HUMAN, locus, Scheme.IMGT, "J")
    for v in vs[:: max(1, len(vs) // 10)]:
        query = v.seq + "SYP" + js[0].seq
        result, mapping = number(query, HUMAN, locus, scheme)
        assert (result.q_start, result.q_end) == (0, len(query)), v.gene_id
        if scheme == Scheme.IMGT:
            assert mapping.get("23") == "C" and mapping.get("104") == "C", v.gene_id


@pytest.mark.parametrize("trim", [2, 4, 6])
def test_truncated_lambda_start_has_no_framework_insertions(trim):
    # lambda IMGT position 10 is a gap in every germline; its match state must not open cheap insertions
    # (zinlirvimab, docs/implementation_details.md, v8)
    v = germline("IGLV3-9*01")
    j = germlines_for(HUMAN, Locus.IGL, Scheme.IMGT, "J")[0]
    query = v.seq[trim:] + "SYP" + j.seq
    result, mapping = number(query, HUMAN, Locus.IGL, Scheme.IMGT)
    assert result.q_start == 0
    assert not [label for label in mapping if "." in label and int(label.split(".")[0]) < 27]


# Q5 (option B): a query ending inside a CDR is numbered from the left, as riot's germline mappings number V tails
def test_v_only_lambda_cdr3_numbered_from_the_left():
    query = "QSALTQPASVSGSPGQSITISCTGTSSDVGSYNLVSWYQQHPGKAPKLMIYEVSKRPSGVSNRFSGSKSGNTASLTISGLQAEDEADYYCCSYAGSSTF"
    result, mapping = number(query, HUMAN, Locus.IGL, Scheme.IMGT)
    assert result.q_end == len(query)
    assert list(mapping.items())[-10:] == [
        ("104", "C"), ("105", "C"), ("106", "S"), ("107", "Y"), ("108", "A"),
        ("109", "G"), ("110", "S"), ("111", "S"), ("112", "T"), ("113", "F"),
    ]  # fmt: skip


@pytest.mark.parametrize("scheme", list(Scheme))
@pytest.mark.parametrize("locus", [Locus.IGH, Locus.IGK, Locus.IGL])
def test_v_germlines_numbered_as_their_mapping(scheme, locus):
    # human V germlines numbered alone: identical to riot's germline scheme mappings, V tails included
    for v in germlines_for(HUMAN, locus, scheme, "V"):
        result = viterbi(build_model(HUMAN, locus, scheme), v.seq)
        numbering = produce_numbering(v.seq, AlignmentString(result.alignment_str), result.q_start)
        expected = [f"{p}.{k}" if k else str(p) for (p, k), _ in v.residues]
        assert (result.q_start, result.q_end) == (0, len(v.seq)), v.gene_id
        assert list(get_scheme_residue_mapping(numbering)) == expected, v.gene_id


@pytest.mark.parametrize("cut", [27, 29, 31, 52, 54, 56])  # IGHV3-23: CDR1 = residues 26-33, CDR2 = 51-58
def test_query_ending_inside_cdr1_or_cdr2(cut):
    v = germline(VH)
    result, mapping = number(v.seq[:cut], HUMAN, Locus.IGH, Scheme.IMGT)
    assert result.q_end == cut
    labels = [int(label) for label in mapping]
    cdr_start = 27 if labels[-1] < 39 else 56
    cdr = [label for label in labels if label >= cdr_start]
    assert cdr == list(range(cdr_start, cdr_start + len(cdr)))


@pytest.mark.parametrize("extra", [0, 1, 2, 3, 4])
@pytest.mark.parametrize(
    "v_gene, cdr3_insert, j_gene, locus",
    [("IGHV3-23*01", "DRGYSSGWY", "IGHJ4*02", Locus.IGH), ("IGKV1D-39*01", "LT", "IGKJ1*01", Locus.IGK)],
)
def test_query_ending_in_fr4_keeps_complete_cdr3(v_gene, cdr3_insert, j_gene, locus, extra):
    # the truncated CDR3 branch (D19) must not take over when the query reaches Trp/Phe118: the complete CDR3 with
    # the scheme's gap rule wins, so numbering equals the full-length one
    full = germline(v_gene).seq + cdr3_insert + germline(j_gene).seq
    _, reference = number(full, HUMAN, locus, Scheme.IMGT)
    labels = list(reference)
    cut = labels.index("118") + 1 + extra
    _, mapping = number(full[:cut], HUMAN, locus, Scheme.IMGT)
    assert list(mapping) == labels[:cut]


# riot's germline mappings: mouse IGKV-7BE5 used to be shifted by 2 through the whole gene (docs/validation/germline_mappings.md,
# Problem 3); corrected on 2026-12-01 (PLAN D20)
@pytest.mark.parametrize("scheme", list(Scheme))
def test_mouse_igkv_7be5_mapping_is_in_register(scheme):
    g = germline("IGKV-7BE5", scheme, Organism.MUS_MUSCULUS)
    positions = {p: residue for (p, insertion), residue in g.residues if not insertion}
    assert "".join(positions[p] for p in range(1, 4)) == "EIV"
    assert not any(p in positions for p in range(4, 11))  # 7-residue FR1 deletion, gapped 4-10 as in OGRDB and ANARCI
    assert "".join(positions[p] for p in range(11, 14)) == "LTV" and positions[23] == "C"


@pytest.mark.parametrize("scheme", list(Scheme))
def test_mouse_igkv_3dqk_fr1_gap_is_at_position_10(scheme):
    g = germline("IGKV-3DQK", scheme, Organism.MUS_MUSCULUS)
    positions = {p for (p, insertion), _ in g.residues if not insertion}
    assert 9 in positions and 10 not in positions


@pytest.mark.parametrize("organism", [Organism.HOMO_SAPIENS, Organism.MUS_MUSCULUS, Organism.VICUGNA_PACOS])
def test_imgt_mappings_are_not_shifted(organism):
    # a shifted mapping displaces all three anchors (Cys23, Trp41, Cys104). Single substituted anchors are natural
    # variants and pass.
    shifted = []
    for g in load_germlines(organism, Scheme.IMGT):
        if g.kind != "V":
            continue
        positions = {p: residue for (p, insertion), residue in g.residues if not insertion}
        in_place = [positions.get(p) == aa for p, aa in ((23, "C"), (41, "W"), (104, "C"))]
        if not any(in_place):
            shifted.append(g.gene_id)
    assert not shifted


# Germline CDR layouts must follow the scheme rule. Corrected on 2026-12-01: mouse kappa CDR-L1 (PLAN D21) and the CDR2
# of these alpaca genes (PLAN D22); before, their mappings contradicted the rule.
ALPACA_CDR2_CORRECTED_GENES = {
    "VH2-S7", "VH2-S8", "VH2-S10", "VH3-S8", "VH3-S9", "VH3-S10",
    "VHH3-S9", "VHH3-S10", "VHH3-S11", "VHH3-S15", "vhh3-S1",
}  # fmt: skip


@pytest.mark.parametrize("scheme", list(Scheme))
@pytest.mark.parametrize("organism", [Organism.HOMO_SAPIENS, Organism.MUS_MUSCULUS, Organism.VICUGNA_PACOS])
def test_germline_cdrs_follow_the_scheme_rule(organism, scheme):
    off_rule = set()
    for g in load_germlines(organism, scheme):
        if g.kind != "V":
            continue
        segments = chain_segments(g.locus, scheme)
        for segment in segments[:2]:  # CDR1, CDR2: fully encoded by the V gene
            if not (g.covers(segment.start - 1) and g.covers(segment.end + 1)):
                continue
            coords = [c for c, _ in g.residues if segment_of(c, segments) is segment]
            if tuple(coords) != canonical_coords(segment, len(coords)):
                off_rule.add(g.gene_id)
    assert not off_rule


@pytest.fixture(scope="module")
def alpaca_riot():
    from riot_na.api.riot_numbering import (
        create_riot_aa,  # pylint: disable=import-outside-toplevel
    )

    return create_riot_aa(allowed_species=(Organism.VICUGNA_PACOS,))


@pytest.mark.parametrize("scheme", list(Scheme))
@pytest.mark.parametrize("gene_id", sorted(ALPACA_CDR2_CORRECTED_GENES))
def test_riot_output_matches_the_corrected_alpaca_mappings(alpaca_riot, gene_id, scheme):
    # PLAN D22: riot's numbering of these genes follows the rule (it already did while the mappings were wrong, because
    # smooth_cdr_junctions re-lays the CDR) and now equals the stored mapping
    organism = Organism.VICUGNA_PACOS
    v = germline(gene_id, scheme, organism)
    j = germlines_for(organism, Locus.IGH, scheme, "J")[0]
    segments = chain_segments(Locus.IGH, scheme)
    cdr2_indices = [i for i, (coord, _) in enumerate(v.residues) if segment_of(coord, segments) is segments[1]]
    rule = [f"{p}.{k}" if k else str(p) for p, k in canonical_coords(segments[1], len(cdr2_indices))]
    stored = [f"{p}.{k}" if k else str(p) for (p, k), _ in (v.residues[i] for i in cdr2_indices)]

    query = v.seq + "ARDLGSY" + j.seq
    entry = alpaca_riot.run_on_sequence("q", query, scheme, v_gene=gene_id, j_gene=j.gene_id)
    mapping = entry.scheme_residue_mapping
    first = query.find("".join(mapping.values()))
    labels = list(mapping)
    assert [labels[i - first] for i in cdr2_indices] == rule == stored


# Residues on IMGT positions 54-67 of the alpaca IGHV genes whose CDR2 mapping was corrected on 2026-12-01 (PLAN D22), as
# given by the IMGT-gapped alleles: IMGT(R), the international ImMunoGeneTics information system(R), https://www.imgt.org,
# IMGT Repertoire > Proteins and alleles, alpaca (Vicugna pacos) IGHV, retrieved 2026-12-01, license CC BY 4.0. '.' = gap.
# The corrected mappings agree with IMGT; the old ones did not (docs/validation/mapping_provenance_and_imgt_validation.md).
IMGT_ALPACA_CDR2_WINDOW = {
    "VH2-S7": "AAIYS....GSTYY",  # IGHV4S7*01
    "VH2-S8": "GAIYS....GSTYY",  # IGHV4S8*01
    "VH2-S10": "GAIYS....GSTYY",  # IGHV4S10*01
    "VH3-S8": "SGIYSD...GSTYY",  # IGHV3S8*01
    "VH3-S9": "SGIYSD...GSTYY",  # IGHV3S9*01
    "VH3-S10": "SGIYSD...GSTYY",  # IGHV3S10*01
    "VHH3-S9": "AAISSG...GSTYY",  # IGHV3S55*01
    "VHH3-S10": "AAISSG...GSTYY",  # IGHV3S56*01
    "VHH3-S11": "AAISSG...GSTYY",  # IGHV3S57*01
    "VHH3-S15": "AAISSG...GSTYY",  # IGHV3S67*01
    "vhh3-S1": "AAITSG...GSTNY",  # IGHV3S53*01
}


@pytest.mark.parametrize("gene_id", sorted(IMGT_ALPACA_CDR2_WINDOW))
def test_alpaca_imgt_mapping_matches_the_imgt_gapped_alleles(gene_id):
    v = germline(gene_id, Scheme.IMGT, Organism.VICUGNA_PACOS)
    positions = {p: residue for (p, insertion), residue in v.residues if not insertion}
    assert "".join(positions.get(p, ".") for p in range(54, 68)) == IMGT_ALPACA_CDR2_WINDOW[gene_id]


# riot's IMGT mappings against the IMGT-gapped OGRDB germline sets (profile_alignment/data/ogrdb_gapped, local and git-ignored, so
# the test is skipped when absent). Mouse exceptions, see docs/validation/mapping_provenance_and_imgt_validation.md part 4:
# IGHV-MJAE and IGHV-NTLL (OGRDB is the outlier: FR2 left ungapped / an extra FR3 gap; IMGT's own data backs riot, PLAN D24). IGKV-3DQK and IGKV-7BE5 were moved to
# OGRDB's FR1 gap placement (10 and 4-10) on 2026-12-01 (PLAN D23).
OGRDB_DIR = Path(__file__).resolve().parents[1] / "data" / "ogrdb_gapped"
OGRDB_MOUSE_KNOWN_DISAGREEMENTS = {"IGHV-MJAE", "IGHV-NTLL"}


@pytest.mark.skipif(
    not OGRDB_DIR.exists(), reason="local OGRDB gapped data not present (profile_alignment/data, git-ignored)"
)
@pytest.mark.parametrize(
    "organism, known",
    [(Organism.HOMO_SAPIENS, set()), (Organism.MUS_MUSCULUS, OGRDB_MOUSE_KNOWN_DISAGREEMENTS)],
)
def test_imgt_mappings_agree_with_the_ogrdb_gapped_sets(organism, known):
    pytest.importorskip("Bio")
    from profile_alignment.eval.validate_ogrdb import (
        validate,  # pylint: disable=import-outside-toplevel
    )

    result = validate(organism, OGRDB_DIR, with_hmm=False)
    assert not result.unmatched
    assert result.inconsistent_ogrdb == 0
    assert {g.gene for g in result.genes if g.mapping} == known


IMGT_GENEDB = (
    Path(__file__).resolve().parents[1] / "data" / "imgt" / "genedb" / "IMGTGENEDB-AA-WithGaps-F+ORF+inframeP.fasta"
)


@pytest.mark.skipif(
    not IMGT_GENEDB.exists(), reason="local IMGT/GENE-DB data not present (profile_alignment/data, git-ignored)"
)
@pytest.mark.parametrize(
    "organism, minimum", [(Organism.HOMO_SAPIENS, 300), (Organism.MUS_MUSCULUS, 550), (Organism.VICUGNA_PACOS, 70)]
)
def test_imgt_mappings_and_hmm_agree_with_the_imgt_genedb_v_regions(organism, minimum):
    # IMGT's own gapped V-REGIONs (additional to the OGRDB check): riot's mapping and the HMM agree for every matched gene,
    # including mouse IGHV-MJAE (= IGHV1-18-92*01, gapped 44-45), where OGRDB is the outlier
    from profile_alignment.eval.validate_imgt_genedb import (
        validate,  # pylint: disable=import-outside-toplevel
    )

    rows, _, _ = validate(organism)
    assert len(rows) >= minimum
    assert [r[0] for r in rows if r[2] or r[3]] == []


# ---------------------------------------------------------------------------------------------------------------------
# strict_scheme_alignment (NGS case IMGT-6: a read with no SSW J alignment)

NGS_NO_J = "EIVLTQSPGTLSLSPGERATLSCRASQSVSRTYLTSSRQRPGQAPRLLLFGASSRATGIPDTFSGGGSGTDFTLTINRLEPEDFAVYYCQHYGSSPHFWPGGQAGDQ"
NGS_WEAK_J = "GGSLRLSCAASGFTFSSYSMNWVRQAPGKGLEWVSSISSSSSYIYYADSVKGRFTISRDNAKNSLYLQMNSLRAEDTAVYYCARDGTLLTTGAREPWSPSPQ"


def _numbered(query: str, strict: bool):
    from riot_na.airr.airr_builder_aa import (
        AirrBuilderAA,  # pylint: disable=import-outside-toplevel
    )
    from riot_na.api.domain_numbering import (
        number_domain_aa,  # pylint: disable=import-outside-toplevel
    )
    from riot_na.api.riot_numbering import (
        create_riot_aa,  # pylint: disable=import-outside-toplevel
    )
    from riot_na.data.model import (
        AirrRearrangementEntryAA,  # pylint: disable=import-outside-toplevel
    )

    alignments = create_riot_aa().vjc_aligner_aa.produce_aa_alignments(query, extend_equal_score=True)
    aligner = ProfileSchemeAligner(params=ProfileParams(strict_scheme_alignment=strict))
    entry = AirrRearrangementEntryAA(sequence_header="x", sequence_aa=query, numbering_scheme="imgt")
    result = number_domain_aa(AirrBuilderAA(entry), alignments, aligner, Scheme.IMGT, True, None)
    return alignments, aligner, result.scheme_residue_mapping


def test_strict_scheme_alignment_without_j_numbers_only_the_v_alignment():
    alignments, aligner, mapping = _numbered(NGS_NO_J, strict=True)
    assert alignments.j is None
    v = alignments.v
    end = v.q_end + len(v.t_seq) - v.t_end  # where the V germline would end
    assert aligner.window(alignments) == (max(0, v.q_start - v.t_start), end)
    assert end < len(NGS_NO_J) - 5  # the junk after the V gene is not numbered
    assert "".join(mapping.values()) == NGS_NO_J[:end]


def test_strict_scheme_alignment_with_j_ends_at_the_j_alignment():
    alignments, aligner, mapping = _numbered(NGS_WEAK_J, strict=True)
    assert alignments.j is not None
    v, j = alignments.v, alignments.j
    end = v.q_end + j.q_end + len(j.t_seq) - j.t_end  # where the J germline would end
    assert aligner.window(alignments) == (max(0, v.q_start - v.t_start), min(len(NGS_WEAK_J), end))
    assert len(mapping) == min(len(NGS_WEAK_J), end)


def test_default_window_is_unchanged_by_the_strict_parameter_being_off():
    alignments, _, mapping = _numbered(NGS_NO_J, strict=False)
    assert len(mapping) == len(NGS_NO_J)  # the whole query is numbered, as before
