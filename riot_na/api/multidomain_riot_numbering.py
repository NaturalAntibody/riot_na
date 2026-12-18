from pathlib import Path
from typing import Optional

from cachetools import cached

from riot_na.airr.airr_builder import AirrBuilder
from riot_na.airr.airr_builder_aa import AirrBuilderAA
from riot_na.alignment.aa_gene_alignments import (
    VJCAlignmentTranslatorAA,
    create_vjc_alignment_translator_aa,
)
from riot_na.alignment.c_domain_aligner import (
    CDomainAligner,
    CDomainSegmentAligner,
    create_c_domain_aligner,
)
from riot_na.alignment.params import (
    DEFAULT_ALIGNER_PARAMS,
    AlignerParams,
    warn_c_genes_organism,
)
from riot_na.alignment.segment_aa_gene_alignments import (
    SegmentVJCAlignerAA,
    create_segment_vjc_aligner_aa,
)
from riot_na.alignment.segment_nt_gene_alignments import (
    SegmentVDJCAlignerNT,
    create_segment_vdjc_aligner_nt,
)
from riot_na.api.c_domain_entries import (
    build_c_domain_entry,
    c_domain_segments,
    v_segment_end,
)
from riot_na.api.domain_numbering import number_domain_aa, number_domain_nt
from riot_na.config import GENE_DB_DIR
from riot_na.data.model import (
    CDomainAlignerType,
    CScheme,
    Organism,
    Scheme,
    SchemeNumberingEngine,
    SegmentedAirrRearrangementEntryAA,
    SegmentedAirrRearrangementEntryNT,
)
from riot_na.schemes.c_domain_numbering import CDomainNumberer
from riot_na.schemes.scheme_aligner_factory import create_scheme_aligner
from riot_na.schemes.scheme_alignment import SchemeAligner


class MultidomainRiotNumberingNT:
    def __init__(
        self,
        segment_vdjc_aligner_nt: SegmentVDJCAlignerNT,
        vjc_alignment_translator_aa: VJCAlignmentTranslatorAA,
        scheme_aligner: SchemeAligner,
    ):
        self.segment_vdjc_aligner = segment_vdjc_aligner_nt
        self.vjc_alignment_translator_aa = vjc_alignment_translator_aa
        self.scheme_aligner = scheme_aligner

    def run_on_sequence(
        self,
        header: str,
        query_sequence: str,
        scheme: Scheme = Scheme.IMGT,
        extend_alignment: bool = True,
        *,
        c_scheme: Optional[CScheme] = None,
    ) -> list[SegmentedAirrRearrangementEntryNT]:
        """
        Align and number all domains of a multiple domain nucleotide sequence.

        Parameters:
        -----------
        - header : Fasta sequence header, usually this is simply sequence ID.
        - query_sequence : Nucleotide sequence to number.
        - scheme : Which numbering scheme to use (default IMGT).
        - extend_alignment: Include the unaligned beginning (V gene) and end (J gene) of the query in the numbering.
        The nucleotide alignments are not changed: the extension is done after translation, on the amino acid
        alignments, and covers only the part of the query aligned on the nucleotide level. Beware that those query
        fragments are not truly a part of alignment and are shown only for convenience!
        - c_scheme : Numbering scheme of the constant region (eu, kabat or imgt). Only human IGHG1-4, IGKC and IGLC
        constant regions are numbered, EU numbering is not defined for IGLC. By default constant region is not numbered.

        Returns:
        -----------
        SegmentedAirrRearrangementEntryNT object of every domain with alignment results (Extended AIRR format) and
        the domain position in the query sequence. A single entry without alignments if no domain is found.
        If the domains are found on the opposite strand, the query is reverse complemented, as in single domain
        numbering: query_sequence is the reverse complemented query, segment positions refer to it and rev_comp is True.
        """
        query_sequence = query_sequence.upper().replace("U", "T")

        domains = self.segment_vdjc_aligner.produce_nt_alignments(query_sequence)
        if not domains:
            rearrangement = SegmentedAirrRearrangementEntryNT(
                sequence_header=header, sequence="", numbering_scheme=scheme.value, query_sequence=query_sequence
            )
            return [AirrBuilder(rearrangement).build()]

        results = []
        for domain in domains:
            # Domain sequence might have been reverse complemented during V alignment.
            sequence = domain.alignments.v.q_seq if domain.alignments.v else ""
            rearrangement = SegmentedAirrRearrangementEntryNT(
                sequence_header=header,
                sequence=sequence,
                numbering_scheme=scheme.value,
                query_sequence=domain.query,
                segment_start=domain.segment_start + 1,
                segment_end=domain.segment_end,
            )
            results.append(
                number_domain_nt(
                    AirrBuilder(rearrangement),
                    domain.alignments,
                    self.vjc_alignment_translator_aa,
                    self.scheme_aligner,
                    scheme,
                    extend_alignment,
                    c_scheme,
                )
            )
        return results


class MultidomainRiotNumberingAA:
    def __init__(
        self,
        segment_vjc_aligner_aa: SegmentVJCAlignerAA,
        scheme_aligner: SchemeAligner,
        c_domain_aligner: Optional[CDomainAligner | CDomainSegmentAligner] = None,
        c_domain_numberer: Optional[CDomainNumberer] = None,
    ):
        self.segment_vjc_aligner_aa = segment_vjc_aligner_aa
        self.scheme_aligner = scheme_aligner
        # set when the C domains are aligned one by one (CH1, CH2, ...), then the V domains have no C alignment
        self.c_domain_aligner = c_domain_aligner
        self.c_domain_numberer = c_domain_numberer

    def run_on_sequence(
        self,
        header: str,
        query_sequence: str,
        scheme: Scheme = Scheme.IMGT,
        extend_alignment: bool = True,
        *,
        c_scheme: Optional[CScheme] = None,
    ) -> list[SegmentedAirrRearrangementEntryAA]:
        """
        Align and number all domains of a multiple domain amino acid sequence.

        Parameters:
        -----------
        - header : Fasta sequence header, usually this is simply sequence ID.
        - query_sequence : Amino acid sequence to number.
        - scheme : Which numbering scheme to use (default IMGT).
        - extend_alignment: RIOT uses Striped Smith-Waterman local alignemtn algorithm.
        Due to that, if query sequence has too many differences (due to mutations or other reasons)
        to the germline sequence at 5' or / and 3' ends the result may not show that part of the gene.
        This option appends missing amino acids, so the result covers full gene sequence. Beware that
        those query fragments are not truly a part of alignemnt and are shown only for convenience!
        For alpaca ighJ-5, which lacks the last S of other J genes, a following S in the query is added as well.
        Before that, of the equal-score optimal V and J alignments the one reaching furthest towards the germline
        start (V) / end (J) is taken, so those residues are aligned (with insertions if needed) instead of forced.
        - c_scheme : Numbering scheme of the constant region (eu, kabat or imgt). Only human IGHG1-4, IGKC and IGLC
        constant regions are numbered, EU numbering is not defined for IGLC. By default constant region is not numbered.

        Returns:
        -----------
        SegmentedAirrRearrangementEntryAA object of every domain with alignment results (Extended AIRR format) and
        the domain position in the query sequence. A single entry without alignments if no domain is found.
        """
        query_sequence = query_sequence.upper()

        domains = self.segment_vjc_aligner_aa.produce_aa_alignments(query_sequence, extend_equal_score=extend_alignment)
        c_domains = self.c_domain_aligner.align(query_sequence) if self.c_domain_aligner else []
        if self.c_domain_aligner:
            return self._number_v_and_c_domains(
                header, query_sequence, domains, c_domains, scheme, extend_alignment, c_scheme
            )
        if not domains:
            rearrangement = SegmentedAirrRearrangementEntryAA(
                sequence_header=header,
                sequence_aa=query_sequence,
                numbering_scheme=scheme.value,
                query_sequence=query_sequence,
            )
            return [AirrBuilderAA(rearrangement).build()]

        results = []
        for domain in domains:
            sequence_aa = domain.query[domain.segment_start : domain.segment_end]
            rearrangement = SegmentedAirrRearrangementEntryAA(
                sequence_header=header,
                sequence_aa=sequence_aa,
                numbering_scheme=scheme.value,
                query_sequence=domain.query,
                segment_start=domain.segment_start + 1,
                segment_end=domain.segment_end,
            )
            results.append(
                number_domain_aa(
                    AirrBuilderAA(rearrangement),
                    domain.alignments,
                    self.scheme_aligner,
                    scheme,
                    extend_alignment,
                    c_scheme,
                )
            )
        return results

    def _number_v_and_c_domains(  # pylint: disable=too-many-arguments,too-many-locals
        self,
        header: str,
        query_sequence: str,
        domains: list,
        c_domains: list,
        scheme: Scheme,
        extend_alignment: bool,
        c_scheme: Optional[CScheme],
    ) -> list[SegmentedAirrRearrangementEntryAA]:
        """Entries of all V and all C domains of the query, sorted by position."""
        entries: list[SegmentedAirrRearrangementEntryAA] = []
        v_ends = [v_segment_end(domain, c_domains) for domain in domains]
        for domain, end in zip(domains, v_ends):
            rearrangement = SegmentedAirrRearrangementEntryAA(
                sequence_header=header,
                sequence_aa=domain.query[domain.segment_start : end],
                numbering_scheme=scheme.value,
                query_sequence=domain.query,
                segment_start=domain.segment_start + 1,
                segment_end=end,
                domain_type="V",
            )
            entries.append(
                number_domain_aa(
                    AirrBuilderAA(rearrangement), domain.alignments, self.scheme_aligner, scheme, extend_alignment, None
                )
            )

        c_segments = c_domain_segments(c_domains, [d.segment_start for d in domains], v_ends, len(query_sequence))
        for c_domain, segment in zip(c_domains, c_segments):
            entries.append(
                build_c_domain_entry(
                    header, query_sequence, c_domain, segment, scheme, c_scheme, self.c_domain_numberer
                )
            )

        if not entries:
            rearrangement = SegmentedAirrRearrangementEntryAA(
                sequence_header=header,
                sequence_aa=query_sequence,
                numbering_scheme=scheme.value,
                query_sequence=query_sequence,
            )
            return [AirrBuilderAA(rearrangement).build()]
        return sorted(entries, key=lambda e: e.segment_start or 0)


def create_multidomain_riot_nt(
    allowed_species: Optional[tuple[Organism, ...]] = None,
    db_dir: Path = GENE_DB_DIR,
    c_genes_organism: Optional[Organism] = None,
    params: AlignerParams = DEFAULT_ALIGNER_PARAMS,
    scheme_numbering_engine: SchemeNumberingEngine = SchemeNumberingEngine.SSW,
) -> MultidomainRiotNumberingNT:
    """
    Factory function for creating MultidomainRiotNumberingNT object, which numbers all domains of multiple domain
    sequences.

    Parameters:
    -----------
    - allowed_species : Limit gene database to specified Organism tuple (default use all species - mouse, human and alpaca).
    - db_dir : Path to gene and scheme mappings database directory (default use embeded database).
    - c_genes_organism : Align constant regions to C germlines of this organism only, for V alignments of any
    species. Default is to use C germlines of the species of the V alignment (mouse has none, so its constant regions
    are not aligned). Useful e.g. for humanization analysis. Constant regions of another organism are less similar
    to the germlines, a warning is printed as the minimum sequence identity of C alignments may need lowering.
    - params : Thresholds and Smith-Waterman parameters of the gene aligners (default: the established RIOT settings,
    see riot_na.alignment.params). To change them pass a modified copy of DEFAULT_ALIGNER_PARAMS.
    - scheme_numbering_engine : Algorithm placing the aligned query on the numbering scheme: "ssw" (default, local
    Smith-Waterman alignment to the scheme germline, mirrors the indels of the pairwise alignment) or "profile"
    (glocal alignment of the whole domain to a profile HMM of the scheme, see the README).

    Returns:
    -----------
    MultidomainRiotNumberingNT object used for performing alignment and numbering.
    """
    warn_c_genes_organism(c_genes_organism, params)
    segment_vdjc_aligner_nt = create_segment_vdjc_aligner_nt(
        allowed_species=allowed_species, db_dir=db_dir, c_genes_organism=c_genes_organism, params=params
    )
    vjc_alignment_translator_aa = create_vjc_alignment_translator_aa(
        allowed_species=allowed_species, db_dir=db_dir, c_genes_organism=c_genes_organism, params=params
    )
    scheme_aligner = create_scheme_aligner(scheme_numbering_engine, allowed_species=allowed_species, db_dir=db_dir)
    return MultidomainRiotNumberingNT(segment_vdjc_aligner_nt, vjc_alignment_translator_aa, scheme_aligner)


def create_multidomain_riot_aa(
    allowed_species: Optional[tuple[Organism, ...]] = None,
    db_dir: Path = GENE_DB_DIR,
    c_genes_organism: Optional[Organism] = None,
    params: AlignerParams = DEFAULT_ALIGNER_PARAMS,
    scheme_numbering_engine: SchemeNumberingEngine = SchemeNumberingEngine.SSW,
    c_domain_aligner: Optional[CDomainAlignerType] = CDomainAlignerType.ITERATIVE,
) -> MultidomainRiotNumberingAA:
    """
    Factory function for creating MultidomainRiotNumberingAA object, which numbers all domains of multiple domain
    sequences.

    Parameters:
    -----------
    - allowed_species : Limit gene database to specified Organism tuple (default use all species - mouse, human and alpaca).
    - db_dir : Path to gene and scheme mappings database directory (default use embeded database).
    - c_genes_organism : Align constant regions to C germlines of this organism only, for V alignments of any
    species. Default is to use C germlines of the species of the V alignment (mouse has none, so its constant regions
    are not aligned). Useful e.g. for humanization analysis. Constant regions of another organism are less similar
    to the germlines, a warning is printed as the minimum sequence identity of C alignments may need lowering.
    - params : Thresholds and Smith-Waterman parameters of the gene aligners (default: the established RIOT settings,
    see riot_na.alignment.params). To change them pass a modified copy of DEFAULT_ALIGNER_PARAMS.
    - scheme_numbering_engine : Algorithm placing the aligned query on the numbering scheme: "ssw" (default, local
    Smith-Waterman alignment to the scheme germline, mirrors the indels of the pairwise alignment) or "profile"
    (glocal alignment of the whole domain to a profile HMM of the scheme, see the README).
    - c_domain_aligner : how constant regions are aligned. "iterative" (default) or "segment": every C domain (CH1, CH2,
    CH3, CL, ...) is aligned separately to the IMGT C domain database and the result has an entry for every V and every C
    domain (domain_type "V" / "C"), see the README. None: one whole C gene per V domain (the previous behaviour).

    Returns:
    -----------
    MultidomainRiotNumberingAA object used for performing alignment and numbering.
    """
    warn_c_genes_organism(c_genes_organism, params)
    segment_vjc_aligner_aa = create_segment_vjc_aligner_aa(
        allowed_species=allowed_species,
        db_dir=db_dir,
        c_genes_organism=c_genes_organism,
        params=params,
        align_c=c_domain_aligner is None,
    )
    scheme_aligner = create_scheme_aligner(scheme_numbering_engine, allowed_species=allowed_species, db_dir=db_dir)
    if c_domain_aligner is None:
        return MultidomainRiotNumberingAA(segment_vjc_aligner_aa, scheme_aligner)
    domain_aligner = create_c_domain_aligner(
        CDomainAlignerType(c_domain_aligner), allowed_species, db_dir, c_genes_organism, params
    )
    return MultidomainRiotNumberingAA(
        segment_vjc_aligner_aa,
        scheme_aligner,
        domain_aligner,
        CDomainNumberer(
            scheme_aligner,
            db_dir,
            params,
            use_profile=SchemeNumberingEngine(scheme_numbering_engine) == SchemeNumberingEngine.PROFILE,
        ),
    )


@cached({})
def get_or_create_multidomain_riot_nt(
    allowed_species: Optional[tuple[Organism, ...]] = None,
    db_dir: Path = GENE_DB_DIR,
    c_genes_organism: Optional[Organism] = None,
    params: AlignerParams = DEFAULT_ALIGNER_PARAMS,
    scheme_numbering_engine: SchemeNumberingEngine = SchemeNumberingEngine.SSW,
) -> MultidomainRiotNumberingNT:
    return create_multidomain_riot_nt(
        allowed_species=allowed_species,
        db_dir=db_dir,
        c_genes_organism=c_genes_organism,
        params=params,
        scheme_numbering_engine=scheme_numbering_engine,
    )


@cached({})
def get_or_create_multidomain_riot_aa(
    allowed_species: Optional[tuple[Organism, ...]] = None,
    db_dir: Path = GENE_DB_DIR,
    c_genes_organism: Optional[Organism] = None,
    params: AlignerParams = DEFAULT_ALIGNER_PARAMS,
    scheme_numbering_engine: SchemeNumberingEngine = SchemeNumberingEngine.SSW,
    c_domain_aligner: Optional[CDomainAlignerType] = CDomainAlignerType.ITERATIVE,
) -> MultidomainRiotNumberingAA:
    return create_multidomain_riot_aa(
        allowed_species=allowed_species,
        db_dir=db_dir,
        c_genes_organism=c_genes_organism,
        params=params,
        scheme_numbering_engine=scheme_numbering_engine,
        c_domain_aligner=c_domain_aligner,
    )
