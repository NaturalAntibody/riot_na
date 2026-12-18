"""
Numbering (IMGT, EU or Kabat) of a single C domain (CH1, H-CH2, CH2, CH3, CH4, CL) found by the C domain aligner.

IMGT, all species (human, mouse, alpaca): the domain is aligned to the IMGT C domain targets of its species and domain type
(the targets of c_domains.tsv that have a scheme mapping, scheme_mappings/<species>/imgt/c_domain_scheme_mapping.csv, built
from the IMGT gapped strings) and placed on the IMGT C-DOMAIN positions with the cigar of the best target. A domain of any
isotype is therefore numbered on a domain of its own isotype.

EU and Kabat (human only; defined on human sequences): the domain is aligned to the matching domain of a reference gene
that has such a scheme mapping (human IGHG1 for heavy chain domains, IGKC and IGLC1 for light chains; the same positions the
whole gene numbering assigns to other isotypes, see README, "Constant region numbering"). The alignment to the domain slice
of the reference gene is placed on the scheme with the whole gene mapping, so numbering is identical to numbering the whole
constant region. Other species are not numbered in these schemes.
"""

import csv
from dataclasses import dataclass, replace
from functools import cache
from pathlib import Path
from typing import Optional

from riot_na.alignment.gene_aligner import GeneAlignerAA
from riot_na.alignment.params import DEFAULT_ALIGNER_PARAMS, AlignerParams
from riot_na.common.fasta import parse_fasta
from riot_na.config import GENE_DB_DIR
from riot_na.data.model import (
    AlignmentEntryAA,
    AlignmentString,
    ChainType,
    CScheme,
    GeneAA,
    Locus,
    Organism,
)
from riot_na.data.scheme_definitions import IMGT_C_DOMAIN_POSITIONS
from riot_na.schemes.profile.c_domain_model import DOMAIN_OF_LABEL, number_with_profile
from riot_na.schemes.scheme_alignment import (
    SchemeAligner,
    c_scheme_alignment,
    fix_imgt_c_numbering,
    get_lower_hinge_anchors,
    get_positional_scheme_mapping,
    get_scheme_residue_mapping,
    produce_c_numbering,
    produce_numbering,
)

REFERENCE_GENES = {Locus.IGH: "IGHG1", Locus.IGK: "IGKC", Locus.IGL: "IGLC1"}
# IMGT labels of heavy chain domains by the reference domain they are numbered on
HEAVY_REFERENCE_DOMAIN = {
    "CH1": "CH1",
    "H-CH2": "H-CH2",
    "CH2": "CH2",
    "CH3": "CH3",
    "CH3-CHS": "CH3",
    "CH4": "CH3",
    "CH4-CHS": "CH3",
}


@dataclass(frozen=True)
class ReferenceDomain:
    gene_id: str
    locus: Locus
    sequence: str  # whole reference gene
    start: int  # domain slice of the gene
    end: int


@cache
def _reference_domains(db_dir: Path) -> dict[tuple[Locus, str], ReferenceDomain]:
    """Domain slices of the human reference genes, keyed by locus and reference domain (CH1, H-CH2, CH2, CH3, C-REGION)."""
    genes_dir = db_dir / "gene_db" / "aa_genes_deduplicated" / "c_genes" / Organism.HOMO_SAPIENS.value
    result: dict[tuple[Locus, str], ReferenceDomain] = {}

    for locus, gene_id in REFERENCE_GENES.items():
        sequences = {
            record.description.split("\t")[0]: record.seq
            for record in parse_fasta(genes_dir / f"{locus.value.lower()}.fasta")
        }
        sequence = sequences[gene_id]
        if locus != Locus.IGH:
            result[(locus, "C-REGION")] = ReferenceDomain(gene_id, locus, sequence, 0, len(sequence))
            continue

        # domain boundaries from the IMGT domain records of the reference gene
        records = {}
        with (db_dir / "imgt_db" / "human" / "c_domains.tsv").open(encoding="utf-8") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                if f"{gene_id}*01" in row["names"].split(","):
                    records[row["label"]] = row["sequence"]
        ch1_end = len(records["CH1"])
        ch2_start = sequence.find(records["CH2"])
        ch3_start = sequence.find(records["CH3-CHS"][:20])
        assert sequence.startswith(records["CH1"]) and ch2_start > 0 and ch3_start > 0, "reference domains not found"
        result[(locus, "CH1")] = ReferenceDomain(gene_id, locus, sequence, 0, ch1_end)
        result[(locus, "H-CH2")] = ReferenceDomain(gene_id, locus, sequence, ch1_end, ch3_start)
        result[(locus, "CH2")] = ReferenceDomain(gene_id, locus, sequence, ch2_start, ch3_start)
        result[(locus, "CH3")] = ReferenceDomain(gene_id, locus, sequence, ch3_start, len(sequence))
    return result


@dataclass(frozen=True)
class MappedTarget:
    """C domain target with its IMGT scheme cigar (c_domain_scheme_mapping.csv)."""

    gene_id: str
    domain: str  # CH1, CH2, CH3 or CL: prefix of the IMGT positions
    sequence: str
    cigar: str


@cache
def _mapped_targets(db_dir: Path, species: Organism) -> dict[tuple[Locus, str], list[MappedTarget]]:
    """IMGT mapped targets of a species by locus and domain (CH1, CH2, CH3, CL); empty if it has no mapping file."""
    path = db_dir / "scheme_mappings" / species.value / CScheme.IMGT.value / "c_domain_scheme_mapping.csv"
    targets: dict[tuple[Locus, str], list[MappedTarget]] = {}
    if not path.exists():
        return targets
    with path.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            domain = DOMAIN_OF_LABEL.get(row["label"])
            if domain is not None:
                locus = Locus[row["gene_id"][:3]]
                targets.setdefault((locus, domain), []).append(
                    MappedTarget(row["gene_id"], domain, row["sequence"], row["scheme_cigar"])
                )
    return targets


class CDomainNumberer:
    """IMGT numbering of single C domains on the reference gene domains."""

    def __init__(
        self,
        scheme_aligner: SchemeAligner,
        db_dir: Path = GENE_DB_DIR,
        params: AlignerParams = DEFAULT_ALIGNER_PARAMS,
        use_profile: bool = False,
    ) -> None:
        """use_profile: number IMGT C domains with the profile HMMs (riot_na.schemes.profile.c_domain_model)."""
        self.scheme_aligner = scheme_aligner
        self.use_profile = use_profile
        self._params = params
        self._target_aligners: dict[tuple[Organism, Locus, str], Optional[GeneAlignerAA]] = {}
        self.db_dir = Path(db_dir)
        gene_params = params.c_domain_aa
        # reference domain slices are aligned directly (align_to_genes), without prefiltering and thresholds
        self._aligners: dict[tuple[Locus, str], GeneAlignerAA] = {}
        for key, reference in _reference_domains(self.db_dir).items():
            gene = GeneAA(
                name=f"{reference.gene_id}:{key[1]}",
                species=Organism.HOMO_SAPIENS,
                locus=reference.locus,
                sequence=reference.sequence[reference.start : reference.end],
            )
            self._aligners[key] = GeneAlignerAA(
                [gene],
                kmer_size=gene_params.prefiltering.kmer_size,
                distance_threshold=gene_params.prefiltering.distance_threshold,
                top_n=gene_params.prefiltering.top_n,
                modulo_n=gene_params.prefiltering.modulo_n,
                ssw_params=gene_params.aligner,
            )

    def number(  # pylint: disable=too-many-arguments
        self,
        query: str,
        aligned: tuple[int, int],
        species: Organism,
        locus: Locus,
        label: str,
        c_scheme: CScheme = CScheme.IMGT,
    ) -> Optional[tuple[dict[str, str], dict[int, str]]]:
        """
        Residue mapping in the C scheme (IMGT: CH2_1, CH2_2, ...; EU: 118, ...) and positional mapping (relative to
        the query) of the C domain in query, found by the aligner at query[aligned[0]:aligned[1]]. None if the domain
        has no reference, is not alignable to it, or the scheme has no mapping for it.

        IMGT with the profile engine: the profile HMM of the domain type decodes the whole query (residues around the
        domain are free flanks), for any species. IMGT with the SSW engine: the aligned part is aligned to the IMGT
        targets of the species and domain type (any species with a mapping file). EU and Kabat: aligned to the human
        reference gene domain, human domains only.
        """
        if self.use_profile and c_scheme == CScheme.IMGT:
            return number_with_profile(query, label, self.db_dir)
        if c_scheme == CScheme.IMGT:
            numbered = self._number_by_targets(query[aligned[0] : aligned[1]], species, locus, label)
            if numbered is None:
                return None
            return numbered[0], {position + aligned[0]: key for position, key in numbered[1].items()}
        numbered = self._number_by_reference(query[aligned[0] : aligned[1]], species, locus, label, c_scheme)
        if numbered is None:
            return None
        residue_mapping, positional_mapping = numbered
        return residue_mapping, {position + aligned[0]: key for position, key in positional_mapping.items()}

    def _number_by_reference(
        self, domain_query: str, species: Organism, locus: Locus, label: str, c_scheme: CScheme
    ) -> Optional[tuple[dict[str, str], dict[int, str]]]:
        """Numbering by alignment to the reference gene domain, positional mapping relative to domain_query."""
        if species != Organism.HOMO_SAPIENS:
            return None
        reference_label = HEAVY_REFERENCE_DOMAIN.get(label) if locus == Locus.IGH else label
        key = (locus, reference_label or "")
        reference = _reference_domains(self.db_dir).get(key)
        if reference is None:
            return None

        aligner = self._aligners[key]
        alignment = aligner.align_to_genes(domain_query, [f"{reference.gene_id}:{key[1]}"])
        if not alignment:
            return None
        alignment_entry: AlignmentEntryAA = alignment[0]
        # alignment to the whole reference gene
        alignment_entry = replace(
            alignment_entry,
            target_id=reference.gene_id,
            t_start=alignment_entry.t_start + reference.start,
            t_end=alignment_entry.t_end + reference.start,
            t_seq=reference.sequence,
        )

        mapping = self.scheme_aligner.c_scheme_mapping_facades[c_scheme].get_mapping(species, reference.gene_id)
        if mapping is None:
            return None
        chain_type = ChainType.from_locus(locus)
        anchors = None
        if key[1] == "H-CH2":
            anchors = get_lower_hinge_anchors(
                self.scheme_aligner.c_scheme_mapping_facades[CScheme.EU].get_mapping(species, reference.gene_id),
                chain_type,
            )
        scheme_alignment = c_scheme_alignment(alignment_entry, mapping, c_scheme, 0, anchors)
        residue_mapping = produce_c_numbering(domain_query, scheme_alignment, c_scheme, chain_type)
        if not residue_mapping:
            return None
        return residue_mapping, get_positional_scheme_mapping(residue_mapping, scheme_alignment.q_start)

    def _target_aligner(self, species: Organism, locus: Locus, domain: str) -> Optional[GeneAlignerAA]:
        key = (species, locus, domain)
        if key not in self._target_aligners:
            targets = _mapped_targets(self.db_dir, species).get((locus, domain))
            if not targets:
                self._target_aligners[key] = None
            else:
                gene_params = self._params.c_domain_aa
                genes = [GeneAA(name=t.gene_id, species=species, locus=locus, sequence=t.sequence) for t in targets]
                self._target_aligners[key] = GeneAlignerAA(
                    genes,
                    kmer_size=gene_params.prefiltering.kmer_size,
                    distance_threshold=gene_params.prefiltering.distance_threshold,
                    top_n=gene_params.prefiltering.top_n,
                    modulo_n=gene_params.prefiltering.modulo_n,
                    ssw_params=gene_params.aligner,
                )
        return self._target_aligners[key]

    def _number_by_targets(
        self, domain_query: str, species: Organism, locus: Locus, label: str
    ) -> Optional[tuple[dict[str, str], dict[int, str]]]:
        """IMGT numbering from the alignment to the best scoring IMGT target of the domain type, positions relative to domain_query."""
        domain = DOMAIN_OF_LABEL.get(label)
        aligner = self._target_aligner(species, locus, domain) if domain else None
        if domain is None or aligner is None:
            return None
        targets = {t.gene_id: t for t in _mapped_targets(self.db_dir, species)[(locus, domain)]}
        alignments = aligner.align_to_genes(domain_query, list(targets))
        if not alignments:
            return None
        best = max(alignments, key=lambda a: a.alignment_score or 0)
        target = targets[best.target_id.split("|")[-1]]
        scheme_alignment = c_scheme_alignment(best, AlignmentString(target.cigar), CScheme.IMGT)
        positions = [f"{domain}_{position}" for position in IMGT_C_DOMAIN_POSITIONS]
        numbering = produce_numbering(domain_query, scheme_alignment.alignment_str, scheme_alignment.q_start)
        residue_mapping = get_scheme_residue_mapping(fix_imgt_c_numbering(numbering, positions), positions)
        if not residue_mapping:
            return None
        return residue_mapping, get_positional_scheme_mapping(residue_mapping, scheme_alignment.q_start)
