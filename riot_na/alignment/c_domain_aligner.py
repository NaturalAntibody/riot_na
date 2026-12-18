"""Alignment of the C domains of a query one by one (CH1, CH2, CH3, CL, ...).

Targets are single C domains from ``riot_na/databases/imgt_db/<species>/c_domains.tsv``. Genes with identical domain
sequences share one target; their names are in ``GeneAA.names``.
"""

import csv
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Optional, Sequence

from riot_na.alignment.gene_aligner import GeneAlignerAA
from riot_na.alignment.params import DEFAULT_ALIGNER_PARAMS, AlignerParams
from riot_na.alignment.segment_gene_aligner import SegmentGeneAlignerAA
from riot_na.config import GENE_DB_DIR
from riot_na.data.model import (
    DEFAULT_SPECIES,
    AlignmentEntryAA,
    CDomainAlignerType,
    GeneAA,
    Locus,
    Organism,
)

IMGT_DB_DIRNAME = "imgt_db"
C_DOMAINS_FILENAME = "c_domains.tsv"


@dataclass(frozen=True)
class CDomainAlignment:
    label: str  # IMGT label of the target domain, e.g. CH2
    names: tuple[str, ...]  # all genes with this exact domain sequence
    alignment: AlignmentEntryAA  # coordinates relative to the whole query


def read_c_domain_genes(species: Organism, db_dir: Path = GENE_DB_DIR) -> list[GeneAA]:
    path = Path(db_dir) / IMGT_DB_DIRNAME / _species_dirname(species) / C_DOMAINS_FILENAME
    assert path.exists(), f"C domain database {path} does not exist"
    genes = []
    with open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            gene_name = row["id"].split("|")[-1]
            genes.append(
                GeneAA(
                    name=gene_name,
                    species=species,
                    locus=Locus[row["locus"]],
                    sequence=row["sequence"],
                    names=tuple(row["names"].split(",")),
                )
            )
    return genes


def _species_dirname(species: Organism) -> str:
    return species.value


class CDomainAligner:
    """Finds all C domains in a query: best hit, mask it, repeat on the remainders on both sides."""

    def __init__(
        self, species: Sequence[Organism], db_dir: Path = GENE_DB_DIR, params: AlignerParams = DEFAULT_ALIGNER_PARAMS
    ) -> None:
        genes = [gene for sp in species for gene in read_c_domain_genes(sp, db_dir)]
        gene_params = params.c_domain_aa
        self.aligner = GeneAlignerAA(genes, **gene_params.kwargs(), ssw_params=gene_params.aligner)
        self.min_segment_length = gene_params.thresholds.min_internal_alignment_length or 1
        self._names = {f"{g.species.value}|{g.locus.value}|{g.name}": g.names or (g.name,) for g in genes}

    def align(self, query: str) -> list[CDomainAlignment]:
        """Domain alignments sorted by query position, coordinates relative to the query."""
        result: list[CDomainAlignment] = []
        self._align_segment(query, 0, len(query), result)
        return sorted(result, key=lambda d: d.alignment.q_start)

    def _align_segment(self, query: str, start: int, end: int, result: list[CDomainAlignment]) -> None:
        if end - start < self.min_segment_length:
            return
        best: Optional[AlignmentEntryAA] = self.aligner.align(query[start:end])
        if best is None:
            return
        shifted = replace(best, q_start=best.q_start + start, q_end=best.q_end + start, q_seq=query)
        label = best.target_id.rsplit(":", 1)[-1]
        names = self._names[f"{best.species.value}|{best.locus.value}|{best.target_id}"]
        result.append(CDomainAlignment(label=label, names=names, alignment=shifted))
        self._align_segment(query, start, shifted.q_start, result)
        self._align_segment(query, shifted.q_end, end, result)


class CDomainSegmentAligner:
    """
    Variant B: the segment prefiltering splits the query into candidate domain segments, each is aligned to its
    candidate domains. Overlapping hits are resolved greedily by E-value.
    """

    def __init__(
        self, species: Sequence[Organism], db_dir: Path = GENE_DB_DIR, params: AlignerParams = DEFAULT_ALIGNER_PARAMS
    ) -> None:
        genes = [gene for sp in species for gene in read_c_domain_genes(sp, db_dir)]
        gene_params = params.segment_c_domain_aa
        self.aligner = SegmentGeneAlignerAA(genes, **gene_params.kwargs(), ssw_params=gene_params.aligner)
        self._names = {f"{g.species.value}|{g.locus.value}|{g.name}": g.names or (g.name,) for g in genes}

    def align(self, query: str) -> list[CDomainAlignment]:
        prefiltered = self.aligner._prefilter(query)  # pylint: disable=protected-access
        hits: list[CDomainAlignment] = []
        for segment in prefiltered.segments:
            entries = self.aligner._align_segment_genes_aa(  # pylint: disable=protected-access
                segment, query[segment.segment_start : segment.segment_start + segment.segment_length]
            )
            if not entries:
                continue
            best = min(entries)
            shifted = replace(
                best,
                q_start=best.q_start + segment.segment_start,
                q_end=best.q_end + segment.segment_start,
                q_seq=query,
            )
            names = self._names[f"{best.species.value}|{best.locus.value}|{best.target_id}"]
            hits.append(CDomainAlignment(best.target_id.rsplit(":", 1)[-1], names, shifted))
        chosen: list[CDomainAlignment] = []
        for hit in sorted(hits, key=lambda h: h.alignment):
            a = hit.alignment
            if all(a.q_end <= c.alignment.q_start or a.q_start >= c.alignment.q_end for c in chosen):
                chosen.append(hit)
        return sorted(chosen, key=lambda d: d.alignment.q_start)


def create_c_domain_aligner(
    aligner_type: CDomainAlignerType,
    allowed_species: Optional[tuple[Organism, ...]] = None,
    db_dir: Path = GENE_DB_DIR,
    c_genes_organism: Optional[Organism] = None,
    params: AlignerParams = DEFAULT_ALIGNER_PARAMS,
) -> CDomainAligner | CDomainSegmentAligner:
    """
    C domain aligner of the requested type over the C domains of the allowed species (all species by default), or of
    c_genes_organism only.
    """
    species = (c_genes_organism,) if c_genes_organism else (allowed_species or DEFAULT_SPECIES)
    if aligner_type == CDomainAlignerType.SEGMENT:
        return CDomainSegmentAligner(species, db_dir, params)
    return CDomainAligner(species, db_dir, params)
