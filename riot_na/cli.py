import time
from enum import Enum
from pathlib import Path
from typing import Any, Optional, Type

import click
import psutil

from riot_na.api.api_mp import run_on_file_mp
from riot_na.api.multidomain_riot_numbering import (
    create_multidomain_riot_aa,
    create_multidomain_riot_nt,
)
from riot_na.api.riot_numbering import create_riot_aa, create_riot_nt
from riot_na.common.io import write_airr_iter_to_csv
from riot_na.config import GENE_DB_DIR
from riot_na.data.model import (
    AirrRearrangementEntry_co,
    AirrRearrangementEntryAA,
    AirrRearrangementEntryNT,
    CDomainAlignerType,
    CScheme,
    InputType,
    Organism,
    Scheme,
    SchemeNumberingEngine,
    SegmentedAirrRearrangementEntryAA,
    SegmentedAirrRearrangementEntryNT,
)


class EnumChoice(click.ParamType):
    """Choice of an enum member, given by its name or value in any case (e.g. ``HOMO_SAPIENS``, ``human``, ``Human``)."""

    name = "choice"

    def __init__(self, enum: Type[Enum]) -> None:
        self.enum = enum

    def get_metavar(self, param: click.Parameter, ctx: Optional[click.Context] = None) -> str:
        return "[" + "|".join(member.name for member in self.enum) + "]"

    def convert(self, value: Any, param: Optional[click.Parameter], ctx: Optional[click.Context]) -> Enum:
        if isinstance(value, self.enum):
            return value
        key = str(value).lower()
        for member in self.enum:
            if key in (member.name.lower(), str(member.value).lower()):
                return member
        choices = ", ".join(f"{member.name} ({member.value})" for member in self.enum)
        return self.fail(f"{value!r} is not one of {choices}.", param, ctx)


def _write_or_print(
    output_file: Optional[Path], record_type: Type[AirrRearrangementEntry_co], results: list[AirrRearrangementEntry_co]
) -> None:
    if output_file:
        write_airr_iter_to_csv(output_file, record_type, results)
    else:
        for result in results:
            print(result.__dict__)


@click.command()
@click.option("-f", "--input-file", type=Path, help="Path to input FASTA file.")
@click.option("-s", "--sequence", type=str, help="Input sequence file.")
@click.option("-o", "--output-file", type=Path, help="Path to output CSV file. If not specified, stdout is used.")
@click.option(
    "--scheme",
    type=EnumChoice(Scheme),
    default=Scheme.IMGT,
    help="Which numbering scheme should be used: imgt, kabat, chothia, martin. Default IMGT",
)
@click.option(
    "--scheme-numbering-engine",
    type=EnumChoice(SchemeNumberingEngine),
    default=SchemeNumberingEngine.SSW,
    help=(
        "Algorithm placing the aligned sequence on the numbering scheme: ssw (default; local Smith-Waterman alignment "
        "to the scheme germline, indels mirror the pairwise alignment) or profile (glocal alignment of the whole "
        "domain to a profile HMM of the scheme; better generalisation and structural fidelity, does not trim the "
        "sequence ends)."
    ),
)
@click.option(
    "--c-scheme",
    type=EnumChoice(CScheme),
    default=None,
    help=(
        "Numbering scheme of the constant region: eu, kabat, imgt. Only human IGHG1-4, IGKC and IGLC constant regions "
        "are numbered, EU numbering is not defined for IGLC. Default no constant region numbering."
    ),
)
@click.option(
    "--species",
    type=EnumChoice(Organism),
    default=None,
    help="Which species germline sequences should be used. Default is all species.",
)
@click.option(
    "--c-genes-species",
    type=EnumChoice(Organism),
    default=None,
    help=(
        "Align constant regions only to C germlines of this species, whatever the species of the variable region. "
        "Useful e.g. for humanization analysis. "
        "Default is C germlines of the species of the variable region (none for mouse)."
    ),
)
@click.option(
    "--input-type",
    type=EnumChoice(InputType),
    default=InputType.NT,
    help="What kind of sequences are provided on input. Default is nucleotide sequences.",
)
@click.option(
    "-p",
    "--ncpu",
    type=int,
    default=psutil.cpu_count(logical=False),
    help="Number of parallel processes to use. Default is number of physical cores.",
)
@click.option(
    "-e",
    "--extend_alignment",
    type=bool,
    default=False,
    help=(
        "Include unaligned beginning and end of the query sequence in numbering. "
        "Works for amino acid and nucleotide sequences. For nucleotides the extension is done after translation, "
        "on the amino acid alignment."
    ),
)
@click.option(
    "--multiple-domains",
    type=bool,
    default=False,
    help=("Return all domains of multiple domain proteins."),
)
@click.option(
    "--c-domain-aligner",
    type=click.Choice(["iterative", "segment", "none"], case_sensitive=False),
    default=None,
    help=(
        "How constant regions are aligned with --multiple-domains (amino acid input): every C domain (CH1, CH2, CH3, "
        "CL, ...) is aligned separately to the IMGT C domain database and an entry is returned for every V and C "
        "domain. iterative (default): best domain, mask, repeat; segment: segment prefiltering; none: one whole C gene "
        "per V domain. Numbering of human C domains with --c-scheme."
    ),
)
@click.option(
    "--v-gene",
    type=str,
    default=None,
    help=(
        "Align to this exact V germline, e.g. IGHV3-7*01, instead of searching the germline database. "
        "Has to be used together with --j-gene. Amino acid input only."
    ),
)
@click.option(
    "--j-gene",
    type=str,
    default=None,
    help=(
        "Align to this exact J germline, e.g. IGHJ4*02, instead of searching the germline database. "
        "Has to be used together with --v-gene. Amino acid input only."
    ),
)
def run_riot(  # pylint: disable=too-many-arguments
    input_file: Optional[Path],
    sequence: Optional[str],
    output_file: Optional[Path],
    scheme: Scheme,
    scheme_numbering_engine: SchemeNumberingEngine,
    c_scheme: Optional[CScheme],
    species: Optional[Organism],
    c_genes_species: Optional[Organism],
    input_type: InputType,
    ncpu: int,
    extend_alignment: bool,
    multiple_domains: bool,
    c_domain_aligner: Optional[str],
    v_gene: Optional[str],
    j_gene: Optional[str],
):
    if v_gene or j_gene:
        if not (v_gene and j_gene):
            raise click.UsageError("Both --v-gene and --j-gene need to be specified.")
        if input_type != InputType.AA:
            raise click.UsageError("--v-gene and --j-gene are supported only for amino acid sequences.")
        if multiple_domains:
            raise click.UsageError("--v-gene and --j-gene cannot be used with --multiple-domains.")

    if (
        c_domain_aligner
        and c_domain_aligner.lower() != "none"
        and not (multiple_domains and input_type == InputType.AA)
    ):
        raise click.UsageError("--c-domain-aligner requires --multiple-domains and amino acid input.")
    # C domains are aligned one by one by default in amino acid multidomain mode
    c_domain_aligner_type = (
        None if (c_domain_aligner or "").lower() == "none" else CDomainAlignerType(c_domain_aligner or "iterative")
    )

    species_list = (species,) if species else None
    if input_file and input_file.exists():
        if not output_file:
            output_file = Path() / "numbering_result.csv"
        start = time.perf_counter()
        run_on_file_mp(
            GENE_DB_DIR,
            input_file,
            output_file,
            input_format="fasta",
            scheme=scheme,
            allowed_species=species_list,
            n_processes=ncpu,
            input_type=input_type,
            return_all_domains=multiple_domains,
            v_gene=v_gene,
            j_gene=j_gene,
            c_scheme=c_scheme,
            c_genes_organism=c_genes_species,
            scheme_numbering_engine=scheme_numbering_engine,
            c_domain_aligner=c_domain_aligner_type,
        )
        end = time.perf_counter()
        elapsed_time = end - start
        print("Execution time:", time.strftime("%H:%M:%S", time.gmtime(elapsed_time)))
    elif sequence:
        match input_type, multiple_domains:
            case InputType.NT, False:
                result_nt = create_riot_nt(
                    allowed_species=species_list,
                    db_dir=GENE_DB_DIR,
                    c_genes_organism=c_genes_species,
                    scheme_numbering_engine=scheme_numbering_engine,
                ).run_on_sequence(header="-", query_sequence=sequence, scheme=scheme, c_scheme=c_scheme)
                _write_or_print(output_file, AirrRearrangementEntryNT, [result_nt])
            case InputType.NT, True:
                results_nt = create_multidomain_riot_nt(
                    allowed_species=species_list,
                    db_dir=GENE_DB_DIR,
                    c_genes_organism=c_genes_species,
                    scheme_numbering_engine=scheme_numbering_engine,
                ).run_on_sequence(header="-", query_sequence=sequence, scheme=scheme, c_scheme=c_scheme)
                _write_or_print(output_file, SegmentedAirrRearrangementEntryNT, results_nt)
            case InputType.AA, False:
                result_aa = create_riot_aa(
                    allowed_species=species_list,
                    db_dir=GENE_DB_DIR,
                    c_genes_organism=c_genes_species,
                    scheme_numbering_engine=scheme_numbering_engine,
                ).run_on_sequence(
                    header="-",
                    query_sequence=sequence,
                    scheme=scheme,
                    extend_alignment=extend_alignment,
                    v_gene=v_gene,
                    j_gene=j_gene,
                    c_scheme=c_scheme,
                )
                _write_or_print(output_file, AirrRearrangementEntryAA, [result_aa])
            case InputType.AA, True:
                results_aa = create_multidomain_riot_aa(
                    allowed_species=species_list,
                    db_dir=GENE_DB_DIR,
                    c_genes_organism=c_genes_species,
                    scheme_numbering_engine=scheme_numbering_engine,
                    c_domain_aligner=c_domain_aligner_type,
                ).run_on_sequence(
                    header="-",
                    query_sequence=sequence,
                    scheme=scheme,
                    extend_alignment=extend_alignment,
                    c_scheme=c_scheme,
                )
                _write_or_print(output_file, SegmentedAirrRearrangementEntryAA, results_aa)

    else:
        print("Need to specify input sequence or FASTA file!")
