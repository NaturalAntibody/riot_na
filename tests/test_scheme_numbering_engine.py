import csv
from pathlib import Path

import pytest
from click.testing import CliRunner

from riot_na.api.api_mp import run_on_file_mp
from riot_na.api.multidomain_riot_numbering import (
    create_multidomain_riot_aa,
    create_multidomain_riot_nt,
    get_or_create_multidomain_riot_aa,
    get_or_create_multidomain_riot_nt,
)
from riot_na.api.riot_numbering import (
    create_riot_aa,
    create_riot_nt,
    get_or_create_riot_aa,
    get_or_create_riot_nt,
)
from riot_na.cli import run_riot
from riot_na.config import GENE_DB_DIR
from riot_na.data.model import InputType, Organism, Scheme, SchemeNumberingEngine
from riot_na.schemes.profile.aligner import ProfileSchemeAligner
from riot_na.schemes.scheme_aligner_factory import create_scheme_aligner
from riot_na.schemes.scheme_alignment import SchemeAligner

VH = "EVQLVESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAKDRGYTYGNFDHWGQGTLVTVSS"
VH_NT = (
    "GAGGTGCAGCTGGTGGAGTCTGGGGGAGGCTTGGTACAGCCTGGGGGGTCCCTGAGACTCTCCTGTGCAGCCTCTGGATTCACCTTTAGCAGCTATGCCATGAGC"
    "TGGGTCCGCCAGGCTCCAGGGAAGGGGCTGGAGTGGGTCTCAGCTATTAGTGGTAGTGGTGGTAGCACATACTACGCAGACTCCGTGAAGGGCCGGTTCACCATC"
    "TCCAGAGACAATTCCAAGAACACGCTGTATCTGCAAATGAACAGCCTGAGAGCCGAGGACACGGCCGTATATTACTGTGCGAAAGATAGGGGCTACACCTACGGC"
    "AACTTTGACCACTGGGGCCAGGGAACCCTGGTCACCGTCTCCTCA"
)
LINKER = "GGGGSGGGGSGGGGS"
PROFILE_CLASS = ProfileSchemeAligner


@pytest.mark.parametrize(
    "factory",
    [
        create_riot_aa,
        create_riot_nt,
        create_multidomain_riot_aa,
        create_multidomain_riot_nt,
        get_or_create_riot_aa,
        get_or_create_riot_nt,
        get_or_create_multidomain_riot_aa,
        get_or_create_multidomain_riot_nt,
    ],
)
def test_factories_select_the_scheme_aligner(factory):
    # when / then
    assert type(factory().scheme_aligner) is SchemeAligner
    assert type(factory(scheme_numbering_engine=SchemeNumberingEngine.SSW).scheme_aligner) is SchemeAligner
    assert type(factory(scheme_numbering_engine=SchemeNumberingEngine.PROFILE).scheme_aligner) is PROFILE_CLASS
    assert type(factory(scheme_numbering_engine="profile").scheme_aligner) is PROFILE_CLASS


def test_unknown_engine_is_rejected():
    with pytest.raises(ValueError):
        create_scheme_aligner("hmm", allowed_species=None, db_dir=GENE_DB_DIR)


@pytest.mark.parametrize("scheme", list(Scheme))
def test_engines_agree_on_a_germline_like_domain(scheme: Scheme):
    # given
    mappings = {
        engine: create_riot_aa(scheme_numbering_engine=engine).run_on_sequence("vh", VH, scheme).scheme_residue_mapping
        for engine in SchemeNumberingEngine
    }

    # then the whole domain is numbered by both, in the same positions
    assert mappings[SchemeNumberingEngine.SSW]
    assert mappings[SchemeNumberingEngine.PROFILE] == mappings[SchemeNumberingEngine.SSW]


def test_profile_engine_numbers_the_whole_domain_ssw_trims_the_ends():
    # given a domain whose first and last residues do not match the germline
    query = "GSPKT" + VH[5:-6] + "GSPKTA"

    # when
    ssw = create_riot_aa(scheme_numbering_engine="ssw").run_on_sequence("vh", query, extend_alignment=False)
    profile = create_riot_aa(scheme_numbering_engine="profile").run_on_sequence("vh", query, extend_alignment=False)
    extended = create_riot_aa(scheme_numbering_engine="ssw").run_on_sequence("vh", query, extend_alignment=True)

    # then SSW leaves the ends unnumbered, the profile engine (and SSW with extend_alignment) numbers all of it
    assert len(ssw.scheme_residue_mapping) < len(query)
    assert len(profile.scheme_residue_mapping) == len(query)
    assert len(extended.scheme_residue_mapping) == len(query)
    assert profile.sequence_aa == ssw.sequence_aa == query
    # and the germline calls do not depend on the engine
    assert (profile.v_call, profile.j_call, profile.locus) == (ssw.v_call, ssw.j_call, ssw.locus)


def test_profile_engine_numbers_nucleotides_and_all_domains():
    # when
    nt = create_riot_nt(scheme_numbering_engine="profile").run_on_sequence("vh", VH_NT)
    domains = create_multidomain_riot_aa(scheme_numbering_engine="profile").run_on_sequence(
        "two", VH + LINKER + VH
    )

    # then
    assert nt.scheme_residue_mapping and len(nt.scheme_residue_mapping) == len(VH)
    assert [len(d.scheme_residue_mapping) for d in domains] == [len(VH), len(VH)]


@pytest.mark.parametrize("engine", list(SchemeNumberingEngine))
def test_run_on_file_mp_engine(tmp_path: Path, engine: SchemeNumberingEngine):
    # given
    fasta = tmp_path / "in.fasta"
    fasta.write_text(f">vh\n{VH}\n")
    out = tmp_path / "out.csv"

    # when
    run_on_file_mp(
        GENE_DB_DIR,
        fasta,
        out,
        n_processes=1,
        input_type=InputType.AA,
        allowed_species=(Organism.HOMO_SAPIENS,),
        scheme_numbering_engine=engine,
    )

    # then
    with out.open() as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 1 and rows[0]["scheme_residue_mapping"]


@pytest.mark.parametrize("multiple_domains", [False, True])
@pytest.mark.parametrize("engine", ["ssw", "profile"])
def test_cli_engine_option(tmp_path: Path, engine: str, multiple_domains: bool):
    # given
    out = tmp_path / "out.csv"
    args = ["-s", VH, "--input-type", "aa", "--species", "human", "--scheme-numbering-engine", engine]
    args += ["-o", str(out), "--multiple-domains", str(multiple_domains)]

    # when
    result = CliRunner().invoke(run_riot, args)

    # then
    assert result.exit_code == 0, result.output
    with out.open() as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 1 and rows[0]["scheme_residue_mapping"]


def test_cli_rejects_an_unknown_engine():
    result = CliRunner().invoke(run_riot, ["-s", VH, "--input-type", "aa", "--scheme-numbering-engine", "hmm"])
    assert result.exit_code != 0
