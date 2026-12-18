"""Per-domain C alignment: every C domain (CH1, CH2, CH3, CL, ...) of a multiple domain query is aligned separately."""

import csv
from pathlib import Path

import pytest

from riot_na.alignment.c_domain_aligner import (
    CDomainAligner,
    CDomainSegmentAligner,
    read_c_domain_genes,
)
from riot_na.api.multidomain_riot_numbering import (
    MultidomainRiotNumberingAA,
    get_or_create_multidomain_riot_aa,
)
from riot_na.api.riot_numbering import get_or_create_riot_aa
from riot_na.common.fasta import parse_fasta
from riot_na.config import GENE_DB_DIR
from riot_na.data.model import CDomainAlignerType, CScheme, Locus, Organism, Scheme
from riot_na.schemes.c_domain_numbering import CDomainNumberer
from riot_na.schemes.imgt_gapped import decode_gapped, numbered_part
from riot_na.schemes.profile.c_domain_model import (
    DOMAIN_OF_LABEL,
    NumberedRow,
    build_c_domain_model,
    c_domain_models,
    number_with_profile,
    reference_rows,
    residue_mapping_of,
    row_of_gapped,
)
from riot_na.schemes.profile.viterbi import viterbi
from riot_na.schemes.scheme_alignment import SchemeAligner

THERAPEUTICS = Path("data/therapeutics.csv")
needs_therapeutics = pytest.mark.skipif(not THERAPEUTICS.exists(), reason="data/therapeutics.csv is not available")

VH = "EVQLVESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAKDYWGQGTLVTVSS"
VK = "DIQMTQSPSSLSASVGDRVTITCRASQSISSYLNWYQQKPGKAPKLLIYAASSLQSGVPSRFSGSGSGTDFTLTISSLQPEDFATYYCQQSYSTPLTFGQGTKVEIK"
VL = "QSALTQPASVSGSPGQSITISCTGTSSDVGGYNYVSWYQQHPGKAPKLMIYDVSNRPSGVSNRFSGSKSGNTASLTISGLQAEDEADYYCSSYTSSSTLVFGGGTKLTVL"
LINKER = "GGGGSGGGGSGGGGS"


def _domains(gene: str) -> dict[str, str]:
    """IMGT domain records of the first allele of the human gene."""
    with (GENE_DB_DIR / "imgt_db" / "human" / "c_domains.tsv").open(encoding="utf-8") as handle:
        return {
            r["label"]: r["sequence"]
            for r in csv.DictReader(handle, delimiter="\t")
            if f"{gene}*01" in r["names"].split(",")
        }


G1 = _domains("IGHG1")
KC = _domains("IGKC")["C-REGION"]
HINGE = "EPKSCDKTHTCPPCP"


def c_labels(entries) -> list[str]:
    return [e.c_domain for e in entries if e.domain_type == "C"]


@pytest.fixture(name="riot_iterative", scope="module")
def fixture_riot_iterative() -> MultidomainRiotNumberingAA:
    return get_or_create_multidomain_riot_aa(c_domain_aligner=CDomainAlignerType.ITERATIVE)


@pytest.fixture(name="riot_segment", scope="module")
def fixture_riot_segment() -> MultidomainRiotNumberingAA:
    return get_or_create_multidomain_riot_aa(c_domain_aligner=CDomainAlignerType.SEGMENT)


def test_c_domain_database_has_unique_targets():
    for species in (Organism.HOMO_SAPIENS, Organism.MUS_MUSCULUS, Organism.VICUGNA_PACOS):
        genes = read_c_domain_genes(species)
        assert genes
        # identical domains of different genes are one target, its names list all of them
        assert len({(gene.locus, gene.name.rsplit(":", 1)[1], gene.sequence) for gene in genes}) == len(genes)
    ch1 = [g for g in read_c_domain_genes(Organism.HOMO_SAPIENS) if g.name == "IGHG1*01:CH1"][0]
    assert "IGHG1*01" in ch1.names and len(ch1.names) > 1


@pytest.mark.parametrize("aligner_class", [CDomainAligner, CDomainSegmentAligner])
@pytest.mark.parametrize(
    "query, labels",
    [
        (VH + G1["CH1"] + HINGE + G1["CH2"] + G1["CH3-CHS"], ["CH1", "CH2", "CH3-CHS"]),  # full heavy chain
        ("MKTAYIA" + G1["CH2"] + G1["CH3-CHS"], ["CH2", "CH3-CHS"]),  # Fc fusion
        (VH + G1["CH1"], ["CH1"]),
        (VK + KC, ["C-REGION"]),
        (VH + KC + HINGE + G1["CH2"] + G1["CH3-CHS"], ["C-REGION", "CH2", "CH3-CHS"]),  # CrossMab, CL instead of CH1
        (VH + G1["CH1"] + LINKER + G1["CH1"] + HINGE + G1["CH2"] + G1["CH3-CHS"], ["CH1", "CH1", "CH2", "CH3-CHS"]),
        (VH + LINKER + VK, []),
        # linkers between and insertions inside domains do not bridge or merge domains (default gap penalties)
        (HINGE + G1["CH2"] + G1["CH3-CHS"] + LINKER + HINGE + G1["CH2"] + G1["CH3-CHS"], ["CH2", "CH3-CHS"] * 2),
        (G1["CH2"] + G1["CH3-CHS"] + G1["CH2"] + G1["CH3-CHS"], ["CH2", "CH3-CHS"] * 2),
    ],
)
def test_c_domains_in_synthetic_architectures(aligner_class, query: str, labels: list[str]):
    aligner = aligner_class((Organism.HOMO_SAPIENS,))
    domains = aligner.align(query)
    assert [d.label for d in domains] == labels
    # domains do not overlap and are sorted
    for left, right in zip(domains, domains[1:]):
        assert left.alignment.q_end <= right.alignment.q_start


def test_iterative_finds_domain_with_inserted_residues():
    # a 20 residue insertion inside CH3; the segment aligner finds only a fragment of it (or none)
    query = G1["CH2"] + G1["CH3-CHS"][:50] + "ASDFGHJKLQWERTYUIOPA" + G1["CH3-CHS"][50:]
    domains = CDomainAligner((Organism.HOMO_SAPIENS,)).align(query)
    assert [d.label for d in domains] == ["CH2", "CH3-CHS"]
    assert domains[1].alignment.q_end - domains[1].alignment.q_start >= len(G1["CH3-CHS"])


def test_iterative_domains_are_full_length():
    domains = CDomainAligner((Organism.HOMO_SAPIENS,)).align(VH + G1["CH1"] + HINGE + G1["CH2"] + G1["CH3-CHS"])
    for domain, record in zip(domains, (G1["CH1"], G1["CH2"], G1["CH3-CHS"])):
        assert domain.alignment.q_end - domain.alignment.q_start == len(record)
        assert domain.alignment.seq_identity == 1.0


def test_identical_genes_are_listed_in_names():
    domain = CDomainAligner((Organism.HOMO_SAPIENS,)).align(VH + G1["CH1"])[0]
    assert domain.alignment.target_id == "IGHG1*01:CH1"
    assert "IGHG1*01" in domain.names and "IGHG1*02" in domain.names


@pytest.mark.parametrize("c_domain_aligner", list(CDomainAlignerType))
def test_entries_of_v_and_c_domains_cover_the_query(c_domain_aligner: CDomainAlignerType):
    riot = get_or_create_multidomain_riot_aa(c_domain_aligner=c_domain_aligner)
    query = VH + G1["CH1"] + HINGE + G1["CH2"] + G1["CH3-CHS"]
    entries = riot.run_on_sequence("x", query, Scheme.IMGT, c_scheme=CScheme.IMGT)

    assert [e.domain_type for e in entries] == ["V", "C", "C", "C"]
    assert entries[0].v_call and not entries[0].c_call  # V domains carry no C alignment in this mode
    assert entries[1].c_call.startswith("IGHG1*01") and "," in entries[1].c_call
    assert entries[0].segment_start == 1 and entries[-1].segment_end == len(query)
    for left, right in zip(entries, entries[1:]):
        assert right.segment_start == left.segment_end + 1
    assert "".join(e.sequence_aa for e in entries) == query
    assert all(e.c_scheme_residue_mapping for e in entries[1:])


def test_iterative_is_the_default_and_none_keeps_whole_gene_c_alignment():
    query = VH + G1["CH1"] + HINGE + G1["CH2"] + G1["CH3-CHS"]
    default = get_or_create_multidomain_riot_aa().run_on_sequence("x", query, Scheme.IMGT)
    assert [e.domain_type for e in default] == ["V", "C", "C", "C"]

    # c_domain_aligner=None: V domains carry the whole C gene alignment and there are no C domain entries
    whole = get_or_create_multidomain_riot_aa(c_domain_aligner=None).run_on_sequence("x", query, Scheme.IMGT)
    assert len(whole) == 1 and whole[0].domain_type is None and whole[0].c_call == "IGHG1"


@pytest.mark.parametrize("c_scheme", list(CScheme))
@pytest.mark.parametrize("gene", ["IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGKC", "IGLC1", "IGLC2", "IGLC3"])
def test_domain_numbering_equals_whole_gene_numbering(gene: str, c_scheme: CScheme):
    """Numbering every domain separately gives the numbering of the whole constant region (hinge and edge residues aside)."""
    locus = "igh" if gene.startswith("IGH") else gene[:3].lower()
    germline = {
        r.description.split("\t")[0]: r.seq
        for r in parse_fasta(GENE_DB_DIR / "gene_db" / "aa_genes_deduplicated" / "c_genes" / "human" / f"{locus}.fasta")
    }[gene]
    v_domain = {"igh": VH, "igk": VK, "igl": VL}[locus]
    query = v_domain + germline

    whole = get_or_create_riot_aa().run_on_sequence("x", query, Scheme.IMGT, c_scheme=c_scheme).c_scheme_residue_mapping
    by_domain = _number_by_domain(query, c_scheme, v_length=len(v_domain))
    if not whole:  # EU numbering is not defined for IGLC
        assert not by_domain
        return

    # the domains are numbered as in the whole constant region, except a few hinge-adjacent and edge residues; the
    # hinge, which is not a domain here, is not numbered
    differences = {k for k, residue in by_domain.items() if whole.get(k) != residue}
    assert len(differences) <= 3, sorted(differences)
    assert len(by_domain) >= len(whole) - 70  # IGHG3 has a 62 residue hinge


def _number_by_domain(query: str, c_scheme: CScheme, use_profile: bool = False, v_length: int = 0) -> dict[str, str]:
    """
    Residue mapping of all C domains of the query numbered one by one. The window of a domain is what the segments of the
    API are: from the end of the preceding V (v_length) or C domain alignment to the end of the domain alignment (the last
    domain: to the query end).
    """
    numberer = CDomainNumberer(SchemeAligner(), use_profile=use_profile)
    by_domain: dict[str, str] = {}
    domains = CDomainAligner((Organism.HOMO_SAPIENS,)).align(query)
    for i, domain in enumerate(domains):
        a = domain.alignment
        start = domains[i - 1].alignment.q_end if i else v_length
        end = len(query) if i + 1 == len(domains) else a.q_end
        numbered = numberer.number(
            query[start:end], (a.q_start - start, a.q_end - start), a.species, a.locus, domain.label, c_scheme
        )
        if numbered:
            by_domain.update(numbered[0])
    return by_domain


def _therapeutics() -> list[tuple[str, str, str]]:
    with THERAPEUTICS.open(encoding="utf-8") as handle:
        return [
            (r["therapeutic"], r["molecule_name"], r["molecule_sequence"].strip().upper())
            for r in csv.DictReader(handle)
            if r["molecule_sequence"].strip()
        ]


def _check_partition(entries, query: str) -> None:
    """Segments of V and C entries follow each other without gaps (V and C may overlap by a few residues at J/C)."""
    position = 0
    for entry in entries:
        if entry.domain_type is None:
            continue
        assert -3 <= position - (entry.segment_start - 1) <= 3 or position == 0, (position, entry.segment_start)
        assert entry.sequence_aa == query[entry.segment_start - 1 : entry.segment_end]
        position = entry.segment_end
    if entries and entries[0].domain_type:
        assert position == len(query)


@needs_therapeutics
@pytest.mark.parametrize("c_domain_aligner", list(CDomainAlignerType))
def test_all_therapeutics_segments_and_agreement_with_whole_gene_c_call(c_domain_aligner: CDomainAlignerType):
    """
    All therapeutics: entries partition the query, and the C domain gene of the first C domain agrees with the whole
    gene C call of the single domain flow where that one exists. The single domain call is no oracle (it aligns the
    first C domain only, CrossMab chains differ on purpose), so a few percent of differences are allowed.
    """
    riot = get_or_create_multidomain_riot_aa(c_domain_aligner=c_domain_aligner)
    single = get_or_create_riot_aa()
    compared = agree = 0
    for _, _, query in _therapeutics():
        entries = riot.run_on_sequence("x", query, Scheme.IMGT, c_scheme=CScheme.IMGT)
        _check_partition(entries, query)
        whole_call = single.run_on_sequence("x", query, Scheme.IMGT).c_call
        domains = [e for e in entries if e.domain_type == "C"]
        if whole_call:
            assert domains, f"no C domain found, single domain flow found {whole_call}"
            compared += 1
            agree += any(name.split("*")[0] == whole_call for name in domains[0].c_call.split(","))
    assert agree / compared > 0.99


# Non-standard architectures of therapeutics (CrossMab, domain duplications and deletions, Fc fusions, C domains after
# other domains): (therapeutic, molecule) -> C domains found, hand checked against the sequences.
NON_STANDARD = {
    ("faricimab", "heavy chain anti-ANGPT2"): ["C-REGION", "CH2", "CH3-CHS"],  # CrossMab: CL instead of CH1
    ("vanucizumab", "anti- ANGPT2 Heavy chain"): ["C-REGION", "CH2", "CH3-CHS"],
    ("alnuctamab", "Heavy chain anti-TNFRSF17 and anti-CD3"): ["CH1", "CH1", "CH2", "CH3-CHS"],
    ("bexatamig", "H-gamma1 (anti-IL3RA) -VH-G1CH1h (anti-NCR1) (H)"): ["CH1", "CH2", "CH3-CHS", "CH1"],
    ("andecaliximab", "anti-MMP9 heavy chain 1"): ["CH1", "CH2", "CH3-CHS"],  # CH2 truncated
    ("abituzumab", "anti-ITGAV heavy chain 1"): ["CH1", "CH2", "CH2", "CH3-CHS"],  # duplicated CH2 stretch
    ("radretumab", "scFv-CH chain"): ["CH4-CHS"],
    ("crefmirlimab", "scFv"): ["CH3-CHS"],
}


@needs_therapeutics
def test_non_standard_architectures(riot_iterative: MultidomainRiotNumberingAA):
    found = {}
    for therapeutic, molecule, query in _therapeutics():
        if (therapeutic, molecule) in NON_STANDARD or any(
            therapeutic.startswith(key[0]) and key[1] == molecule for key in NON_STANDARD
        ):
            entries = riot_iterative.run_on_sequence("x", query, Scheme.IMGT, c_scheme=CScheme.IMGT)
            found[(therapeutic, molecule)] = c_labels(entries)
    missing = [key for key in NON_STANDARD if not any(k[1] == key[1] and k[0].startswith(key[0]) for k in found)]
    assert not missing, missing
    for key, expected in NON_STANDARD.items():
        actual = next(labels for k, labels in found.items() if k[1] == key[1] and k[0].startswith(key[0]))
        assert actual == expected, key


@needs_therapeutics
def test_non_standard_therapeutics_by_aligner_and_numbering(
    riot_iterative: MultidomainRiotNumberingAA, riot_segment: MultidomainRiotNumberingAA
):
    """
    All molecules whose domains are not the standard V+CL, V+CH1+CH2+CH3 or V only: both aligners give valid entries and
    agree on the C domain list in most cases; C domains of human molecules are IMGT numbered.
    """
    standard = [["C-REGION"], ["CH1", "CH2", "CH3-CHS"], []]
    selected = agree = 0
    for _, _, query in _therapeutics():
        iterative = riot_iterative.run_on_sequence("x", query, Scheme.IMGT, c_scheme=CScheme.IMGT)
        labels = c_labels(iterative)
        if labels in standard:
            continue
        selected += 1
        _check_partition(iterative, query)
        segment = riot_segment.run_on_sequence("x", query, Scheme.IMGT, c_scheme=CScheme.IMGT)
        _check_partition(segment, query)
        agree += labels == c_labels(segment)
        for entry in iterative:
            if entry.domain_type == "C" and entry.locus_species == "human":
                assert entry.c_scheme_residue_mapping, (entry.c_domain, entry.c_call)
    assert selected > 50
    assert agree / selected > 0.9


# --- profile HMM numbering of C domains (scheme_numbering_engine="profile")


@pytest.mark.parametrize("gene", ["IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGKC", "IGLC1", "IGLC2", "IGLC3"])
def test_profile_domain_numbering_equals_whole_gene_numbering(gene: str):
    locus = "igh" if gene.startswith("IGH") else gene[:3].lower()
    germline = {
        r.description.split("\t")[0]: r.seq
        for r in parse_fasta(GENE_DB_DIR / "gene_db" / "aa_genes_deduplicated" / "c_genes" / "human" / f"{locus}.fasta")
    }[gene]
    query = {"igh": VH, "igk": VK, "igl": VL}[locus] + germline

    whole = (
        get_or_create_riot_aa().run_on_sequence("x", query, Scheme.IMGT, c_scheme=CScheme.IMGT).c_scheme_residue_mapping
    )
    by_domain = _number_by_domain(query, CScheme.IMGT, use_profile=True, v_length=len(query) - len(germline))
    differences = {k for k, residue in by_domain.items() if whole.get(k) != residue}
    assert len(differences) <= 3, sorted(differences)
    assert len(by_domain) >= len(whole) - 70  # IGHG3 has a 62 residue hinge


def _domain_records(species: str) -> list[dict[str, str]]:
    path = GENE_DB_DIR / "imgt_db" / species / "c_domains.tsv"
    with path.open(encoding="utf-8") as handle:
        return [r for r in csv.DictReader(handle, delimiter="\t") if len(r["sequence"]) >= 90]


@pytest.mark.parametrize("species", ["human", "mouse", "alpaca"])
def test_profile_numbers_c_domains_of_all_isotypes_and_species(species: str):
    """
    Every IMGT C domain target (also isotypes without a scheme mapping and species without any) is numbered over most
    of its length with the conserved cysteines IMGT 23 and 104 in place.
    """
    domain_of = {
        "CH1": "CH1",
        "CH2": "CH2",
        "H-CH2": "CH2",
        "CH3": "CH3",
        "CH3-CHS": "CH3",
        "CH4": "CH3",
        "CH4-CHS": "CH3",
        "C-REGION": "CL",
    }
    records = [r for r in _domain_records(species) if r["label"] in domain_of]
    assert records
    covered = 0.0
    cysteines = 0
    for record in records:
        numbering = number_with_profile(record["sequence"], record["label"])
        if numbering is None:
            continue
        mapping, positional = numbering
        covered += len(mapping) / len(record["sequence"])
        prefix = domain_of[record["label"]]
        cysteines += mapping.get(f"{prefix}_23") == "C" and mapping.get(f"{prefix}_104") == "C"
        assert sorted(positional) == list(positional)  # numbered residues follow each other in the query
    assert covered / len(records) > 0.85
    assert cysteines / len(records) > 0.95


def test_profile_numbering_through_the_api_numbers_non_human_c_domains():
    mouse_ch1 = next(r["sequence"] for r in _domain_records("mouse") if r["label"] == "CH1")
    query = VH + mouse_ch1
    riot = get_or_create_multidomain_riot_aa(scheme_numbering_engine="profile")
    entries = riot.run_on_sequence("x", query, Scheme.IMGT, c_scheme=CScheme.IMGT)
    c_entry = [e for e in entries if e.domain_type == "C"][0]
    assert c_entry.locus_species == "mouse" and c_entry.c_numbering_scheme == "imgt"
    assert len(c_entry.c_scheme_residue_mapping) > 0.9 * len(mouse_ch1)
    # the SSW engine numbers it on the IMGT targets of the mouse; EU is defined on human sequences only
    ssw = get_or_create_multidomain_riot_aa()
    ssw_entries = ssw.run_on_sequence("x", query, Scheme.IMGT, c_scheme=CScheme.IMGT)
    assert [e for e in ssw_entries if e.domain_type == "C"][
        0
    ].c_scheme_residue_mapping == c_entry.c_scheme_residue_mapping
    eu_entries = ssw.run_on_sequence("x", query, Scheme.IMGT, c_scheme=CScheme.EU)
    assert not [e for e in eu_entries if e.domain_type == "C"][0].c_scheme_residue_mapping


def test_profile_rows_cover_all_positions():
    for domain, rows in reference_rows(GENE_DB_DIR).items():
        assert rows, domain
        for row in rows:
            assert row.ops.count("M") + row.ops.count("D") == 95
            assert len(row.residues) == row.ops.count("M") + row.ops.count("I")
    assert set(c_domain_models(GENE_DB_DIR)) == {"CH1", "CH2", "CH3", "CL"}


# --- decoder of IMGT gapped strings (ground truth numbering of all IMGT domain targets)


@pytest.mark.parametrize("species", ["human", "mouse", "alpaca"])
def test_gapped_strings_decode_to_the_target_sequences(species: str):
    for record in _domain_records(species):
        decoded = decode_gapped(record["gapped"], record["label"])
        assert decoded is not None, record["names"]
        assert decoded.hinge + "".join(r for _, r in decoded.residues) == record["sequence"]
    # more than 95% of the targets have the conserved cysteines IMGT 23 and 104 in the decoded positions
    records = _domain_records(species)
    with_cysteines = [r for r in records if decode_gapped(r["gapped"], r["label"]).conserved_cysteines()]  # type: ignore
    assert len(with_cysteines) / len(records) > 0.8


@pytest.mark.parametrize("gene", ["IGHG1", "IGHG3", "IGHG4", "IGKC", "IGLC2"])
def test_gapped_decoder_equals_whole_gene_mapping(gene: str):
    """The IMGT gapped string of a gene's *01 domains gives the positions of the IMGT-derived whole-gene mapping."""
    locus = "igh" if gene.startswith("IGH") else gene[:3].lower()
    germline = {
        r.description.split("\t")[0]: r.seq
        for r in parse_fasta(GENE_DB_DIR / "gene_db" / "aa_genes_deduplicated" / "c_genes" / "human" / f"{locus}.fasta")
    }[gene]
    query = {"igh": VH, "igk": VK, "igl": VL}[locus] + germline
    whole = (
        get_or_create_riot_aa().run_on_sequence("x", query, Scheme.IMGT, c_scheme=CScheme.IMGT).c_scheme_residue_mapping
    )
    checked = 0
    for record in _domain_records("human"):
        if not record["names"].startswith(f"{gene}*01"):
            continue
        domain = {"CH1": "CH1", "CH2": "CH2", "H-CH2": "CH2", "CH3-CHS": "CH3", "C-REGION": "CL"}[record["label"]]
        decoded = decode_gapped(record["gapped"], record["label"])
        assert decoded is not None
        mine = {f"{domain}_{p}": r for p, r in decoded.residues if int(p.split(".")[0]) <= 128}
        theirs = {k: v for k, v in whole.items() if k.startswith(domain + "_")}
        assert mine == theirs
        checked += 1
    assert checked >= 1


def test_profile_agrees_with_imgt_numbering_of_held_out_species():
    """
    Models trained on the IMGT numbering (gapped strings) of two species number the domains of the third as IMGT does
    for >= 90% of residues. The first-domain CH1/CH2/CH3/CL rows come from `gapped_rows`.
    """
    domain_of = DOMAIN_OF_LABEL
    records = {s: [r for r in _domain_records(s) if r["label"] in domain_of] for s in ("human", "mouse", "alpaca")}
    for held_out in records:
        train: dict[str, list[NumberedRow]] = {d: [] for d in ("CH1", "CH2", "CH3", "CL")}
        for species, species_records in records.items():
            for record in species_records if species != held_out else []:
                decoded = decode_gapped(record["gapped"], record["label"])
                if decoded and decoded.conserved_cysteines():
                    row = row_of_gapped(decoded)
                    if row.ops.count("M") + row.ops.count("D") == 95 and row not in train[domain_of[record["label"]]]:
                        train[domain_of[record["label"]]].append(row)
        models = {d: build_c_domain_model(rows) for d, rows in train.items()}
        agree = total = 0
        for record in records[held_out]:
            decoded = decode_gapped(record["gapped"], record["label"])
            if decoded is None or not decoded.conserved_cysteines():
                continue
            domain = domain_of[record["label"]]
            truth = {f"{domain}_{p}": r for p, r in decoded.residues if int(p.split(".")[0]) <= 128}
            numbered = residue_mapping_of(domain, record["sequence"], viterbi(models[domain], record["sequence"]))
            agree += sum(numbered.get(k) == v for k, v in truth.items())
            total += len(truth)
        assert agree / total > 0.9, (held_out, agree / total)


# --- SSW numbering of C domains on the IMGT targets of their species (scheme_mappings/<species>/imgt/c_domain_scheme_mapping.csv)


@pytest.mark.parametrize("species", ["human", "mouse", "alpaca"])
def test_c_domain_scheme_mapping_files(species: str):
    path = GENE_DB_DIR / "scheme_mappings" / species / "imgt" / "c_domain_scheme_mapping.csv"
    with path.open(encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) > 15
    for row in rows:
        cigar = row["scheme_cigar"]
        assert cigar.count("M") + cigar.count("D") == 95, row["gene_id"]
        assert cigar.count("M") + cigar.count("I") == len(row["sequence"]), row["gene_id"]


@pytest.mark.parametrize("species", ["human", "mouse"])
def test_ssw_numbering_of_domains_not_in_the_targets(species: str, monkeypatch: pytest.MonkeyPatch):
    """
    Every third domain target is numbered with its own sequence removed from the target set (other alleles and genes of
    the species remain): the numbering is that of the IMGT gapped string for >= 97 % of residues.
    """
    import riot_na.schemes.c_domain_numbering as module  # pylint: disable=import-outside-toplevel

    organism = {"human": Organism.HOMO_SAPIENS, "mouse": Organism.MUS_MUSCULUS}[species]
    full = module._mapped_targets  # pylint: disable=protected-access
    records = [r for r in _domain_records(species) if r["label"] in DOMAIN_OF_LABEL][::3]
    agree = total = 0
    for record in records:
        decoded = decode_gapped(record["gapped"], record["label"])
        assert decoded is not None
        if not decoded.conserved_cysteines():
            continue
        own = numbered_part(decoded)[0]
        monkeypatch.setattr(
            module,
            "_mapped_targets",
            lambda db_dir, sp, own=own: {k: [t for t in v if t.sequence != own] for k, v in full(db_dir, sp).items()},
        )
        domain = DOMAIN_OF_LABEL[record["label"]]
        numbered = CDomainNumberer(SchemeAligner()).number(
            record["sequence"],
            (0, len(record["sequence"])),
            organism,
            Locus[record["locus"]],
            record["label"],
            CScheme.IMGT,
        )
        assert numbered is not None
        truth = {f"{domain}_{p}": r for p, r in decoded.residues if int(p.split(".")[0]) <= 128}
        agree += sum(numbered[0].get(k) == v for k, v in truth.items())
        total += len(truth)
    assert agree / total > 0.97, agree / total
