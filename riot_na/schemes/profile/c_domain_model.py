"""
Profile HMMs of the IMGT C-DOMAIN numbering (CH1, CH2, CH3, CL), decoded with the glocal Viterbi of the V domain models.

A model is a linear Plan7-like chain over the 95 positions of IMGT_C_DOMAIN_POSITIONS (match, delete and insert states
after every position and before the first one), built from IMGT numbered domains: the whole gene IMGT scheme mappings
of the C germlines that have one (human IGHG1-4 for CH1, CH2, CH3; IGKC and IGLC1-7 for CL) and, optionally, further
domains numbered by the model itself (``expand_rows``: iterated, accepted only if the conserved cysteines C23 and C104
are numbered as such). The decoded alignment string is in the scheme space of produce_numbering (M / D / I, N before a
truncated start) and is turned into residue labels with fix_imgt_c_numbering, like the C scheme alignments.

Query residues before the domain and after it are free flanks, a domain truncated at the start or end can only be
recognised at the query start / end (as for V domains).
"""

# pylint: disable=too-many-locals
from dataclasses import dataclass, replace
from functools import cache
from math import exp, log
from pathlib import Path
from typing import Any, Mapping, Optional, Sequence

import numpy as np

from riot_na.common.fasta import parse_fasta
from riot_na.config import GENE_DB_DIR
from riot_na.data.model import AlignmentString, CScheme, Locus, Organism, Scheme
from riot_na.data.scheme_definitions import (
    IMGT_C_DOMAIN_POSITIONS,
    IMGT_C_POSITIONS_HEAVY,
    IMGT_C_POSITIONS_LIGHT,
)
from riot_na.data.scheme_mapping_facade import CSchemeMappingFacade
from riot_na.schemes.profile.estimation import (
    ALPHABET,
    emission_probabilities,
    henikoff_weights,
    log_odds,
    residue_counts,
)
from riot_na.schemes.profile.model import NEG_INF, ProfileModel, State
from riot_na.schemes.profile.params import DEFAULT_PARAMS, ProfileParams
from riot_na.schemes.profile.viterbi import ViterbiResult, viterbi
from riot_na.schemes.scheme_alignment import (
    fix_imgt_c_numbering,
    get_scheme_residue_mapping,
    produce_numbering,
)

C_DOMAINS = ("CH1", "CH2", "CH3", "CL")
N_POSITIONS = len(IMGT_C_DOMAIN_POSITIONS)
# Tuned on the human domain targets (all isotypes) by the share of residues numbered and of domains whose conserved
# cysteines IMGT 23 and 104 are numbered as such. Weak emissions (emission_strength 4, BLOSUM62 pseudocounts): C domains of
# the isotypes are only 20-40% identical to the few numbered germlines, strong emissions make a short or empty alignment
# (flanks are free) better than a full one. Costly truncated starts / ends and deletions: the window is the domain.
C_DOMAIN_PARAMS = replace(
    DEFAULT_PARAMS,
    emission_strength=4.0,
    transition_strength=20.0,
    prior_dd=0.1,
    truncation_cost_per_position=3.0,
    truncated_end_cost=20.0,
    # leading residues before the domain are flank (1 nat each) unless they look like the start of the domain: IMGT 1.x
    # slots (up to 8) are entered where the numbered germlines start, other start slots are unlikely
    flank_cost=1.0,
    prior_lead=0.05,
    max_insert_extension=0.2,
)
# the conserved IMGT positions every Ig domain has: 1st-CYS 23 and 2nd-CYS 104
CONSERVED_CYSTEINES = (23, 104)


@dataclass(frozen=True)
class NumberedRow:
    """A domain numbered on the 95 positions: scheme ops (M / D / I) and the residues of its M and I ops."""

    ops: str
    residues: str

    def match_residues(self) -> dict[int, str]:
        """Residue of every match column (1-based position)."""
        result, position, residue = {}, 0, 0
        for op in self.ops:
            if op in "MD":
                position += 1
            if op == "M":
                result[position] = self.residues[residue]
            if op in "MI":
                residue += 1
        return result


def domain_rows_of_gene(gene_sequence: str, scheme_cigar: str, positions: Sequence[str]) -> dict[str, NumberedRow]:
    """
    Numbered domain rows (CH1, CH2, CH3 or CL) of a whole gene numbered by its scheme mapping. Insertions between two
    domains belong to the following one (IMGT 1.x precede position 1).
    """
    blocks: dict[str, list[str]] = {}  # domain -> ops
    residues: dict[str, list[str]] = {}
    block = None
    pending_ops, pending_residues = "", ""
    position = residue = 0

    def put(domain: str, ops: str, seq: str) -> None:
        blocks.setdefault(domain, []).append(ops)
        residues.setdefault(domain, []).append(seq)

    for op in scheme_cigar:
        if op == "I":
            pending_ops += "I"
            pending_residues += gene_sequence[residue]
            residue += 1
            continue
        label = positions[position] if position < len(positions) else ""
        domain, _, suffix = label.partition("_")
        valid = domain in C_DOMAINS and suffix in IMGT_C_DOMAIN_POSITIONS
        if pending_ops:
            # insertions precede the next domain's position 1, or follow the position before
            target = domain if (valid and domain != block) else block
            if target in C_DOMAINS:
                put(target, pending_ops, pending_residues)
            pending_ops, pending_residues = "", ""
        if valid:
            put(domain, op, gene_sequence[residue] if op == "M" else "")
            block = domain
        else:
            block = None if not valid and domain not in C_DOMAINS else block
        position += 1
        if op == "M":
            residue += 1
    # the mapping ends where the germline ends: the remaining positions are deleted
    for label in positions[position:]:
        domain, _, suffix = label.partition("_")
        if domain in C_DOMAINS and suffix in IMGT_C_DOMAIN_POSITIONS:
            put(domain, "D", "")
    return {
        domain: NumberedRow("".join(ops), "".join(residues[domain]))
        for domain, ops in blocks.items()
        if ops and "".join(ops).count("M") + "".join(ops).count("D") == N_POSITIONS
    }


@cache
def reference_rows(db_dir: Path = GENE_DB_DIR) -> dict[str, tuple[NumberedRow, ...]]:
    """Numbered rows of the human C germlines with an IMGT scheme mapping, by domain (CH1, CH2, CH3, CL)."""
    facade = CSchemeMappingFacade(CScheme.IMGT, db_dir)
    genes_dir = db_dir / "gene_db" / "aa_genes_deduplicated" / "c_genes" / Organism.HOMO_SAPIENS.value
    rows: dict[str, list[NumberedRow]] = {domain: [] for domain in C_DOMAINS}
    for locus, positions in (
        (Locus.IGH, IMGT_C_POSITIONS_HEAVY),
        (Locus.IGK, IMGT_C_POSITIONS_LIGHT),
        (Locus.IGL, IMGT_C_POSITIONS_LIGHT),
    ):
        for record in parse_fasta(genes_dir / f"{locus.value.lower()}.fasta"):
            gene = record.description.split("\t")[0]
            mapping = facade.get_mapping(Organism.HOMO_SAPIENS, gene)
            if mapping is None:
                continue
            for domain, row in domain_rows_of_gene(record.seq, str(mapping), positions).items():
                rows[domain].append(row)
    return {domain: tuple(domain_rows) for domain, domain_rows in rows.items()}


def _normalize_log(values: Mapping[Any, float]) -> dict[Any, float]:
    total = sum(values.values())
    return {key: log(value / total) if value > 0 else NEG_INF for key, value in values.items()}


def _capped_insert(logs: dict[str, float], cap: float) -> dict[str, float]:
    if exp(logs["II"]) > cap:
        return {"IM": log(1 - cap), "II": log(cap)}
    return logs


MAX_LEADING = 8  # IMGT 1.8 ... 1.1 precede position 1


def leading_insertions(row: NumberedRow) -> int:
    """Number of residues inserted before position 1 (IMGT 1.x)."""
    return len(row.ops) - len(row.ops.lstrip("I"))


def _transition_counts(rows: Sequence[NumberedRow], weights: np.ndarray) -> list[dict[str, float]]:
    """Weighted transition counts of every column 0..N_POSITIONS (column p: from the states of position p)."""
    counts = [{k: 0.0 for k in ("MM", "MD", "MI", "DM", "DD", "IM", "II")} for _ in range(N_POSITIONS + 1)]
    for row, weight in zip(rows, weights):
        position, previous = 0, "M"
        for op in row.ops[leading_insertions(row) :]:
            if op == "I":
                counts[position]["MI" if previous != "I" else "II"] += weight
                previous = "I"
                continue
            # op is M or D at position + 1
            if previous == "I":
                counts[position]["IM"] += weight
            else:
                counts[position][previous + op] += weight
            position += 1
            previous = op
    return counts


def build_c_domain_model(  # pylint: disable=too-many-locals,too-many-statements,too-many-branches
    rows: Sequence[NumberedRow], params: ProfileParams = C_DOMAIN_PARAMS
) -> ProfileModel:
    """Profile HMM of a C domain from numbered rows."""
    match_rows = [row.match_residues() for row in rows]
    weights = henikoff_weights([dict(r) for r in match_rows], params.weight_scaling)  # type: ignore[arg-type]
    total_weight = float(weights.sum()) or 1.0
    counts = _transition_counts(rows, weights)

    states: list[State] = []

    def add(state: State) -> int:
        states.append(state)
        return len(states) - 1

    def edge(target: int, source: int, logp: float, ops: str = "") -> None:
        if logp > NEG_INF:
            states[target].preds.append((source, logp, ops))

    # flank residues before the domain cost a little: residues at the start of a domain that the scheme numbers as
    # insertions (IMGT 1.x) are not free flank
    begin = add(State("B", "B", self_loop=-params.flank_cost if params.flank_cost > 0 else NEG_INF))
    begin_truncated = add(State("B0", "B0"))

    def scaled(group: dict[str, float]) -> dict[str, float]:
        total = sum(group.values())
        strength = params.transition_strength
        return {k: (v / total * strength if total else 0.0) for k, v in group.items()}

    def transitions(column: int) -> tuple[dict[str, float], dict[str, float], dict[str, float]]:
        c = counts[column]
        from_match = scaled({"MM": c["MM"], "MD": c["MD"], "MI": c["MI"]})
        from_delete = scaled({"DM": c["DM"], "DD": c["DD"]})
        from_insert = scaled({"IM": c["IM"], "II": c["II"]})
        return (
            _normalize_log(
                {
                    "MM": from_match["MM"] + params.prior_mm,
                    "MD": from_match["MD"] + params.prior_md,
                    "MI": from_match["MI"] + params.prior_mi,
                }
            ),
            _normalize_log({"DM": from_delete["DM"] + params.prior_dm, "DD": from_delete["DD"] + params.prior_dd}),
            _capped_insert(
                _normalize_log({"IM": from_insert["IM"] + params.prior_im, "II": from_insert["II"] + params.prior_ii}),
                params.max_insert_extension,
            ),
        )

    # IMGT 1.8 ... 1.1 before position 1: match states (emitting the typical first residues of the domain) entered at the
    # slot where the domain starts, so residues at the start of the window are numbered as insertions only if they
    # look like the start of the domain, and the rest is flank
    lead_weights: dict[int, float] = {k: 0.0 for k in range(MAX_LEADING + 1)}
    for row, weight in zip(rows, weights):
        lead_weights[min(leading_insertions(row), MAX_LEADING)] += float(weight)
    start_logs = _normalize_log(
        {k: lead_weights[k] / total_weight * params.transition_strength + params.prior_lead for k in lead_weights}
    )
    prev_match, prev_delete = begin, None
    matches: list[int] = []
    slots: dict[int, int] = {}

    def new_insert(column: int, source_match: int) -> int:
        """Insert state after position `column`."""
        from_match, _, from_insert = transitions(column)
        state = add(State(f"I{column}", "I", ops="I", self_loop=from_insert["II"], coord=(column, 1)))
        edge(state, source_match, from_match["MI"])
        return state

    for k in range(MAX_LEADING, 0, -1):
        lead_counts = []
        for row, weight in zip(rows, weights):
            n = leading_insertions(row)
            if n >= k:
                lead_counts.append((row.residues[n - k], float(weight)))
        coverage = sum(w for _, w in lead_counts) / total_weight
        emission = (
            log_odds(emission_probabilities(residue_counts(lead_counts), params, coverage))
            if lead_counts
            else np.zeros(len(ALPHABET))
        )
        slot = add(State(f"L{k}", "M", ops="I", emission=emission, coord=(1, k)))
        slots[k] = slot
        edge(slot, begin, start_logs[k])
        if k < MAX_LEADING:
            edge(slot, slots[k + 1], 0.0)
    previous_insert: Optional[int] = None
    leading_exit = slots[1]

    for position in range(1, N_POSITIONS + 1):
        from_match, from_delete, from_insert = transitions(position - 1)
        weighted = [(row[position], float(w)) for row, w in zip(match_rows, weights) if position in row]
        coverage = sum(w for _, w in weighted) / total_weight
        emission = (
            log_odds(emission_probabilities(residue_counts(weighted), params, coverage))
            if weighted
            else np.zeros(len(ALPHABET))
        )
        match = add(State(f"M{position}", "M", ops="M", emission=emission, coord=(position, 0)))
        delete = add(State(f"D{position}", "D", ops="D", coord=(position, 0)))
        if position == 1:
            # from the begin state without leading insertions, or after the leading slots
            first = _normalize_log({"M": counts[0]["MM"] + params.prior_mm, "D": counts[0]["MD"] + params.prior_md})
            edge(match, begin, start_logs[0] + first["M"])
            edge(delete, begin, start_logs[0] + first["D"])
            edge(match, leading_exit, first["M"])
            edge(delete, leading_exit, first["D"])
        else:
            edge(match, prev_match, from_match["MM"])
            edge(delete, prev_match, from_match["MD"])
            if prev_delete is not None:
                edge(match, prev_delete, from_delete["DM"])
                edge(delete, prev_delete, from_delete["DD"])
            if previous_insert is not None:
                edge(match, previous_insert, from_insert["IM"])
        matches.append(match)
        prev_match, prev_delete = match, delete
        # no insert state after position 1: IMGT insertions at the start of a domain are numbered 1.x, before position 1
        previous_insert = new_insert(position, match) if 1 < position < N_POSITIONS else None

    end = add(State("E", "E"))
    edge(end, prev_match, 0.0)
    assert prev_delete is not None
    edge(end, prev_delete, 0.0)
    end_truncated = add(State("E0", "E0"))
    cost = params.truncation_cost_per_position
    for position, match in enumerate(matches, start=1):
        if position > 1:
            edge(match, begin_truncated, -cost * (position - 1), ops="N" * (position - 1))
        if position < N_POSITIONS:
            edge(end_truncated, match, -params.truncated_end_cost)

    return ProfileModel(
        organism=Organism.HOMO_SAPIENS,
        locus=Locus.IGH,
        scheme=Scheme.IMGT,
        params=params,
        states=states,
        begin=begin,
        begin_truncated=begin_truncated,
        end=end,
        end_truncated=end_truncated,
        n_positions=N_POSITIONS,
    )


def residue_mapping_of(domain: str, query: str, result: ViterbiResult) -> dict[str, str]:
    """IMGT residue mapping (CH2_1, CH2_15.1, ...) of the query numbered by the Viterbi alignment."""
    positions = [f"{domain}_{position}" for position in IMGT_C_DOMAIN_POSITIONS]
    numbering = produce_numbering(query, AlignmentString(result.alignment_str), result.q_start)
    numbering = fix_imgt_c_numbering(numbering, positions)
    return get_scheme_residue_mapping(numbering, positions)


def conserved_cysteines_found(domain: str, mapping: dict[str, str]) -> bool:
    return all(mapping.get(f"{domain}_{position}") == "C" for position in CONSERVED_CYSTEINES)


def row_of(result: ViterbiResult, query: str) -> NumberedRow:
    ops = result.alignment_str.replace("N", "")
    # truncated starts are skipped positions, they have no ops in a row
    return NumberedRow(ops, query[result.q_start : result.q_end])


def expand_rows(
    domain: str,
    rows: Sequence[NumberedRow],
    candidates: Sequence[str],
    params: ProfileParams = C_DOMAIN_PARAMS,
    rounds: int = 2,
    min_coverage: float = 0.85,
) -> list[NumberedRow]:
    """
    Add candidate domain sequences numbered by the model itself to the rows: iterated, a candidate is accepted if
    its conserved cysteines (IMGT 23 and 104) are numbered as such and the alignment spans at least min_coverage of the
    sequence with whole 95 positions covered (no truncated start / end).
    """
    accepted = list(rows)
    seen = {row.residues for row in accepted}
    for _ in range(rounds):
        model = build_c_domain_model(accepted, params)
        added = False
        for sequence in candidates:
            if sequence in seen:
                continue
            result = viterbi(model, sequence)
            mapping = residue_mapping_of(domain, sequence, result)
            covered = (result.q_end - result.q_start) / len(sequence)
            if covered < min_coverage or "N" in result.alignment_str or not conserved_cysteines_found(domain, mapping):
                continue
            accepted.append(row_of(result, sequence))
            seen.add(sequence)
            added = True
        if not added:
            break
    return accepted


ROWS_FILENAME = "c_domain_profile_rows.tsv"
DOMAIN_OF_LABEL = {
    "CH1": "CH1",
    "CH2": "CH2",
    "H-CH2": "CH2",
    "CH3": "CH3",
    "CH3-CHS": "CH3",
    "CH4": "CH3",
    "CH4-CHS": "CH3",
    "C-REGION": "CL",
}


def candidate_sequences(db_dir: Path = GENE_DB_DIR, min_length: int = 90) -> dict[str, list[str]]:
    """Unique domain target sequences of all species of the IMGT C domain database, by model domain."""
    import csv  # pylint: disable=import-outside-toplevel

    result: dict[str, list[str]] = {domain: [] for domain in C_DOMAINS}
    for path in sorted((db_dir / "imgt_db").glob("*/c_domains.tsv")):
        with path.open(encoding="utf-8") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                domain = DOMAIN_OF_LABEL.get(row["label"])
                if domain and len(row["sequence"]) >= min_length and row["sequence"] not in result[domain]:
                    result[domain].append(row["sequence"])
    return result


def build_rows_file(db_dir: Path = GENE_DB_DIR) -> Path:
    """Numbered rows of the models (reference germlines expanded with the IMGT domain targets) -> ROWS_FILENAME."""
    import csv  # pylint: disable=import-outside-toplevel

    candidates = candidate_sequences(db_dir)
    path = db_dir / "imgt_db" / ROWS_FILENAME
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["domain", "ops", "residues"])
        for domain, rows in reference_rows(db_dir).items():
            for row in expand_rows(domain, rows, candidates[domain]):
                writer.writerow([domain, row.ops, row.residues])
    return path


@cache
def c_domain_models(db_dir: Path = GENE_DB_DIR) -> dict[str, ProfileModel]:
    """Models of CH1, CH2, CH3 and CL from the stored rows (reference germline rows only if there is no rows file)."""
    import csv  # pylint: disable=import-outside-toplevel

    path = db_dir / "imgt_db" / ROWS_FILENAME
    if path.exists():
        rows: dict[str, list[NumberedRow]] = {domain: [] for domain in C_DOMAINS}
        with path.open(encoding="utf-8") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                rows[row["domain"]].append(NumberedRow(row["ops"], row["residues"]))
    else:
        rows = {domain: list(domain_rows) for domain, domain_rows in reference_rows(db_dir).items()}
    return {domain: build_c_domain_model(domain_rows) for domain, domain_rows in rows.items()}


def number_with_profile(
    query: str, label: str, db_dir: Path = GENE_DB_DIR
) -> Optional[tuple[dict[str, str], dict[int, str]]]:
    """
    IMGT residue mapping and positional mapping (relative to the query) of the C domain with the IMGT label of the
    domain target (CH1, CH2, CH3-CHS, C-REGION, ...) found in the query, None if its conserved cysteines are not
    numbered as such (not an Ig C domain). Query residues around the domain are free flanks.
    """
    domain = DOMAIN_OF_LABEL.get(label)
    if domain is None:
        return None
    result = viterbi(c_domain_models(db_dir)[domain], query)
    mapping = residue_mapping_of(domain, query, result)
    if not mapping or not conserved_cysteines_found(domain, mapping):
        return None
    return mapping, dict(enumerate(mapping.keys(), result.q_start))
