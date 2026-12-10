"""
Number data/therapeutics.csv with riot's SSW scheme aligner and the profile scheme aligner (docs/implementation_details.md, "Evaluation tooling").

SSW germline alignments are computed once per molecule (riot defaults, extend_equal_score=True) and numbered by both
scheme aligners in every scheme, in single domain and multidomain mode. One JSON line per (molecule, mode, domain,
scheme, aligner) with the scheme residue mapping.

    python -m profile_alignment.eval.run_therapeutics --out profile_alignment/eval/out/therapeutics.jsonl
"""

import csv
import json
import multiprocessing as mp
import time
from pathlib import Path
from typing import Any, Optional

import click
from tqdm import tqdm

from riot_na.airr.airr_builder_aa import AirrBuilderAA
from riot_na.api.domain_numbering import number_domain_aa
from riot_na.api.multidomain_riot_numbering import create_multidomain_riot_aa
from riot_na.api.riot_numbering import create_riot_aa
from riot_na.data.model import (
    AirrRearrangementEntryAA,
    AlignmentsAA,
    Scheme,
    SegmentedAirrRearrangementEntryAA,
)
from riot_na.schemes.profile.aligner import ProfileSchemeAligner
from riot_na.schemes.profile.params import ProfileParams
from riot_na.schemes.scheme_alignment import SchemeAligner

REPO = Path(__file__).resolve().parents[2]
THERAPEUTICS = REPO / "data" / "therapeutics.csv"

_state: dict[str, Any] = {}
_options: dict[str, bool] = {}


def _init(params_json: Optional[str], single_only: bool = False) -> None:
    _options["single_only"] = single_only
    params = ProfileParams(**json.loads(params_json)) if params_json else ProfileParams()
    _state["single"] = create_riot_aa()
    _state["multi"] = create_multidomain_riot_aa()
    _state["aligners"] = {"ssw": SchemeAligner(), "profile": ProfileSchemeAligner(params=params)}


def _alignment(alignment) -> Optional[dict]:
    if alignment is None:
        return None
    return {
        "q_start": alignment.q_start,
        "q_end": alignment.q_end,
        "t_start": alignment.t_start,
        "t_end": alignment.t_end,
        "cigar": str(alignment.cigar),
        "t_seq": alignment.t_seq,
    }


def _number(alignments: AlignmentsAA, header: str, sequence: str, mode: str, domain: int, segment) -> list[dict]:
    records = []
    for scheme in Scheme:
        for name, aligner in _state["aligners"].items():
            if mode == "single":
                entry: AirrRearrangementEntryAA = AirrRearrangementEntryAA(
                    sequence_header=header, sequence_aa=sequence, numbering_scheme=scheme.value
                )
            else:
                entry = SegmentedAirrRearrangementEntryAA(
                    sequence_header=header,
                    sequence_aa=sequence[segment[0] : segment[1]],
                    numbering_scheme=scheme.value,
                    query_sequence=sequence,
                    segment_start=segment[0] + 1,
                    segment_end=segment[1],
                )
            started = time.perf_counter()
            try:
                result = number_domain_aa(AirrBuilderAA(entry), alignments, aligner, scheme, True, None)
                mapping, exc = result.scheme_residue_mapping, result.exc
            except Exception as err:  # pylint: disable=broad-except
                result, mapping, exc = None, None, f"{type(err).__name__}: {err}"
            records.append(
                {
                    "header": header,
                    "mode": mode,
                    "domain": domain,
                    "segment": segment,
                    "scheme": scheme.value,
                    "aligner": name,
                    "species": alignments.v.species.value if alignments.v else None,
                    "locus": alignments.v.locus.value if alignments.v else None,
                    "v_call": alignments.v.target_id if alignments.v else None,
                    "j_call": alignments.j.target_id if alignments.j else None,
                    "query": alignments.v.q_seq if alignments.v else sequence,
                    # raw SSW germline alignments (J coordinates are relative to the query after the V alignment)
                    "v_aln": _alignment(alignments.v),
                    "j_aln": _alignment(alignments.j),
                    "mapping": mapping,
                    "exc": exc,
                    "seconds": time.perf_counter() - started,
                }
            )
    return records


def process(molecule: tuple[str, str]) -> list[dict]:
    header, sequence = molecule
    sequence = sequence.upper()
    records: list[dict] = []
    single = _state["single"].vjc_aligner_aa.produce_aa_alignments(sequence, extend_equal_score=True)
    if single.v:
        records += _number(single, header, sequence, "single", 0, None)
    if _options.get("single_only"):
        return records
    domains = _state["multi"].segment_vjc_aligner_aa.produce_aa_alignments(sequence, extend_equal_score=True)
    for i, domain in enumerate(domains or []):
        if domain.alignments.v:
            records += _number(
                domain.alignments, header, sequence, "multi", i, (domain.segment_start, domain.segment_end)
            )
    return records


def read_molecules(limit: Optional[int] = None, fasta: Optional[Path] = None) -> list[tuple[str, str]]:
    if fasta:
        from riot_na.common.fasta import (
            parse_fasta,  # pylint: disable=import-outside-toplevel
        )

        molecules = [(r.description.split()[0], r.seq) for r in parse_fasta(str(fasta))]
        return molecules[:limit] if limit else molecules
    with open(THERAPEUTICS, newline="") as handle:
        rows = list(csv.DictReader(handle))
    molecules = [(f"{r['therapeutic']}|{r['molecule_name']}", r["molecule_sequence"]) for r in rows]
    return molecules[:limit] if limit else molecules


@click.command()
@click.option("--out", type=click.Path(path_type=Path), required=True)
@click.option("--limit", type=int, default=None)
@click.option(
    "--fasta",
    type=click.Path(path_type=Path),
    default=None,
    help="number this amino-acid FASTA instead of therapeutics.csv",
)
@click.option("--single-only", is_flag=True, help="skip the multidomain mode")
@click.option("--ncpu", type=int, default=8)
@click.option("--params", "params_json", type=str, default=None, help="ProfileParams overrides as JSON")
def main(
    out: Path, limit: Optional[int], fasta: Optional[Path], single_only: bool, ncpu: int, params_json: Optional[str]
) -> None:
    _options["single_only"] = single_only
    molecules = read_molecules(limit, fasta)
    out.parent.mkdir(parents=True, exist_ok=True)
    with mp.Pool(ncpu, initializer=_init, initargs=(params_json, single_only)) as pool, open(out, "w") as handle:
        for records in tqdm(pool.imap(process, molecules, chunksize=4), total=len(molecules)):
            for record in records:
                handle.write(json.dumps(record) + "\n")


if __name__ == "__main__":
    main()  # pylint: disable=no-value-for-parameter
