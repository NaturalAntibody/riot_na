"""
Flag reads whose amino-acid translation is split over reading frames (frameshifts: sequencing or PCR indels) using the nucleotide
sequence of the read.

    python -m profile_alignment.eval.frameshift RIOT.jsonl NT.fasta OUT.json [--header H ...]

For the V and J germline assigned by SSW, short germline windows (FR1 start, FR2, FR3, the end of V, J) are searched ungapped in the six
translations of the read. A window "sits" in the frame where it matches best if the identity is >= 0.6. Verdict:
  - frameshift: windows sit in at least two different frames;
  - in_frame: at least two windows sit and all in the same frame;
  - undetermined: fewer than two windows found (read too short or too mutated).
The nucleotide file may contain the reverse complement of the read (the NGS file does); all six frames are searched.
"""

import json
from pathlib import Path

import click
from Bio.Seq import Seq

from riot_na.common.fasta import parse_fasta
from riot_na.config import GENE_DB_DIR

MIN_IDENTITY = 0.6
WINDOW = 12


def germline_aa(species: str, kind: str) -> dict[str, str]:
    base = GENE_DB_DIR / "gene_db" / "aa_genes" / f"{kind}_genes"
    paths = [base / f"{species}.fasta"] if kind == "v" else sorted((base / species).glob("*.fasta"))
    return {r.description.split()[0]: r.seq for r in (r for path in paths for r in parse_fasta(str(path)))}


def translations(nt: str) -> dict[str, str]:
    result = {}
    for strand, seq in (("+", nt), ("-", str(Seq(nt).reverse_complement()))):
        for frame in range(3):
            end = len(seq) - (len(seq) - frame) % 3
            result[f"{strand}{frame}"] = str(Seq(seq[frame:end]).translate())
    return result


def best_frame(window: str, frames: dict[str, str]) -> tuple[str | None, float]:
    best, identity = None, 0.0
    for name, aa in frames.items():
        for start in range(len(aa) - len(window) + 1):
            score = sum(a == b for a, b in zip(window, aa[start : start + len(window)])) / len(window)
            if score > identity:
                best, identity = name, score
    return (best, identity) if identity >= MIN_IDENTITY else (None, identity)


def windows(v: str | None, j: str | None) -> dict[str, str]:
    result = {}
    if v and len(v) >= 60:
        result.update(
            {"V start": v[:WINDOW], "FR2": v[33 : 33 + WINDOW], "FR3": v[60 : 60 + WINDOW], "V end": v[-WINDOW:]}
        )
    if j and len(j) >= WINDOW:
        result["J"] = j[-WINDOW:]
    return result


def verdict(nt: str, v: str | None, j: str | None) -> dict:
    frames = translations(nt)
    found = {}
    for name, window in windows(v, j).items():
        frame, identity = best_frame(window, frames)
        if frame:
            found[name] = (frame, round(identity, 2))
    distinct = {frame for frame, _ in found.values()}
    state = "undetermined" if len(found) < 2 else "frameshift" if len(distinct) > 1 else "in_frame"
    return {"verdict": state, "windows": found}


@click.command()
@click.argument("riot_path", type=click.Path(path_type=Path, exists=True))
@click.argument("nt_path", type=click.Path(path_type=Path, exists=True))
@click.argument("out", type=click.Path(path_type=Path))
@click.option(
    "--headers-file",
    type=click.Path(path_type=Path, exists=True),
    help="only the reads listed in this file, one per line",
)
def main(riot_path: Path, nt_path: Path, out: Path, headers_file: Path | None) -> None:
    wanted = set(headers_file.read_text().split()) if headers_file else set()
    assigned: dict[str, tuple] = {}
    with open(riot_path) as handle:
        for line in handle:
            r = json.loads(line)
            if (
                r["aligner"] == "ssw"
                and r["scheme"] == "imgt"
                and r["mode"] == "single"
                and (not wanted or r["header"] in wanted)
            ):
                assigned[r["header"]] = (r["species"], r["v_call"], r["j_call"])
    nts = {
        r.description.split()[0]: r.seq.upper()
        for r in parse_fasta(str(nt_path))
        if r.description.split()[0] in assigned
    }
    germlines: dict[tuple, dict] = {}
    result = {}
    for h, (species, v_call, j_call) in assigned.items():
        if h not in nts:
            result[h] = {"verdict": "no_nt", "windows": {}}
            continue
        germlines.setdefault((species, "v"), germline_aa(species, "v"))
        germlines.setdefault((species, "j"), germline_aa(species, "j"))
        result[h] = verdict(
            nts[h], germlines[(species, "v")].get(v_call), germlines[(species, "j")].get(j_call) if j_call else None
        )
    out.write_text(json.dumps(result, indent=1))
    counts: dict[str, int] = {}
    for r in result.values():
        counts[r["verdict"]] = counts.get(r["verdict"], 0) + 1
    print(counts)


if __name__ == "__main__":
    main()  # pylint: disable=no-value-for-parameter
