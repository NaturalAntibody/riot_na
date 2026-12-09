"""
Generate per-scheme case reports: domains where the profile HMM numbering differs from riot's SSW numbering and/or
from ANARCI (docs/cases/therapeutics/<scheme>/differences.md).

    python -m profile_alignment.eval.report_cases RIOT.jsonl ANARCI.jsonl profile_alignment/docs/cases --run v7

Multidomain mode is used (it covers every domain of every molecule). Identical domain sequences are reported once,
with all molecules listed. Residues are compared only where the compared tools both number them; residues numbered
by the HMM but not by SSW (or the reverse) are reported as coverage differences. ANARCI coverage is not compared
(ANARCI often leaves terminal residues unnumbered).
"""

import json
import re
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path

import click

from profile_alignment.eval.compare import load
from profile_alignment.eval.vote import anarci_positions, load_anarci, positions
from riot_na.alignment.alignment_utils import unfold_cigar
from riot_na.common.fasta import parse_fasta
from riot_na.data.model import ChainType, Locus, Scheme
from riot_na.data.scheme_regions import get_region

CATEGORIES = {
    "hmm_eq_anarci": "HMM = ANARCI ≠ SSW",
    "hmm_eq_ssw": "HMM = SSW ≠ ANARCI",
    "ssw_eq_anarci": "SSW = ANARCI ≠ HMM",
    "all_differ": "all three differ",
    "coverage": "HMM and SSW number different residues (labels otherwise equal)",
}
CONTEXT = 3
MAX_COLUMNS = 18


@dataclass
class Case:
    scheme: str
    category: str
    query: str
    offset: int
    locus: str
    v_call: str
    j_call: str
    ssw: dict[int, str]
    hmm: dict[int, str]
    anarci: dict[int, str]
    # raw SSW germline alignment: query index -> (germline residue, op M/I); germline residues missing in the query
    # (op D), keyed by the query index they precede
    germline: dict[int, tuple[str, str]] = field(default_factory=dict)
    deletions: dict[int, list[str]] = field(default_factory=dict)
    headers: list[str] = field(default_factory=list)
    v_aln: dict | None = None  # raw SSW alignments of the first molecule (query = `query` of the record)
    j_aln: dict | None = None
    original: str = ""
    frame: dict | None = None
    original_number: str = ""  # heading number of the case in the full differences.md (split reports)
    strict: dict[int, str] | None = None  # HMM labels with strict_scheme_alignment (only filled for some reports)


def ssw_alignment_columns(record: dict, offset: int) -> tuple[dict[int, tuple[str, str]], dict[int, list[str]]]:
    """Germline residue and op per query residue (absolute index) from the raw SSW V and J alignments."""
    germline: dict[int, tuple[str, str]] = {}
    deletions: dict[int, list[str]] = defaultdict(list)
    v, j = record.get("v_aln"), record.get("j_aln")
    for alignment, base in ((v, offset), (j, offset + v["q_end"] if v else None)):
        if alignment is None or base is None:
            continue
        i, t = base + alignment["q_start"], alignment["t_start"]
        for op in unfold_cigar(alignment["cigar"]):
            if op == "M":
                germline[i] = (alignment["t_seq"][t], "M")
                i, t = i + 1, t + 1
            elif op == "I":
                germline[i] = ("-", "I")
                i += 1
            elif op == "D":
                deletions[i].append(alignment["t_seq"][t])
                t += 1
    return germline, dict(deletions)


def region(label: str, scheme: str, locus: str) -> str:
    try:
        return get_region(int(label.split(".")[0]), Scheme(scheme), ChainType.from_locus(Locus(locus))).value.upper()
    except Exception:  # pylint: disable=broad-except
        return "?"


def classify(ssw: dict[int, str], hmm: dict[int, str], anarci: dict[int, str]) -> str | None:
    def differ(a, b):
        return any(a[i] != b[i] for i in set(a) & set(b))

    hmm_ssw, hmm_anarci, ssw_anarci = differ(hmm, ssw), differ(hmm, anarci), differ(ssw, anarci)
    if not hmm_ssw and not hmm_anarci:
        return "coverage" if set(hmm) != set(ssw) else None
    if hmm_ssw and not hmm_anarci:
        return "hmm_eq_anarci"
    if hmm_anarci and not hmm_ssw:
        return "hmm_eq_ssw"
    return "ssw_eq_anarci" if not ssw_anarci else "all_differ"


def _strictly_all_differ(case: Case) -> bool:
    common = set(case.ssw) & set(case.hmm) & set(case.anarci)
    return any(case.hmm[i] != case.anarci[i] for i in common) and any(case.ssw[i] != case.anarci[i] for i in common)


def diff_indices(case: Case) -> list[int]:
    rows = (case.ssw, case.hmm, case.anarci) + ((case.strict,) if case.strict is not None else ())
    indices = sorted(set().union(*rows) - set(case.anarci) | set(case.ssw) | set(case.hmm) | set(case.strict or {}))
    result = []
    for i in indices:
        labels = {row[i] for row in rows if i in row}
        if (
            len(labels) > 1
            or ((i in case.ssw) != (i in case.hmm))
            or (case.strict is not None and (i in case.strict) != (i in case.hmm))
        ):
            result.append(i)
    return result


def clusters(indices: list[int]) -> list[tuple[int, int]]:
    result: list[tuple[int, int]] = []
    for i in indices:
        if result and i - result[-1][1] <= 2 * CONTEXT + 1:
            result[-1] = (result[-1][0], i)
        else:
            result.append((i, i))
    return result


def render_window(case: Case, start: int, end: int, max_columns: int = MAX_COLUMNS) -> list[str]:
    covered = set(case.ssw) | set(case.hmm) | set(case.strict or {})
    lo = max(min(covered), start - CONTEXT)
    hi = min(max(covered), end + CONTEXT)
    # alignment columns: germline residues missing in the query (D) get their own column before the next query residue
    columns: list = []
    for i in range(lo, hi + 1):
        if i > lo:
            columns += [("D", i, residue) for residue in case.deletions.get(i, [])]
        columns.append(("Q", i, None))
    if len(columns) > max_columns:
        # long runs (e.g. a whole CDR3+FR4 numbered by one tool only): show both ends
        columns = columns[: max_columns // 2] + [None] + columns[-max_columns // 2 :]
    diffs = set(diff_indices(case))

    def row(name: str, value) -> str:
        cells = []
        for column in columns:
            if column is None:
                cells.append("…")
                continue
            kind, i, residue = column
            text = value(kind, i, residue)
            cells.append(f"**{text}**" if kind == "Q" and i in diffs and text else text)
        return f"| {name} | " + " | ".join(cells) + " |"

    def label(labels):
        return lambda kind, i, _: labels.get(i, "·") if kind == "Q" else ""

    def label_region(labels):
        return lambda kind, i, _: region(labels[i], case.scheme, case.locus) if kind == "Q" and i in labels else ""

    def germline(kind, i, residue):
        if kind == "D":
            return residue
        return case.germline[i][0] if i in case.germline else ""

    def op(kind, i, _):
        if kind == "D":
            return "D"
        return case.germline[i][1] if i in case.germline else ""

    def query(kind, i, _):
        if kind == "D":
            return "-"
        return case.query[i - case.offset] if 0 <= i - case.offset < len(case.query) else "?"

    header = ["…" if c is None else (str(c[1] + 1) if c[0] == "Q" else "") for c in columns]
    return [
        "| query residue # | " + " | ".join(header) + " |",
        "|---" * (len(columns) + 1) + "|",
        row("germline", germline),
        row("SSW alignment", op),
        row("query", query),
        row("SSW", label(case.ssw)),
        row("HMM" if case.strict is None else "HMM default", label(case.hmm)),
        *([row("HMM strict", label(case.strict))] if case.strict is not None else []),
        row("ANARCI", label(case.anarci)),
        row("SSW region", label_region(case.ssw)),
        row("HMM region" if case.strict is None else "HMM default region", label_region(case.hmm)),
        *([row("HMM strict region", label_region(case.strict))] if case.strict is not None else []),
        row("ANARCI region", label_region(case.anarci)),
    ]


def summary(case: Case) -> str:
    """One-line description of the differences in scheme labels."""
    parts = []
    for i in diff_indices(case):
        residue = case.query[i - case.offset]
        parts.append(f"{residue}{i + 1}: {case.ssw.get(i, '·')}/{case.hmm.get(i, '·')}/{case.anarci.get(i, '·')}")
    text = ", ".join(parts[:6])
    return text + (f", … ({len(parts)} residues)" if len(parts) > 6 else "")


def collect(
    riot_path: Path,
    anarci_path: Path,
    mode: str,
    productive_only: bool = False,
    originals: dict | None = None,
    frames: dict | None = None,
) -> dict[str, list[Case]]:
    pairs = load(riot_path)
    anarci = load_anarci(anarci_path)
    unique: dict[tuple, Case] = {}
    for (header, m, _, scheme), records in sorted(pairs.items()):
        if m != mode or len(records) < 2:
            continue
        ssw_record, hmm_record = records["ssw"], records["profile"]
        if productive_only and ("*" in hmm_record["query"] or "X" in hmm_record["query"]):
            continue
        offset = ssw_record["segment"][0] if ssw_record["segment"] else 0
        ssw, hmm = positions(ssw_record, offset), positions(hmm_record, offset)
        if not ssw and not hmm:
            continue
        anarci_labels = anarci_positions(anarci.get(header, {}).get(scheme, []), set(ssw) | set(hmm))
        category = classify(ssw, hmm, anarci_labels)
        if category is None:
            continue
        lo = min(set(ssw) | set(hmm)) - offset
        hi = max(set(ssw) | set(hmm)) - offset
        key = (scheme, hmm_record["query"][lo : hi + 1], tuple(sorted(hmm.values())), tuple(sorted(ssw.values())))
        if key not in unique:
            unique[key] = Case(
                scheme=scheme,
                category=category,
                query=hmm_record["query"],
                offset=offset,
                locus=hmm_record["locus"],
                v_call=hmm_record["v_call"],
                j_call=hmm_record["j_call"],
                ssw=ssw,
                hmm=hmm,
                anarci=anarci_labels,
            )
            unique[key].germline, unique[key].deletions = ssw_alignment_columns(ssw_record, offset)
            unique[key].v_aln, unique[key].j_aln = ssw_record["v_aln"], ssw_record["j_aln"]
            unique[key].original = (originals or {}).get(header, hmm_record["query"])
            unique[key].frame = (frames or {}).get(header)
        unique[key].headers.append(header)
    by_scheme: dict[str, list[Case]] = defaultdict(list)
    for case in unique.values():
        by_scheme[case.scheme].append(case)
    return by_scheme


def render_alignment(query: str, q0: int, aln: dict) -> list[str]:
    """Three text lines (query, ops, germline) of a raw SSW alignment; q0 = index of the first aligned query residue."""
    import re  # pylint: disable=import-outside-toplevel

    q, t, ops = [], [], []
    qi, ti = q0, aln["t_start"]
    for count, op in re.findall(r"(\d+)([MID=X])", aln["cigar"]):
        for _ in range(int(count)):
            if op in "M=X":
                q.append(query[qi]), t.append(aln["t_seq"][ti]), ops.append(
                    "|" if query[qi] == aln["t_seq"][ti] else "."
                )
                qi, ti = qi + 1, ti + 1
            elif op == "I":
                q.append(query[qi]), t.append("-"), ops.append(" ")
                qi += 1
            else:
                q.append("-"), t.append(aln["t_seq"][ti]), ops.append(" ")
                ti += 1
    return ["query    " + "".join(q), "         " + "".join(ops), "germline " + "".join(t)]


def alignment_block(case: Case) -> list[str]:
    lines: list[str] = []
    if case.original:
        lines += [f"Original query ({len(case.original)} aa):", "", "```", case.original, "```", ""]
    if case.frame:
        windows = ", ".join(f"{name} {frame} ({identity})" for name, (frame, identity) in case.frame["windows"].items())
        lines += [
            f"Reading frame check: **{case.frame['verdict']}**"
            + (f" (germline windows: {windows})" if windows else ""),
            "",
        ]
    if case.v_aln:
        a = case.v_aln
        lines += [
            f"SSW V alignment, {case.v_call}: query {a['q_start'] + 1}–{a['q_end']}, germline {a['t_start'] + 1}–{a['t_end']} (`|` identical, `.` mismatch):",
            "",
            "```",
            *render_alignment(case.query, a["q_start"], a),
            "```",
            "",
        ]
    if case.j_aln and case.v_aln:
        a = case.j_aln
        start = case.v_aln["q_end"] + a["q_start"]
        lines += [
            f"SSW J alignment, {case.j_call}: query {start + 1}–{start + (a['q_end'] - a['q_start'])}, germline {a['t_start'] + 1}–{a['t_end']}:",
            "",
            "```",
            *render_alignment(case.query, start, a),
            "```",
            "",
        ]
    elif case.v_aln:
        lines += ["No SSW J alignment.", ""]
    return lines


def first_region(case: Case) -> str:
    indices = diff_indices(case)
    label = (case.hmm.get(indices[0]) or case.ssw.get(indices[0])) if indices else None
    return region(label, case.scheme, case.locus) if label else "?"


def write_scheme(
    directory: Path,
    scheme: str,
    cases: list[Case],
    run: str,
    mode: str,
    source: str = "data/therapeutics.csv",
    file_name: str = "differences.md",
    title: str | None = None,
    max_columns: int = MAX_COLUMNS,
    numbering_file: str = "differences.md",
) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    # review ticks set by hand in an existing report survive regeneration: `### [x] IMGT-3. <first molecule>` -> ticks[<first molecule>]
    existing = directory / file_name
    ticks: dict[str, str] = {}
    if existing.exists():
        ticks = {m[1]: m[0] for m in re.findall(r"^### \[(.)\] \S+?\. (\S+)", existing.read_text(), re.M)}
    lines = (
        [
            title or f"# {scheme.upper()}: HMM vs riot SSW vs ANARCI",
            "",
            f"Generated by `profile_alignment/eval/report_cases.py` from evaluation run **{run}** ({mode} mode, "
            f"`{source}`). Do not edit by hand; review notes go to `../review_notes.md`.",
            "",
            "Legend:",
            "",
            "- Columns are SSW alignment columns: one per query residue, plus an",
            "  unnumbered column for each germline residue the query lacks.",
            "- The header row `query residue #` is the residue's position in the molecule sequence (1-based), **not** a scheme",
            "  position. Scheme positions are in the SSW / HMM / ANARCI rows.",
            "- Rows:",
            "  - `germline`: the residue of the SSW-assigned V or J germline aligned to the column (raw Smith-Waterman",
            "    alignment, before riot extends it); empty where no germline is aligned (CDR3 between V and J, flanks).",
            "  - `SSW alignment`: the Smith-Waterman op. `M` = aligned (match or mismatch); `I` = query residue absent in the",
            "    germline; `D` = germline residue absent in the query.",
            "  - `query`: the query residue (`-` in a `D` column).",
            "  - `SSW`, `HMM`, `ANARCI`: each tool's label. `·` = residue not numbered.",
            "  - `… region`: the region of that tool's label, by riot's CDR definition for the scheme.",
            "- **Bold** = the tools differ there.",
            "- Identical domain sequences are listed once, with all molecules.",
            "- ANARCI coverage is not compared: it often leaves terminal residues unnumbered.",
            "- Summary format: `<residue><index>: SSW/HMM/ANARCI`.",
            *(
                [
                    "- `HMM default` is the HMM with the current window; `HMM strict` runs it with `strict_scheme_alignment` (only the span of the",
                    "  assigned germlines; residues past it are not numbered, `·`). Regions are shown for both.",
                ]
                if any(c.strict is not None for c in cases)
                else []
            ),
            "",
            "## Summary",
            "",
        ]
        + (
            [
                "Most CDR1 cases of the group `HMM = SSW ≠ ANARCI` are kappa CDR-L1 loops one residue short: riot and the HMM",
                "leave the insertion site empty (Kabat L27, Chothia/Martin L30, PLAN D21), ANARCI deletes forward from it (L28 /",
                "L31). An expected difference of convention; see `../germline_mappings.md`, Problem 1.",
                "",
            ]
            if scheme != "imgt"
            else []
        )
        + [
            "| category | cases | by first differing region (HMM) |",
            "|---|---|---|",
        ]
    )
    for category, title in CATEGORIES.items():
        selected = [c for c in cases if c.category == category]
        regions: dict[str, int] = defaultdict(int)
        for case in selected:
            regions[first_region(case)] += 1
        region_text = ", ".join(f"{r} {n}" for r, n in sorted(regions.items(), key=lambda x: -x[1]))
        lines.append(f"| {title} | {len(selected)} | {region_text} |")
    lines.append("")

    number = 0
    for category, title in CATEGORIES.items():
        selected = sorted(
            (c for c in cases if c.category == category), key=lambda c: (first_region(c), c.locus, c.headers[0])
        )
        if not selected:
            continue
        lines += [f"## {title}", ""]
        for case in selected:
            number += 1
            names = "; ".join(case.headers[:4]) + (f" (+{len(case.headers) - 4} more)" if len(case.headers) > 4 else "")
            lines += [
                # split reports keep the case id of the full list (`numbering_file`), so one case has one id everywhere
                f"### [{ticks.get(case.headers[0], ' ')}] {case.original_number or f'{scheme.upper()}-{number}'}. {names}",
                "",
                f"{case.locus.upper()}, {case.v_call} / {case.j_call or '—'}, first difference in "
                f"{first_region(case)}. {summary(case)}",
                "",
            ]
            lines += alignment_block(case)
            for start, end in clusters(diff_indices(case)):
                lines += render_window(case, start, end, max_columns) + [""]
    (directory / file_name).write_text("\n".join(lines) + "\n")


def _subset(case: Case) -> str:
    if case.frame and case.frame["verdict"] == "frameshift":
        return "frameshift"
    return "no_j" if case.j_aln is None else "rest"


def _add_strict(cases: list[Case], scheme: str, overrides: dict | None = None) -> None:
    """HMM labels with strict_scheme_alignment for each case (runs riot's SSW and the profile aligner on the original query)."""
    from profile_alignment.eval.report_strict import (
        hmm_labels,  # pylint: disable=import-outside-toplevel
    )
    from riot_na.api.riot_numbering import (
        create_riot_aa,  # pylint: disable=import-outside-toplevel
    )
    from riot_na.data.model import Scheme  # pylint: disable=import-outside-toplevel

    riot = create_riot_aa()
    for case in cases:
        case.strict, _, _ = hmm_labels(riot, case.original or case.query, True, Scheme(scheme), overrides)


@click.command()
@click.argument("riot_path", type=click.Path(path_type=Path, exists=True))
@click.argument("anarci_path", type=click.Path(path_type=Path, exists=True))
@click.argument("out_dir", type=click.Path(path_type=Path))
@click.option("--run", default="v7")
@click.option("--mode", default="multi")
@click.option("--source", default="data/therapeutics.csv", help="description of the data set for the report header")
@click.option("--productive-only", is_flag=True, help="skip queries containing * or X")
@click.option("--only-category", multiple=True, type=click.Choice(list(CATEGORIES)), help="keep only these categories")
@click.option(
    "--strict",
    is_flag=True,
    help="all_differ only where, on residues numbered by all three, ANARCI matches neither SSW nor HMM",
)
@click.option(
    "--fasta",
    type=click.Path(path_type=Path, exists=True),
    default=None,
    help="original query sequences (amino-acid FASTA)",
)
@click.option(
    "--frameshift", type=click.Path(path_type=Path, exists=True), default=None, help="JSON of eval/frameshift.py"
)
@click.option(
    "--subset",
    type=click.Choice(["frameshift", "no_j", "rest"]),
    default=None,
    help="needs --frameshift; no_j adds HMM strict columns",
)
@click.option(
    "--hmm-params",
    default=None,
    help="ProfileParams overrides (JSON) for the HMM strict column, to match the evaluated run, e.g. v9: boundary_md_scale 1.0",
)
@click.option(
    "--numbering-file",
    default="differences.md",
    help="full list (in the scheme folder) whose case numbers the split reports quote",
)
@click.option("--file-name", default="differences.md")
@click.option("--title", default=None)
@click.option("--max-columns", type=int, default=MAX_COLUMNS)
@click.option("--schemes", default=None, help="comma-separated schemes to write (default all)")
def main(
    riot_path: Path,
    anarci_path: Path,
    out_dir: Path,
    run: str,
    mode: str,
    source: str,
    productive_only: bool,
    only_category: tuple,
    strict: bool,
    fasta: Path | None,
    frameshift: Path | None,
    subset: str | None,
    hmm_params: str | None,
    numbering_file: str,
    file_name: str,
    title: str | None,
    max_columns: int,
    schemes: str | None,
) -> None:
    originals = {r.description.split()[0]: r.seq for r in parse_fasta(str(fasta))} if fasta else None
    frames = json.loads(frameshift.read_text()) if frameshift else None
    for scheme, cases in sorted(collect(riot_path, anarci_path, mode, productive_only, originals, frames).items()):
        if schemes and scheme not in schemes.split(","):
            continue
        if only_category:
            cases = [c for c in cases if c.category in only_category]
        if strict:
            cases = [c for c in cases if c.category == "all_differ" and _strictly_all_differ(c)]
        if subset:
            cases = [c for c in cases if _subset(c) == subset]
            full = out_dir / scheme / numbering_file
            numbers = (
                dict(re.findall(r"^### (?:\[.\] )?(\S+?)\. (\S+)", full.read_text(), re.M)[::-1])
                if full.exists()
                else {}
            )
            for c in cases:
                c.original_number = numbering_file.removesuffix(".md") + ": " if False else ""
                c.original_number = (
                    next(
                        (
                            n
                            for h, n in (
                                (h, n) for n, h in re.findall(r"^### (?:\[.\] )?(\S+?)\. (\S+)", full.read_text(), re.M)
                            )
                            if h == c.headers[0]
                        ),
                        "",
                    )
                    if full.exists()
                    else ""
                )
            if subset == "no_j":
                _add_strict(cases, scheme, json.loads(hmm_params) if hmm_params else None)
        write_scheme(out_dir / scheme, scheme, cases, run, mode, source, file_name, title, max_columns, numbering_file)
        print(scheme, len(cases))


if __name__ == "__main__":
    main()  # pylint: disable=no-value-for-parameter
