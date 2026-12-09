"""
Markdown cases (differences.md format) for the clean reads where SSW and the HMM (v9) differ in the V-aligned region outside CDR3
(docs/analysis/alternatives_to_replacing_ssw.md, section 7).

    python -m profile_alignment.eval.report_framework_indel_cases BASE.jsonl ANARCI.jsonl CANDIDATES.json FS.json OUT.md

CANDIDATES.json: eval/out/ngs10k_framework_indel_candidates.json (list of [header, v_call, partial, anarci_side, region]); FS: eval/out/ngs10k_framework_indel_frameshift.json (eval/frameshift.py verdicts).
"""

import csv
import json
from collections import Counter
from pathlib import Path

import click

from profile_alignment.eval.compare import load
from profile_alignment.eval.report_cases import (
    Case,
    alignment_block,
    ssw_alignment_columns,
)
from profile_alignment.eval.report_flat_regressions import (
    _key,
    _windows,
    region,
    render,
)
from profile_alignment.eval.vote import anarci_positions, load_anarci, positions

REGION_NAMES = ("fwr1", "cdr1", "fwr2", "cdr2", "fwr3", "cdr3", "fwr4")


def igblast_rows(paths: list[Path]) -> dict[str, dict]:
    rows: dict[str, dict] = {}
    for path in paths:
        with open(path) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                rows[row["sequence_id"]] = row
    return rows


def igblast_regions(row: dict, query: str) -> dict[int, str]:
    """Query residue index -> IgBLAST region (IMGT domain system), by locating the translated region strings in the query."""
    regions: dict[int, str] = {}
    cursor = 0
    segments = [(name, row.get(f"{name}_aa", "").replace("-", "")) for name in REGION_NAMES]
    whole = query.find("".join(s for _, s in segments if s))
    if whole >= 0:
        cursor = whole
    for name, residues in segments:
        if not residues:
            continue
        at = query.find(residues, cursor)
        if at < 0:
            continue
        for i in range(at, at + len(residues)):
            regions[i] = name.upper().replace("WR", "W")
        cursor = at + len(residues)
    return regions


SIDES = {
    "hmm": "ANARCI sides with the HMM",
    "ssw": "ANARCI sides with SSW",
    "tie": "tie / ANARCI numbers none of the differing residues",
}


@click.command()
@click.argument("base_path", type=click.Path(path_type=Path, exists=True))
@click.argument("anarci_path", type=click.Path(path_type=Path, exists=True))
@click.argument("cand_path", type=click.Path(path_type=Path, exists=True))
@click.argument("fs_path", type=click.Path(path_type=Path, exists=True))
@click.argument("out", type=click.Path(path_type=Path))
@click.option(
    "--igblast",
    "igblast_paths",
    multiple=True,
    type=click.Path(path_type=Path, exists=True),
    help="IgBLAST AIRR TSV (-outfmt 19)",
)
def main(base_path, anarci_path, cand_path, fs_path, out, igblast_paths):
    ig = igblast_rows(list(igblast_paths))
    pairs, anarci = load(base_path), load_anarci(anarci_path)
    cands, frames = json.load(open(cand_path)), json.load(open(fs_path))
    clean = [c for c in cands if not c[2] and frames.get(c[0], {}).get("verdict") != "frameshift"]
    counts = Counter(c[3] for c in clean)
    lines = [
        f"{len(clean)} clean reads (SSW numbering from position 1 and to at least 118, in frame, V and J alignments present, no stop codon) "
        "where SSW and the HMM (v9) label differently inside the SSW V alignment outside CDR3. Grouped by which numbering ANARCI supports on "
        f"the differing residues (**bold**): {counts['hmm']} HMM, {counts['ssw']} SSW, {counts['tie']} tie / none. "
        "`·` = residue not numbered; `-` in the germline row = query residue inserted relative to the SSW germline alignment; a column "
        "with a blank residue number is a germline residue missing in the query.",
        "",
    ]
    n = 0
    for side in ("hmm", "ssw", "tie"):
        group = sorted((c for c in clean if c[3] == side), key=lambda c: c[0])
        lines += [f"### 7.{('hmm', 'ssw', 'tie').index(side) + 1} {SIDES[side]} ({len(group)})", ""]
        for header, v_call, _, _, main_region in group:
            n += 1
            r = pairs[(header, "single", 0, "imgt")]
            a, b = r["ssw"], r["profile"]
            query = a["query"]
            ps, pp = positions(a, 0), positions(b, 0)
            pa = anarci_positions(anarci.get(header, {}).get("imgt", []), set(ps) | set(pp))
            v = a["v_aln"]
            diff = [
                i
                for i in set(ps) & set(pp)
                if ps[i] != pp[i] and v["q_start"] <= i < v["q_end"] and region(ps[i], "imgt", a["locus"]) != "CDR3"
            ]
            labels = sorted(ps.values(), key=_key)
            lines += [
                f"#### [ ] FI-{n}. {header}",
                "",
                f"{a['species']} {a['locus']}, {v_call} / {a['j_call']}; {len(query)} aa; SSW numbers {labels[0]}–{labels[-1]}; "
                f"first difference in {main_region}; {len(diff)} residues differ between SSW and the HMM.",
                "",
            ]
            case = Case("imgt", "", query, 0, a["locus"], v_call, a["j_call"], ps, pp, pa)
            case.v_aln, case.j_aln, case.original = a.get("v_aln"), a.get("j_aln"), query
            lines += alignment_block(case)
            ig_row = ig.get(header)
            ig_regions = igblast_regions(ig_row, query) if ig_row else {}
            if ig_row:
                lines += [
                    f"IgBLAST: {ig_row['v_call']} / {ig_row['j_call']}; productive {ig_row['productive']}, V-J in frame {ig_row['vj_in_frame']}; "
                    f"FWR1 `{ig_row['fwr1_aa']}`, CDR1 `{ig_row['cdr1_aa']}`, FWR2 `{ig_row['fwr2_aa']}`, CDR2 `{ig_row['cdr2_aa']}`, FWR3 `{ig_row['fwr3_aa']}`.",
                    "",
                ]
            germline, deletions = ssw_alignment_columns(a, 0)
            for lo, hi in _windows(diff, len(query)):
                lines += render(
                    query,
                    [("SSW", ps), ("HMM v9", pp), ("ANARCI", pa)],
                    set(diff),
                    lo,
                    hi,
                    "imgt",
                    a["locus"],
                    germline,
                    deletions,
                    [("IgBLAST", ig_regions)] if ig_regions else (),
                )
                lines.append("")
    out.write_text("\n".join(lines) + "\n")
    print(out, n)


if __name__ == "__main__":
    main()
