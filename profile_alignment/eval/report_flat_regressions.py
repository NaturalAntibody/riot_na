"""
Cases where an HMM variant loses agreement with SSW: v9 numbering = SSW, the variant's numbering differs. One markdown
document, partial reads (SSW numbering starts after position 1 or ends before 118) and normal reads separately, each case
shown before (v9) and after (variant) next to SSW and ANARCI.

    python -m profile_alignment.eval.report_flat_regressions BASE.jsonl VARIANT.jsonl ANARCI.jsonl OUT.md \
        [--variant-name flat_cdr_loops] [--scheme imgt]
"""

from pathlib import Path

import click

from profile_alignment.eval.compare import load
from profile_alignment.eval.report_cases import (
    Case,
    alignment_block,
    ssw_alignment_columns,
)
from profile_alignment.eval.vote import anarci_positions, load_anarci, positions
from riot_na.data.model import ChainType, Locus, Scheme
from riot_na.data.scheme_regions import get_region

CONTEXT = 3
MAX_COLUMNS = 30


def region(label: str, scheme: str, locus: str) -> str:
    try:
        return get_region(int(label.split(".")[0]), Scheme(scheme), ChainType.from_locus(Locus(locus))).value.upper()
    except Exception:  # pylint: disable=broad-except
        return "?"


def _key(label: str) -> list[int]:
    return [int(t) for t in label.split(".")]


def _windows(indices: list[int], length: int) -> list[tuple[int, int]]:
    windows: list[tuple[int, int]] = []
    for i in sorted(indices):
        lo, hi = max(0, i - CONTEXT), min(length, i + CONTEXT + 1)
        if windows and lo <= windows[-1][1] + 2:
            windows[-1] = (windows[-1][0], hi)
        else:
            windows.append((lo, hi))
    return windows


def render(query, rows, bold, start, end, scheme, locus, germline, deletions, extra_regions=()):
    """Table over query residues start..end; germline residues missing in the query (SSW op D) get their own column."""
    columns: list = []
    for i in range(start, end):
        if i > start:
            columns += [("D", i, r) for r in deletions.get(i, [])]
        columns.append(("Q", i, None))
    if len(columns) > MAX_COLUMNS:
        columns = columns[: MAX_COLUMNS // 2] + [None] + columns[-MAX_COLUMNS // 2 :]

    def row(name, value):
        cells = []
        for column in columns:
            if column is None:
                cells.append("…")
                continue
            kind, i, residue = column
            text = value(kind, i, residue)
            cells.append(f"**{text}**" if kind == "Q" and i in bold and text else text)
        return f"| {name} | " + " | ".join(cells) + " |"

    def label(labels):
        return lambda kind, i, _: labels.get(i, "·") if kind == "Q" else ""

    def label_region(labels):
        return lambda kind, i, _: region(labels[i], scheme, locus) if kind == "Q" and i in labels else ""

    header = ["…" if c is None else (str(c[1] + 1) if c[0] == "Q" else "") for c in columns]
    out = [
        "| query residue # | " + " | ".join(header) + " |",
        "|---" * (len(columns) + 1) + "|",
        row("germline", lambda k, i, r: r if k == "D" else (germline[i][0] if i in germline else "")),
        row("SSW alignment", lambda k, i, r: "D" if k == "D" else (germline[i][1] if i in germline else "")),
        row("query", lambda k, i, r: "-" if k == "D" else query[i]),
    ]
    out += [row(name, label(labels)) for name, labels in rows]
    out += [row(f"{name} region", label_region(labels)) for name, labels in rows]
    out += [
        row(f"{name} region", lambda k, i, r, regs=regs: regs.get(i, "·") if k == "Q" else "")
        for name, regs in extra_regions
    ]
    return out


@click.command()
@click.argument("base_path", type=click.Path(path_type=Path, exists=True))
@click.argument("variant_path", type=click.Path(path_type=Path, exists=True))
@click.argument("anarci_path", type=click.Path(path_type=Path, exists=True))
@click.argument("out", type=click.Path(path_type=Path))
@click.option("--variant-name", default="variant")
@click.option("--base-name", default="v9")
@click.option("--scheme", default="imgt")
def main(
    base_path: Path, variant_path: Path, anarci_path: Path, out: Path, variant_name: str, base_name: str, scheme: str
):
    base, variant, anarci = load(base_path), load(variant_path), load_anarci(anarci_path)
    cases = {"partial": [], "normal": []}
    for key, pair in base.items():
        if key[3] != scheme or key not in variant or "profile" not in pair or "ssw" not in pair:
            continue
        ssw_rec, old_rec, new_rec = pair["ssw"], pair["profile"], variant[key]["profile"]
        if old_rec["mapping"] != ssw_rec["mapping"] or new_rec["mapping"] == ssw_rec["mapping"]:
            continue
        labels = list((ssw_rec["mapping"] or {}))
        if not labels:
            continue
        partial = _key(min(labels, key=_key))[0] > 1 or _key(max(labels, key=_key))[0] < 118
        cases["partial" if partial else "normal"].append(key)

    lines = [
        f"# {scheme.upper()}, NGS: regressions of `{variant_name}` against {base_name}",
        "",
        f"Domains where the {base_name} HMM numbering equals SSW and the `{variant_name}` numbering does not. "
        f"Partial reads: the SSW numbering starts after position 1 or ends before position 118. "
        f"Each case shows SSW, ANARCI, the {base_name} HMM (before) and the `{variant_name}` HMM (after) on the residues where "
        f"{base_name} and `{variant_name}` differ (**bold**), with 3 residues of context. `·` = residue not numbered.",
        "",
        f"| group | cases |",
        "|---|---|",
        f"| partial reads | {len(cases['partial'])} |",
        f"| normal reads | {len(cases['normal'])} |",
        "",
    ]
    for group, title in (("partial", "Partial reads"), ("normal", "Normal reads")):
        lines += [f"## {title} ({len(cases[group])})", ""]
        for n, key in enumerate(sorted(cases[group]), 1):
            header = key[0]
            ssw_rec, old_rec, new_rec = base[key]["ssw"], base[key]["profile"], variant[key]["profile"]
            query = ssw_rec["query"]
            ssw, old, new = positions(ssw_rec, 0), positions(old_rec, 0), positions(new_rec, 0)
            ana = anarci_positions(anarci.get(header, {}).get(scheme, []), set(ssw) | set(old))
            diff = [i for i in set(old) | set(new) if old.get(i) != new.get(i)]
            labels = sorted(ssw.values(), key=_key)
            span = f"SSW numbers {labels[0]}–{labels[-1]}"
            lines += [
                f"### [ ] {group[0].upper()}{n}. {header}",
                "",
                f"{ssw_rec['species']} {ssw_rec['locus']}, {ssw_rec['v_call']} / {ssw_rec['j_call']}; {len(query)} aa; {span}; "
                f"{len(diff)} residues differ between {base_name} and `{variant_name}`.",
                "",
            ]
            case = Case(scheme, "", query, 0, ssw_rec["locus"], ssw_rec["v_call"], ssw_rec["j_call"], ssw, old, ana)
            case.v_aln, case.j_aln = ssw_rec.get("v_aln"), ssw_rec.get("j_aln")
            case.original = query
            lines += alignment_block(case)
            for aln, name in ((case.v_aln, "V"), (case.j_aln, "J")):
                if aln:
                    lines += [f"SSW {name} CIGAR: `{aln['cigar']}`", ""]
            germline, deletions = ssw_alignment_columns(ssw_rec, 0)
            for lo, hi in _windows(diff, len(query)):
                lines += render(
                    query,
                    [("SSW", ssw), ("ANARCI", ana), (f"HMM {base_name}", old), (f"HMM {variant_name}", new)],
                    set(diff),
                    lo,
                    hi,
                    scheme,
                    ssw_rec["locus"],
                    germline,
                    deletions,
                )
                lines.append("")
    out.write_text("\n".join(lines) + "\n")
    print(out, {g: len(v) for g, v in cases.items()})


if __name__ == "__main__":
    main()
