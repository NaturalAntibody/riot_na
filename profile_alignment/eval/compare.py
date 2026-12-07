"""
Compare SSW vs profile scheme residue mappings from run_therapeutics output (docs/implementation_details.md, "Evaluation tooling").

Classifies every differing domain by the regions where the numberings disagree and prints examples.

    python -m profile_alignment.eval.compare profile_alignment/eval/out/therapeutics_v1.jsonl [--examples 3]
"""

import json
from collections import Counter, defaultdict
from pathlib import Path
from typing import Optional

import click

from riot_na.data.model import ChainType, Locus, Scheme
from riot_na.data.scheme_regions import get_region


def load(path: Path) -> dict[tuple, dict[str, dict]]:
    pairs: dict[tuple, dict[str, dict]] = defaultdict(dict)
    with open(path) as handle:
        for line in handle:
            record = json.loads(line)
            key = (record["header"], record["mode"], record["domain"], record["scheme"])
            pairs[key][record["aligner"]] = record
    return pairs


def region_of(label: str, scheme: str, locus: Optional[str]) -> str:
    chain = ChainType.from_locus(Locus(locus)) if locus else ChainType.HEAVY
    position = int(label.split(".")[0])
    try:
        return get_region(position, Scheme(scheme), chain).value
    except Exception:  # pylint: disable=broad-except
        return "out"


def residue_labels(record: dict) -> dict[int, str]:
    """Query residue index -> label, by matching the mapping residues to the query in order."""
    mapping = record["mapping"] or {}
    return dict(enumerate(mapping))


def diff_classes(ssw: dict, profile: dict) -> tuple[set[str], list[str]]:
    a, b = ssw["mapping"] or {}, profile["mapping"] or {}
    classes: set[str] = set()
    details: list[str] = []
    if not a or not b:
        classes.add("missing_mapping")
        return classes, details
    sa, sb = "".join(a.values()), "".join(b.values())
    query = ssw["query"]
    start_a, start_b = query.find(sa), query.find(sb)
    if start_a < 0 or start_b < 0:
        classes.add("not_contiguous")
    else:
        if start_a != start_b:
            classes.add("start_" + ("profile_earlier" if start_b < start_a else "profile_later"))
        end_a, end_b = start_a + len(sa), start_b + len(sb)
        if end_a != end_b:
            classes.add("end_" + ("profile_longer" if end_b > end_a else "profile_shorter"))
        # labels of residues aligned by both
        la = {start_a + i: label for i, label in enumerate(a)}
        lb = {start_b + i: label for i, label in enumerate(b)}
        regions = Counter()
        for i in sorted(set(la) & set(lb)):
            if la[i] != lb[i]:
                regions[region_of(la[i], ssw["scheme"], ssw["locus"])] += 1
        for region, count in regions.items():
            classes.add(f"label_{region}")
            details.append(f"{region}:{count}")
    return classes, details


def show(ssw: dict, profile: dict) -> str:
    a, b = ssw["mapping"] or {}, profile["mapping"] or {}
    labels = sorted(set(a) | set(b), key=lambda x: (int(x.split(".")[0]), x))
    lines = []
    for label in labels:
        if a.get(label) != b.get(label):
            lines.append(f"{label}:{a.get(label, '-')}/{b.get(label, '-')}")
    return " ".join(lines)


@click.command()
@click.argument("path", type=click.Path(path_type=Path, exists=True))
@click.option("--examples", type=int, default=2)
@click.option("--mode", type=str, default=None)
@click.option("--scheme", type=str, default=None)
def main(path: Path, examples: int, mode: Optional[str], scheme: Optional[str]) -> None:
    pairs = load(path)
    totals: Counter = Counter()
    equal: Counter = Counter()
    classes_by_scheme: dict[tuple, Counter] = defaultdict(Counter)
    samples: dict[tuple, list[str]] = defaultdict(list)
    for (header, m, domain, s), records in sorted(pairs.items()):
        if (mode and m != mode) or (scheme and s != scheme) or len(records) < 2:
            continue
        ssw, profile = records["ssw"], records["profile"]
        totals[(m, s)] += 1
        if ssw["mapping"] == profile["mapping"]:
            equal[(m, s)] += 1
            continue
        classes, details = diff_classes(ssw, profile)
        key = (m, s, ",".join(sorted(classes)))
        classes_by_scheme[(m, s)][",".join(sorted(classes))] += 1
        if len(samples[key]) < examples:
            samples[key].append(
                f"    {header} #{domain} {ssw['locus']} {ssw['v_call']} {ssw['j_call']} [{' '.join(details)}]\n"
                f"      ssw/profile: {show(ssw, profile)}"
            )

    for key in sorted(totals):
        print(f"{key[0]:6} {key[1]:8} equal {equal[key]}/{totals[key]} ({100 * equal[key] / totals[key]:.1f}%)")
        for cls, count in classes_by_scheme[key].most_common():
            print(f"   {count:5}  {cls}")
            for sample in samples[(key[0], key[1], cls)]:
                print(sample)


if __name__ == "__main__":
    main()  # pylint: disable=no-value-for-parameter
