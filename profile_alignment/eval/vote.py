"""
Three-way comparison SSW vs profile vs ANARCI, per residue (docs/implementation_details.md, "Evaluation tooling").

    python -m profile_alignment.eval.vote RIOT.jsonl ANARCI.jsonl [--mode single] [--scheme imgt] [--examples 2]

For every domain where SSW and profile numberings differ, residues numbered by all three are classified as
profile==ANARCI (profile supported), ssw==ANARCI (SSW supported) or all different.
"""

import json
from collections import Counter, defaultdict
from pathlib import Path
from typing import Optional

import click

from profile_alignment.eval.compare import load, show


def positions(record: dict, offset: int) -> dict[int, str]:
    """Query residue index (in the whole molecule) -> label."""
    mapping = record["mapping"] or {}
    residues = "".join(mapping.values())
    start = record["query"].find(residues)
    if start < 0 or not mapping:
        return {}
    return {offset + start + i: label for i, label in enumerate(mapping)}


def load_anarci(path: Path) -> dict[str, dict[str, list[dict]]]:
    result = {}
    with open(path) as handle:
        for line in handle:
            record = json.loads(line)
            result[record["header"]] = record["domains"]
    return result


def anarci_positions(domains: list[dict], wanted: set[int]) -> dict[int, str]:
    """ANARCI numbering of the domain overlapping the wanted residues the most."""
    best: dict[int, str] = {}
    for domain in domains:
        labels = {domain["start"] + i: label for i, (label, _) in enumerate(domain["mapping"])}
        if len(set(labels) & wanted) > len(set(best) & wanted):
            best = labels
    return best


@click.command()
@click.argument("riot_path", type=click.Path(path_type=Path, exists=True))
@click.argument("anarci_path", type=click.Path(path_type=Path, exists=True))
@click.option("--mode", type=str, default="single")
@click.option("--scheme", type=str, default=None)
@click.option("--examples", type=int, default=0)
def main(riot_path: Path, anarci_path: Path, mode: str, scheme: Optional[str], examples: int) -> None:
    pairs = load(riot_path)
    anarci = load_anarci(anarci_path)
    agree: Counter = Counter()
    totals: Counter = Counter()
    votes: dict[str, Counter] = defaultdict(Counter)
    domain_votes: dict[str, Counter] = defaultdict(Counter)
    samples: dict[tuple, list[str]] = defaultdict(list)

    for (header, m, domain, s), records in sorted(pairs.items()):
        if m != mode or (scheme and s != scheme) or len(records) < 2:
            continue
        ssw, profile = records["ssw"], records["profile"]
        offset = ssw["segment"][0] if ssw["segment"] else 0
        ps, pp = positions(ssw, offset), positions(profile, offset)
        pa = anarci_positions(anarci.get(header, {}).get(s, []), set(ps) | set(pp))
        if not pa:
            continue
        totals[s] += 1
        common = set(pa) & (set(ps) | set(pp))
        agree[(s, "ssw==anarci")] += all(ps.get(i) == pa.get(i) for i in common)
        agree[(s, "profile==anarci")] += all(pp.get(i) == pa.get(i) for i in common)
        if ssw["mapping"] == profile["mapping"]:
            continue
        verdict: Counter = Counter()
        for i in sorted(set(ps) & set(pp) & set(pa)):
            if ps[i] == pp[i]:
                continue
            if pp[i] == pa[i]:
                verdict["profile"] += 1
            elif ps[i] == pa[i]:
                verdict["ssw"] += 1
            else:
                verdict["none"] += 1
        for key, count in verdict.items():
            votes[s][key] += count
        winner = (
            "profile"
            if verdict["profile"] > verdict["ssw"]
            else "ssw" if verdict["ssw"] > verdict["profile"] else "tie"
        )
        domain_votes[s][winner] += 1
        if len(samples[(s, winner)]) < examples:
            samples[(s, winner)].append(
                f"    {header} #{domain} {ssw['locus']} {dict(verdict)}\n      {show(ssw, profile)}"
            )

    for s in sorted(totals):
        print(
            f"{mode} {s:8} domains {totals[s]}: fully equal to ANARCI ssw {agree[(s, 'ssw==anarci')]}, "
            f"profile {agree[(s, 'profile==anarci')]}"
        )
        print(f"   ssw!=profile domains, ANARCI sides with: {dict(domain_votes[s])}  residues: {dict(votes[s])}")
        for winner in ("profile", "ssw", "tie"):
            for sample in samples[(s, winner)]:
                print(f"   [{winner}]\n{sample}")


if __name__ == "__main__":
    main()  # pylint: disable=no-value-for-parameter
