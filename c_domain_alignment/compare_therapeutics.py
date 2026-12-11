"""Compare per-domain C aligners (A: iterative, B: segment prefilter) with the current single C alignment.

Run: poetry run python -m c_domain_alignment.compare_therapeutics [--limit N]
"""

import csv
import sys
import time
from collections import Counter  # noqa: F401

from riot_na.alignment.c_domain_aligner import CDomainAligner, CDomainSegmentAligner
from riot_na.api.riot_numbering import create_riot_aa
from riot_na.data.model import CScheme, Organism, Scheme

SPECIES = [Organism.HOMO_SAPIENS, Organism.MUS_MUSCULUS, Organism.VICUGNA_PACOS]


def main() -> None:
    limit = int(sys.argv[sys.argv.index("--limit") + 1]) if "--limit" in sys.argv else None
    with open("data/therapeutics.csv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))[:limit]
    riot = create_riot_aa()
    a, b = CDomainAligner(SPECIES), CDomainSegmentAligner(SPECIES)
    stats: Counter[str] = Counter()
    times: dict[str, float] = Counter()  # type: ignore[assignment]
    out = []
    for r in rows:
        seq = r["molecule_sequence"].strip()
        if not seq:
            continue
        t = time.perf_counter()
        cur = riot.run_on_sequence("x", seq, Scheme.IMGT, c_scheme=CScheme.EU)
        times["current"] += time.perf_counter() - t
        t = time.perf_counter()
        da = a.align(seq)
        times["A"] += time.perf_counter() - t
        t = time.perf_counter()
        db = b.align(seq)
        times["B"] += time.perf_counter() - t
        cur_c = cur.c_call
        cur_len = (cur.c_sequence_end_aa or 0) - (cur.c_sequence_start_aa or 0) if cur_c else 0
        stats["n"] += 1
        stats["cur_has_c"] += bool(cur_c)
        stats["A_has_c"] += bool(da)
        stats["B_has_c"] += bool(db)
        stats[f"A_ndom_{min(len(da), 5)}"] += 1
        stats[f"B_ndom_{min(len(db), 5)}"] += 1
        # first domain agrees with current call
        if cur_c and da:
            stats["A_first_agrees"] += any(cur_c.split(",")[0] == n.split("*")[0] or cur_c == n for n in da[0].names)
        if cur_c and db:
            stats["B_first_agrees"] += any(cur_c.split(",")[0] == n.split("*")[0] or cur_c == n for n in db[0].names)
        stats["A_B_same_labels"] += [d.label for d in da] == [d.label for d in db]
        out.append(
            (
                r["therapeutic"],
                r["molecule_name"],
                cur_c,
                cur_len,
                [(d.label, d.alignment.q_start, d.alignment.q_end) for d in da],
                [(d.label, d.alignment.q_start, d.alignment.q_end) for d in db],
            )
        )
    for k in sorted(stats):
        print(k, stats[k])
    for k, v in times.items():
        print(f"time {k}: {1000 * v / stats['n']:.1f} ms/seq")
    with open("c_domain_alignment/compare_therapeutics.tsv", "w") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["therapeutic", "molecule", "current_c_call", "current_c_len", "A", "B"])
        w.writerows(out)


if __name__ == "__main__":
    main()
