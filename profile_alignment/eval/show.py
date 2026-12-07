"""Side-by-side SSW / profile / ANARCI numbering of one domain:
python -m profile_alignment.eval.show RIOT.jsonl HEADER_PREFIX [scheme] [mode] [--anarci ANARCI.jsonl] [--all]"""

import argparse
import json

from profile_alignment.eval.vote import anarci_positions, load_anarci, positions


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("path")
    parser.add_argument("prefix")
    parser.add_argument("scheme", nargs="?", default="imgt")
    parser.add_argument("mode", nargs="?", default="single")
    parser.add_argument("--anarci", default="profile_alignment/eval/out/anarci.jsonl")
    parser.add_argument("--all", action="store_true", help="show the whole domain")
    args = parser.parse_args()
    anarci = load_anarci(args.anarci) if args.anarci else {}
    by = {}
    for line in open(args.path):
        r = json.loads(line)
        if r["header"].startswith(args.prefix) and r["scheme"] == args.scheme and r["mode"] == args.mode:
            by.setdefault((r["header"], r["domain"]), {})[r["aligner"]] = r
    for (header, domain), recs in by.items():
        ssw, prof = recs["ssw"], recs["profile"]
        offset = ssw["segment"][0] if ssw["segment"] else 0
        rows = [positions(ssw, offset), positions(prof, offset)]
        rows.append(anarci_positions(anarci.get(header, {}).get(args.scheme, []), set(rows[0]) | set(rows[1])))
        query = ssw["query"]
        print(f"== {header} #{domain} {ssw['locus']} {ssw['v_call']} {ssw['j_call']}")
        lo = min([min(r) for r in rows if r])
        hi = max([max(r) for r in rows if r])
        diff = [i for i in range(lo, hi + 1) if len({r.get(i) for r in rows}) > 1]
        if not diff:
            print("   identical")
            continue
        a, b = (lo, hi) if args.all else (max(lo, diff[0] - 5), min(hi, diff[-1] + 5))
        print("   pos  aa  ssw      profile  anarci")
        for i in range(a, b + 1):
            mark = "*" if len({r.get(i) for r in rows}) > 1 else " "
            aa = query[i - offset] if 0 <= i - offset < len(query) else "?"
            print(f"  {i:4} {aa}  {rows[0].get(i, '-'):8} {rows[1].get(i, '-'):8} {rows[2].get(i, '-'):8} {mark}")


main()
