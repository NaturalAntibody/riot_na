"""
Run the profile aligner with ProfileParams overrides over the NGS sample (productive sequences) and report agreement with SSW /
ANARCI in IMGT, plus the 50 reviewed three-way cases.

    python -m profile_alignment.eval.sweep_ngs --params '{"prior_md_unseen_scale": 0.001}' --label md0.001
"""

import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

import click

from profile_alignment.eval.compare import load
from profile_alignment.eval.vote import anarci_positions, load_anarci, positions

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "eval/out"
FASTA = ROOT / "data/ngs/ngs_sample_10000_seed42.fasta"


@click.command()
@click.option("--params", "params_json", default=None)
@click.option("--label", required=True)
@click.option("--schemes", default="imgt,kabat,chothia,martin")
@click.option("--data", type=click.Choice(["ngs", "therapeutics"]), default="ngs")
@click.option("--reuse", is_flag=True)
def main(params_json, label, schemes, data, reuse):
    ther = data == "therapeutics"
    out = OUT / (f"ther_{label}.jsonl" if ther else f"ngs10k_{label}.jsonl")
    if not reuse:
        cmd = [sys.executable, "-m", "profile_alignment.eval.run_therapeutics", "--out", str(out), "--ncpu", "8"]
        cmd += [] if ther else ["--fasta", str(FASTA), "--single-only"]
        if params_json:
            cmd += ["--params", params_json]
        subprocess.run(cmd, check=True, cwd=ROOT.parent, stderr=subprocess.DEVNULL)
    pairs, anarci = load(out), load_anarci(OUT / ("anarci.jsonl" if ther else "ngs10k_anarci.jsonl"))
    mode = "multi" if ther else "single"
    for scheme in schemes.split(","):
        c: Counter = Counter()
        for (h, m, d, s), r in pairs.items():
            if s != scheme or m != mode or len(r) < 2:
                continue
            ssw, pr = r["ssw"], r["profile"]
            q = ssw["query"]
            if not ther and ("*" in q or "X" in q):
                continue
            offset = ssw["segment"][0] if ssw["segment"] else 0
            ps, pp = positions(ssw, offset), positions(pr, offset)
            pa = anarci_positions(anarci.get(h, {}).get(s, []), set(ps) | set(pp))
            c["domains"] += 1
            c["hmm==ssw"] += ssw["mapping"] == pr["mapping"]
            c["hmm==anarci"] += bool(pa) and all(pp[i] == pa[i] for i in set(pp) & set(pa))
            c["ssw==anarci"] += bool(pa) and all(ps[i] == pa[i] for i in set(ps) & set(pa))
            com3 = set(ps) & set(pp) & set(pa)
            if (
                pa
                and ssw["mapping"] != pr["mapping"]
                and any(pp[i] != pa[i] for i in com3)
                and any(ps[i] != pa[i] for i in com3)
            ):
                c["all3differ"] += 1
        print(label, data, scheme, dict(c))


if __name__ == "__main__":
    main()  # pylint: disable=no-value-for-parameter
