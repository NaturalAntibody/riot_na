"""
Deterministic random sample of the NGS amino-acid FASTA (data/ngs/ngs_sample_clean_aa.fasta in the riot repo).

    python -m profile_alignment.eval.sample_ngs [--n 10000] [--seed 42]

Draws n distinct records with random.Random(seed).sample over record indices (records kept in file order), so the same
seed always gives the same file. Writes data/ngs/ngs_sample_<n>_seed<seed>.fasta (git-ignored). Duplicated sequences in the
source are kept as they are (the sample is of records, not of distinct sequences).
"""

import random
from pathlib import Path

import click

from riot_na.common.fasta import parse_fasta

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT.parent / "data/ngs/ngs_sample_clean_aa.fasta"


@click.command()
@click.option("--n", type=int, default=10000)
@click.option("--seed", type=int, default=42)
@click.option("--source", type=click.Path(path_type=Path), default=SOURCE)
def main(n: int, seed: int, source: Path) -> None:
    records = [(r.description.split()[0], r.seq) for r in parse_fasta(str(source))]
    picked = sorted(random.Random(seed).sample(range(len(records)), n))
    out = ROOT / f"data/ngs/ngs_sample_{n}_seed{seed}.fasta"
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as handle:
        for i in picked:
            handle.write(f">{records[i][0]}\n{records[i][1]}\n")
    print(
        f"{len(records)} records in {source.name}; wrote {n} (seed {seed}) to {out}; distinct sequences {len({records[i][1] for i in picked})}"
    )


if __name__ == "__main__":
    main()  # pylint: disable=no-value-for-parameter
