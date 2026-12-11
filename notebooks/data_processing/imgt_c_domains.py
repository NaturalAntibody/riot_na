"""Build the per-domain C target database from ``riot_na/databases/imgt_db`` (records unchanged).

Records of one species + label with identical ungapped sequences become one target; all their
allele names are kept in ``names`` (comma separated). Only domain-sized labels are used.

Run: ``poetry run python -m notebooks.data_processing.imgt_c_domains``
"""

import csv
from collections import defaultdict
from pathlib import Path

DB = Path("riot_na/databases/imgt_db")
DOMAIN_LABELS = {"CH1", "CH2", "CH3", "CH4", "H-CH2", "CH3-CHS", "CH4-CHS", "C-REGION"}
GROUPS = ("IGHC", "IGKC", "IGLC")
HEADER = ["id", "species", "locus", "label", "names", "sequence", "gapped"]


def build(species_dir: Path) -> list[list[str]]:
    rows = []
    for group in GROUPS:
        path = species_dir / "aa" / f"{group}.tsv"
        if not path.exists():
            continue
        locus = group[:3]
        uniq: dict[tuple[str, str], dict] = {}
        with open(path) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                if r["label"] not in DOMAIN_LABELS:
                    continue
                seq = r["gapped"].replace(".", "").replace("-", "").upper()
                if not seq:
                    continue
                key = (r["label"], seq)
                entry = uniq.setdefault(key, {"names": [], "gapped": r["gapped"], "species": r["species"]})
                if r["allele"] not in entry["names"]:
                    entry["names"].append(r["allele"])
        for (label, seq), e in uniq.items():
            first = e["names"][0]
            species = e["species"].split("_")[0]
            rows.append(
                [f"{species}|{locus}|{first}:{label}", species, locus, label, ",".join(e["names"]), seq, e["gapped"]]
            )
    return rows


def main() -> None:
    for sd in sorted(p for p in DB.iterdir() if p.is_dir()):
        rows = build(sd)
        out = sd / "c_domains.tsv"
        with open(out, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(HEADER)
            w.writerows(rows)
        counts: dict = defaultdict(int)
        for r in rows:
            counts[(r[2], r[3])] += 1
        print(sd.name, len(rows), dict(counts))


if __name__ == "__main__":
    main()
