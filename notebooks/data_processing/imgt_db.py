"""
Build the IMGT based database (riot_na/databases/imgt_db) of IMGT-gapped protein sequences of human, mouse and alpaca.

Source: IMGT/GENE-DB reference directory, F+ORF+in-frame P alleles with IMGT gaps, amino acids (aa/) and nucleotides
(nt/) (https://www.imgt.org/download/GENE-DB/, files IMGTGENEDB-ReferenceSequences.fasta-AA|nt-WithGaps-F+ORF+inframeP, described
at https://www.imgt.org/vquest/refseqh.html#V-D-J-C-sets). All alleles of every gene, gapped to the IMGT unique
numbering ('.' is an IMGT gap).

Header fields of the IMGT FASTA: accession | allele | species | functionality | label | positions | nt length |
codon start | +5' | +3' | corrections | AA length | length+gaps | partial | reverse. Species carry the strain after
an underscore (e.g. Mus musculus_BALB/c), which is kept in the `species` column.

Output: riot_na/databases/imgt_db/<species>/<aa|nt>/<group>.tsv, group is IGHV, IGKV, IGLV, IGHJ, IGKJ, IGLJ, IGHD (D-REGION),
IGHC (isotypes IGHA, IGHD, IGHE, IGHG, IGHM, IGHGP, ...), IGKC and IGLC. Columns: gene, allele, species, accession,
functionality, label, partial, gapped.

The records are IMGT's, unchanged: one row per IMGT record (label), no splicing and no splitting. C genes are the exon
records of the gene, so a C domain is its own record: CH1, CH2, CH3, CH4, H (hinge; H1-H4 of IGHG3 and IGHD), CHS, M1,
M2, and light chain C-REGION. IMGT itself merges some of them in one record: CH3-CHS, CH4-CHS, H-CH2, and M of IGHA.

Run from the repository root:
    poetry run python -m notebooks.data_processing.imgt_db [--cache-dir data/imgt_cache]
"""

import argparse
import csv
import re
import urllib.request
from pathlib import Path

OUT_DIR = Path("riot_na/databases/imgt_db")
URL_TEMPLATE = (
    "https://www.imgt.org/download/GENE-DB/IMGTGENEDB-ReferenceSequences.fasta-{kind}-WithGaps-F%2BORF%2BinframeP"
)
# subdirectory of imgt_db/<species>/ -> kind of the GENE-DB file
SEQUENCE_KINDS = {"aa": "AA", "nt": "nt"}
RELEASE_URL = "https://www.imgt.org/download/GENE-DB/RELEASE"

SPECIES = {"human": "Homo sapiens", "mouse": "Mus musculus", "alpaca": "Vicugna pacos"}
# IGH constant genes are named by isotype: IGHA, IGHD, IGHE, IGHG, IGHM (IGHD is also the D gene group)
HEAVY_C = re.compile(r"^IGH(A|D|E|G|M|GP)[0-9A-Z]*(\*|$)")
HEADER = ["gene", "allele", "species", "accession", "functionality", "label", "partial", "gapped"]


def download(url: str, path: Path) -> str:
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        with urllib.request.urlopen(url, timeout=600) as response:  # nosec - fixed https IMGT url
            path.write_bytes(response.read())
    return path.read_text(encoding="utf-8")


def group_of(allele: str, label: str) -> str | None:
    """IMGT group of a record: IGHV, IGKJ, IGHC, ... or None for records that are not IG V, D, J or C."""
    gene = allele.split("*")[0]
    if not gene.startswith("IG") or len(gene) < 4:
        return None
    if label in ("V-REGION", "J-REGION"):
        return gene[:4]
    if label == "D-REGION":
        return "IGHD" if gene.startswith("IGHD") else None
    if gene[:4] in ("IGKC", "IGLC") and label == "C-REGION":
        return gene[:4]
    if HEAVY_C.match(allele):
        return "IGHC"
    return None


def parse(fasta: str):
    header = None
    sequence: list[str] = []
    for line in fasta.splitlines():
        if line.startswith(">"):
            if header is not None:
                yield header, "".join(sequence)
            header, sequence = line[1:].split("|"), []
        else:
            sequence.append(line.strip())
    if header is not None:
        yield header, "".join(sequence)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cache-dir", type=Path, default=Path("data/imgt_cache"))
    parser.add_argument("--out-dir", type=Path, default=OUT_DIR)
    args = parser.parse_args()

    release = download(RELEASE_URL, args.cache_dir / "RELEASE").strip()
    for subdir, kind in SEQUENCE_KINDS.items():
        url = URL_TEMPLATE.format(kind=kind)
        fasta = download(url, args.cache_dir / f"IMGTGENEDB-{kind}-WithGaps-F+ORF+inframeP.fasta")
        build(fasta, args.out_dir, subdir)
    sources = "\n".join(f"{subdir}: {URL_TEMPLATE.format(kind=kind)}" for subdir, kind in SEQUENCE_KINDS.items())
    (args.out_dir / "RELEASE.txt").write_text(f"IMGT/GENE-DB release {release}\n{sources}\n", encoding="utf-8")


def build(fasta: str, out_dir: Path, subdir: str) -> None:
    latin_to_name = {latin: name for name, latin in SPECIES.items()}
    rows: dict[tuple[str, str], list[list[str]]] = {}
    for fields, sequence in parse(fasta):
        accession, allele, species, functionality, label = fields[:5]
        name = latin_to_name.get(species.split("_")[0])
        if name is None:
            continue
        group = group_of(allele, label)
        if group is None:
            continue
        partial = fields[13].strip() if len(fields) > 13 else ""
        rows.setdefault((name, group), []).append(
            [allele.split("*")[0], allele, species, accession, functionality, label, partial, sequence]
        )

    for (name, group), group_rows in sorted(rows.items()):
        path = out_dir / name / subdir / f"{group}.tsv"
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(HEADER)
            writer.writerows(group_rows)
        print(
            f"{subdir} {name:7s} {group:5s} {len(group_rows):5d} records, {len({r[1] for r in group_rows}):5d} alleles"
        )


if __name__ == "__main__":
    main()
