"""
Build the IMGT scheme mappings of the IMGT C domain targets of human, mouse and alpaca
(riot_na/databases/scheme_mappings/<species>/imgt/c_domain_scheme_mapping.csv).

Whole C genes with an IMGT scheme mapping exist only for some human genes (c_scheme_mappings.py), but IMGT provides the
numbering of every C domain record: the gapped strings of imgt_db/<species>/c_domains.tsv (riot_na.schemes.imgt_gapped).
Each domain target gets a scheme cigar over the 95 positions of IMGT_C_DOMAIN_POSITIONS (insertion slots 1.x, 15.x, 45.x, 84.x,
85.x, 96.x as I), the convention of c_scheme_mapping.csv, and the part of its sequence that the cigar numbers (without the
hinge in front of H-CH2 and the CHS tail 129+). The numbering of a C domain of any species is then its alignment to the
targets of its species, placed on the scheme with the target's cigar.

Records whose conserved cysteines IMGT 23 and 104 are not on these positions (partial records, a few alleles, columns that
look shifted) are not written: they are not reliable numbering sources.

Columns: gene_id (id of the target without the species and locus, e.g. IGHG1*01:CH2), label (IMGT record label),
sequence, scheme_cigar.

Run from the repository root (after imgt_c_domains.py):
    poetry run python -m notebooks.data_processing.c_domain_scheme_mappings
"""

import csv
from pathlib import Path

from riot_na.config import GENE_DB_DIR
from riot_na.data.model import Organism
from riot_na.schemes.imgt_gapped import decode_gapped, numbered_part

SPECIES = (Organism.HOMO_SAPIENS, Organism.MUS_MUSCULUS, Organism.VICUGNA_PACOS)
FILENAME = "c_domain_scheme_mapping.csv"


def build(species: Organism, db_dir: Path = GENE_DB_DIR) -> Path:
    """Write the mapping file of a species, returns its path."""
    out_path = db_dir / "scheme_mappings" / species.value / "imgt" / FILENAME
    rows = []
    with (db_dir / "imgt_db" / species.value / "c_domains.tsv").open(encoding="utf-8") as handle:
        for record in csv.DictReader(handle, delimiter="\t"):
            decoded = decode_gapped(record["gapped"], record["label"])
            if decoded is None or not decoded.conserved_cysteines():
                continue
            sequence, cigar = numbered_part(decoded)
            rows.append((record["id"].split("|")[-1], record["label"], sequence, cigar))
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["gene_id", "label", "sequence", "scheme_cigar"])
        writer.writerows(rows)
    return out_path


if __name__ == "__main__":
    for organism in SPECIES:
        print(build(organism))
