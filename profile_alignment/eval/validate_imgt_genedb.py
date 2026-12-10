"""
Validate riot's IMGT scheme mappings (human, mouse, alpaca; V genes) and the profile HMM against IMGT/GENE-DB's own IMGT-gapped
amino-acid V-REGIONs (profile_alignment/data/imgt/genedb/, see SOURCE.txt there). It is an additional check next to
validate_ogrdb.py (OGRDB gapping, human + mouse): where the two databases or riot disagree, the per-gene table says which.

    python -m profile_alignment.eval.validate_imgt_genedb

A riot V gene is matched to every GENE-DB entry (any strain) whose amino-acid sequence is identical over >= 85 residues. The
IMGT position of each residue is compared in riot's IMGT scheme mapping and in the HMM numbering of the germline alone.
Writes docs/validation/imgt_genedb_vs_riot_<organism>.tsv (with the OGRDB result for human and mouse next to it).
"""

import argparse
from collections import defaultdict
from pathlib import Path

from profile_alignment.eval import imgt_alleles
from profile_alignment.eval.validate_ogrdb import (
    DEFAULT_OGRDB,
    differences,
    hmm_positions,
    own_positions,
)
from profile_alignment.eval.validate_ogrdb import validate as validate_ogrdb
from riot_na.common.fasta import parse_fasta
from riot_na.config import GENE_DB_DIR
from riot_na.data.model import Organism, Scheme
from riot_na.schemes.profile.germlines import load_germlines
from riot_na.schemes.profile.model import build_model

ROOT = Path(__file__).resolve().parents[1]
GENEDB_AA = ROOT / "data/imgt/genedb/IMGTGENEDB-AA-WithGaps-F+ORF+inframeP.fasta"
MIN_OVERLAP = 85
SPECIES = {
    Organism.HOMO_SAPIENS: "Homo sapiens",
    Organism.MUS_MUSCULUS: "Mus musculus",
    Organism.VICUGNA_PACOS: "Vicugna pacos",
}


def load_genedb(organism: Organism, path: Path = GENEDB_AA) -> dict[str, list[tuple[str, list[int]]]]:
    """Gapped V-REGIONs of the species (all strains): sequence -> [(allele name, sorted IMGT positions)]."""
    by_sequence: dict[str, list[tuple[str, list[int]]]] = defaultdict(list)
    for record in imgt_alleles.parse_genedb_fasta(str(path)):
        if record["species"].split("_")[0] != SPECIES[organism]:
            continue
        positions = sorted(int(p) for p in record["positions"])
        sequence = "".join(record["positions"][str(p)] for p in positions)
        by_sequence[sequence].append((record["allele"], positions))
    return by_sequence


def validate(organism: Organism, path: Path = GENEDB_AA, with_hmm: bool = True):
    """Returns (rows [(gene, imgt allele names, mapping differences, hmm differences)], unmatched genes, riot gene count)."""
    by_sequence = load_genedb(organism, path)
    riot = {
        r.description.split()[0]: r.seq
        for r in parse_fasta(GENE_DB_DIR / "gene_db" / "aa_genes" / "v_genes" / f"{organism.value}.fasta")
    }
    germlines = {g.gene_id: g for g in load_germlines(organism, Scheme.IMGT) if g.kind == "V"}
    rows, unmatched = [], []
    for gene, sequence in riot.items():
        candidates = []
        for imgt_sequence, entries in by_sequence.items():
            n = min(len(sequence), len(imgt_sequence))
            if n >= MIN_OVERLAP and sequence[:n] == imgt_sequence[:n]:
                candidates += entries
        if not candidates:
            unmatched.append(gene)
            continue
        positions = [p for _, p in candidates]
        mapping = differences(own_positions(germlines[gene].cigar), positions, sequence)[1]
        hmm: list[str] = []
        if with_hmm:
            model = build_model(organism, germlines[gene].locus, Scheme.IMGT)
            hmm = differences(hmm_positions(model, sequence), positions, sequence)[1]
        rows.append((gene, sorted({n for n, _ in candidates}), mapping, hmm))
    return rows, unmatched, len(riot)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-dir", type=Path, default=ROOT / "docs/validation")
    args = parser.parse_args()
    for organism in SPECIES:
        rows, unmatched, total = validate(organism)
        ogrdb = None
        if organism != Organism.VICUGNA_PACOS and DEFAULT_OGRDB.exists():
            ogrdb = {g.gene: g for g in validate_ogrdb(organism, DEFAULT_OGRDB).genes}
        print(
            f"\n== {organism.value}: riot V genes {total}; matched to GENE-DB {len(rows)}; unmatched {len(unmatched)}"
        )
        print(
            f"   riot mapping agrees {sum(not r[2] for r in rows)}/{len(rows)}; HMM agrees {sum(not r[3] for r in rows)}/{len(rows)}"
        )
        if ogrdb is not None:
            both = [r for r in rows if r[0] in ogrdb]
            print(
                f"   also in OGRDB: {len(both)}; of those GENE-DB agrees with riot {sum(not r[2] for r in both)}, OGRDB agrees {sum(not ogrdb[r[0]].mapping for r in both)}"
            )
        for gene, names, mapping, hmm in rows:
            if mapping or hmm:
                other = (
                    ""
                    if ogrdb is None or gene not in ogrdb
                    else f" | OGRDB: {'agrees' if not ogrdb[gene].mapping else ogrdb[gene].mapping[:3]}"
                )
                print(f"   {gene:12} {names[0]:18} mapping: {mapping[:4]} | HMM: {hmm[:4]}{other}")
        out = args.out_dir / f"imgt_genedb_vs_riot_{organism.value}.tsv"
        with open(out, "w") as handle:
            handle.write(
                "riot_gene\timgt_alleles\tmapping_agrees\thmm_agrees\tmapping_differences(residue:imgt->riot)\thmm_differences\tin_ogrdb\togrdb_mapping_agrees\n"
            )
            for gene, names, mapping, hmm in rows:
                names_text = ",".join(names[:3]) + ("..." if len(names) > 3 else "")
                in_og = ogrdb is not None and gene in ogrdb
                handle.write(
                    "\t".join(
                        [
                            gene,
                            names_text,
                            "yes" if not mapping else "no",
                            "yes" if not hmm else "no",
                            "; ".join(mapping),
                            "; ".join(hmm),
                            "yes" if in_og else "no",
                            ("yes" if not ogrdb[gene].mapping else "no") if in_og else "",
                        ]
                    )
                    + "\n"
                )
        print(f"   wrote {out}; unmatched examples: {unmatched[:5]}")


if __name__ == "__main__":
    main()
