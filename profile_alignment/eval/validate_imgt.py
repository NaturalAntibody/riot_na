"""
Validate riot's alpaca IMGT scheme mappings against the IMGT-gapped alpaca IGHV alleles
(profile_alignment/data/imgt/, built by eval/imgt_alleles.py; IMGT®, https://www.imgt.org, CC BY 4.0).

    python -m profile_alignment.eval.validate_imgt [--before-ref HEAD]

An IMGT allele and a riot alpaca V gene are matched when their sequences are identical over their overlap (>= 85 residues).
For every matched pair the IMGT position of each residue in riot's IMGT mapping is compared with its IMGT position in the
IMGT data, for the mapping at --before-ref (git) and for the mapping in the working tree. After the corrected mappings are
committed, pass the parent commit as --before-ref to see the state before the fixes.
Writes docs/validation/alpaca_igh_v_riot_vs_imgt.tsv.
"""

import argparse
import csv
import io
import json
import subprocess
from collections import Counter
from pathlib import Path

from riot_na.common.fasta import parse_fasta
from riot_na.config import GENE_DB_DIR
from riot_na.data.model import Organism, Scheme
from riot_na.schemes.profile.germlines import load_germlines

ROOT = Path(__file__).resolve().parents[1]
MAPPING = "riot_na/databases/scheme_mappings/alpaca/imgt/scheme_mapping.csv"
MIN_OVERLAP = 85


def imgt_positions_of_residues(cigar: str) -> list[int]:
    """IMGT position of every residue of a germline, from its scheme cigar."""
    position, result = 0, []
    for op in cigar:
        if op in "MD":
            position += 1
            if op == "M":
                result.append(position)
    return result


def mapping_at(ref: str) -> dict[str, str]:
    text = subprocess.run(
        ["git", "show", f"{ref}:{MAPPING}"], capture_output=True, text=True, check=True, cwd=ROOT.parent
    ).stdout
    return {row[0]: row[1] for row in csv.reader(io.StringIO(text)) if row and row[0] != "gene_id"}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--alleles", type=Path, default=ROOT / "data/imgt/alpaca_ighv_alleles.json")
    parser.add_argument("--tsv", type=Path, default=ROOT / "docs/validation/alpaca_igh_v_riot_vs_imgt.tsv")
    parser.add_argument("--before-ref", default="HEAD")
    args = parser.parse_args()

    imgt = json.load(open(args.alleles))
    alleles = {}
    for name, entry in imgt.items():
        positions = sorted(int(k) for k in entry["positions"])
        alleles[name] = (positions, "".join(entry["positions"][str(p)] for p in positions), entry)
    riot = {
        r.description.split()[0]: r.seq
        for r in parse_fasta(GENE_DB_DIR / "gene_db" / "aa_genes" / "v_genes" / "alpaca.fasta")
    }
    before = mapping_at(args.before_ref)
    after = {g.gene_id: g.cigar for g in load_germlines(Organism.VICUGNA_PACOS, Scheme.IMGT) if g.kind == "V"}

    pairs: dict[str, list[str]] = {}
    for gene, seq in riot.items():
        for name, (_, imgt_seq, _) in alleles.items():
            n = min(len(seq), len(imgt_seq))
            if n >= MIN_OVERLAP and seq[:n] == imgt_seq[:n]:
                pairs.setdefault(gene, []).append(name)
    used = {a for v in pairs.values() for a in v}
    print(f"IMGT alleles: {len(alleles)} | riot alpaca V genes: {len(riot)}")
    print(f"riot genes with an identical IMGT allele: {len(pairs)}; without: {sorted(set(riot) - set(pairs))}")
    print(f"IMGT alleles without a riot gene: {sorted(set(alleles) - used)}")

    totals: Counter = Counter()
    residues = 0
    rows = []
    for gene, names in sorted(pairs.items()):
        positions, _, entry = alleles[names[0]]
        n = min(len(positions), len(riot[gene]))
        residues += n
        diffs = {}
        for tag, table in (("before", before), ("after", after)):
            own = imgt_positions_of_residues(table[gene])
            diffs[tag] = [
                (riot[gene][i], positions[i], own[i]) for i in range(min(n, len(own))) if positions[i] != own[i]
            ]
            totals[(tag, "agrees" if not diffs[tag] else "differs")] += 1
        rows.append(
            (
                gene, names[0], entry["accession"], entry["functionality"], n, positions[n - 1],
                "yes" if not diffs["before"] else "no", "yes" if not diffs["after"] else "no",
                "; ".join(f"{r}:{i}->{o}" for r, i, o in diffs["before"]),
            )
        )  # fmt: skip
    print(f"\nresidues compared: {residues} (IMGT positions up to {max(r[5] for r in rows)})")
    for tag in ("before", "after"):
        print(
            f"  mapping {tag:6}: every residue on its IMGT position for {totals[(tag, 'agrees')]} genes, differs for {totals[(tag, 'differs')]}"
        )
    print("  genes differing before:", [r[0] for r in rows if r[6] == "no"])
    print("  genes differing after :", [r[0] for r in rows if r[7] == "no"])

    with open(args.tsv, "w") as handle:
        handle.write(
            "riot_gene\timgt_allele\timgt_accession\timgt_functionality\tresidues_compared\tlast_imgt_position_compared\t"
            "old_mapping_agrees\tnew_mapping_agrees\told_mapping_differences(residue:imgt->old)\n"
        )
        for row in rows:
            handle.write("\t".join(map(str, row)) + "\n")
    print(f"wrote {args.tsv}")


if __name__ == "__main__":
    main()
