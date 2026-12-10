"""
Validate riot's human and mouse IMGT scheme mappings, and the profile HMM, against the IMGT-gapped OGRDB germline sets
(profile_alignment/data/ogrdb_gapped/: nucleotide sequences gapped to the IMGT numbering, gaps are whole codons).

    python -m profile_alignment.eval.validate_ogrdb [--before-ref REF]

Every gapped V sequence is translated codon by codon; the codon index is its IMGT position and `...` codons are gaps. A riot
V gene and the OGRDB sequences are matched when their amino-acid sequences are identical over their overlap (>= 85 residues).
For every matched gene the IMGT position of each residue is compared with every identical OGRDB entry, in:
  - riot's IMGT scheme mapping (working tree; with --before-ref also the mapping at that git ref),
  - the profile HMM numbering of the germline sequence alone (V only, so a CDR3 cut by the end is numbered left to right).
Writes docs/validation/ogrdb_vs_riot_<organism>.tsv. OGRDB gapping comes from another tool: it is a second opinion, not an oracle.
"""

import argparse
import csv
import glob
import io
import re
import subprocess
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from Bio.Seq import Seq

from riot_na.common.fasta import parse_fasta
from riot_na.config import GENE_DB_DIR
from riot_na.data.model import Organism, Scheme
from riot_na.schemes.profile.germlines import load_germlines
from riot_na.schemes.profile.model import build_model
from riot_na.schemes.profile.viterbi import viterbi

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_OGRDB = ROOT / "data/ogrdb_gapped"
MIN_OVERLAP = 85
FILES = {
    Organism.HOMO_SAPIENS: ["Homo_sapiens_IGH_VDJ_IGH_gapped.fasta", "Homo_sapiens_IGK_gapped.fasta", "Homo_sapiens_IGL_gapped.fasta"],
    Organism.MUS_MUSCULUS: ["mouse/*.fasta"],
}  # fmt: skip


def translate_gapped(nucleotides: str) -> dict[int, str]:
    """{IMGT position (codon index): amino acid} of an IMGT-gapped nucleotide sequence; a partial last codon is dropped."""
    positions: dict[int, str] = {}
    for i in range(len(nucleotides) // 3):
        codon = nucleotides[3 * i : 3 * i + 3]
        if codon == "...":
            continue
        if "." in codon:
            raise ValueError(f"codon {i + 1} is partially gapped: {codon}")
        positions[i + 1] = str(Seq(codon).translate()) if set(codon) <= set("ACGT") else "X"
    return positions


def load_ogrdb(organism: Organism, folder: Path) -> dict[str, list[dict[int, str]]]:
    """V alleles: name -> list of distinct gapped versions."""
    result: dict[str, list[dict[int, str]]] = defaultdict(list)
    for pattern in FILES[organism]:
        for path in sorted(glob.glob(str(folder / pattern))):
            for record in parse_fasta(path):
                name = record.description.split()[0]
                if not re.match(r"IG[HKL]V", name):
                    continue
                positions = translate_gapped(record.seq.upper())
                if positions not in result[name]:
                    result[name].append(positions)
    return result


def own_positions(cigar: str) -> list[int]:
    """IMGT position of every residue of a germline, from its scheme cigar."""
    position, result = 0, []
    for op in cigar:
        if op in "MD":
            position += 1
            if op == "M":
                result.append(position)
    return result


def hmm_positions(model, sequence: str) -> list:
    """IMGT position of each residue in the HMM numbering; None = not numbered, (position, 'ins') = an insertion."""
    result = viterbi(model, sequence)
    out: list = [None] * len(sequence)
    position, i = 0, result.q_start
    for op in result.alignment_str:
        if op in "MDN":
            position += 1
        if op == "M":
            out[i] = position
            i += 1
        elif op == "I":
            out[i] = (position, "ins")
            i += 1
    return out


def mapping_at(organism: Organism, ref: str) -> dict[str, str]:
    path = f"riot_na/databases/scheme_mappings/{organism.value}/imgt/scheme_mapping.csv"
    text = subprocess.run(
        ["git", "show", f"{ref}:{path}"], capture_output=True, text=True, check=True, cwd=ROOT.parent
    ).stdout
    return {row[0]: row[1] for row in csv.reader(io.StringIO(text)) if row and row[0] != "gene_id"}


def differences(own: list, candidates: list[list[int]], sequence: str) -> tuple[bool, list[str]]:
    """Compare the positions of a gene with every identical OGRDB entry over that entry's own residues.
    Returns (agrees with all entries, differences against the first entry it disagrees with)."""
    for ogrdb_positions in candidates:
        n = min(len(ogrdb_positions), len(sequence), len(own))
        found = [
            f"{sequence[i]}{i + 1}:{ogrdb_positions[i]}->{own[i]}" for i in range(n) if own[i] != ogrdb_positions[i]
        ]
        if found:
            return False, found
    return True, []


@dataclass
class GeneResult:
    gene: str
    ogrdb_names: list[str]
    residues: int
    mapping: list[str]  # differences, empty = agrees with every identical OGRDB entry
    hmm: list[str]
    before: list[str] = field(default_factory=list)


@dataclass
class OrganismResult:
    organism: Organism
    riot_genes: int
    ogrdb_alleles: int
    genes: list[GeneResult]
    unmatched: list[str]
    inconsistent_ogrdb: int  # riot genes whose identical OGRDB entries are gapped differently among themselves


def validate(
    organism: Organism, ogrdb_dir: Path = DEFAULT_OGRDB, before_ref: Optional[str] = None, with_hmm: bool = True
) -> OrganismResult:
    ogrdb = load_ogrdb(organism, ogrdb_dir)
    by_sequence: dict[str, list[tuple[str, dict[int, str]]]] = defaultdict(list)
    for name, versions in ogrdb.items():
        for positions in versions:
            by_sequence["".join(positions[k] for k in sorted(positions))].append((name, positions))
    riot = {
        r.description.split()[0]: r.seq
        for r in parse_fasta(GENE_DB_DIR / "gene_db" / "aa_genes" / "v_genes" / f"{organism.value}.fasta")
    }
    germlines = {g.gene_id: g for g in load_germlines(organism, Scheme.IMGT) if g.kind == "V"}
    before = mapping_at(organism, before_ref) if before_ref else None

    genes, unmatched, inconsistent = [], [], 0
    for gene, sequence in riot.items():
        candidates = []
        for ogrdb_sequence, entries in by_sequence.items():
            n = min(len(sequence), len(ogrdb_sequence))
            if n >= MIN_OVERLAP and sequence[:n] == ogrdb_sequence[:n]:
                candidates += entries
        if not candidates:
            unmatched.append(gene)
            continue
        positions = [sorted(p) for _, p in candidates]
        inconsistent += not all(
            a[: min(len(a), len(b))] == b[: min(len(a), len(b))] for a in positions for b in positions
        )
        _, mapping = differences(own_positions(germlines[gene].cigar), positions, sequence)
        hmm: list[str] = []
        if with_hmm:
            model = build_model(organism, germlines[gene].locus, Scheme.IMGT)
            _, hmm = differences(hmm_positions(model, sequence), positions, sequence)
        old = differences(own_positions(before[gene]), positions, sequence)[1] if before else []
        genes.append(
            GeneResult(
                gene,
                sorted({n for n, _ in candidates}),
                max(min(len(p), len(sequence)) for p in positions),
                mapping,
                hmm,
                old,
            )
        )
    return OrganismResult(organism, len(riot), len(ogrdb), genes, unmatched, inconsistent)


def write_tsv(result: OrganismResult, path: Path, before: bool) -> None:
    with open(path, "w") as handle:
        handle.write(
            "riot_gene\togrdb_names\tresidues_compared\tmapping_agrees\thmm_agrees\tmapping_differences(residue:ogrdb->riot)\t"
            "hmm_differences" + ("\tmapping_before_agrees\tmapping_before_differences" if before else "") + "\n"
        )
        for g in result.genes:
            names = ",".join(g.ogrdb_names[:3]) + ("..." if len(g.ogrdb_names) > 3 else "")
            line = [
                g.gene,
                names,
                g.residues,
                "yes" if not g.mapping else "no",
                "yes" if not g.hmm else "no",
                "; ".join(g.mapping),
                "; ".join(g.hmm),
            ]
            if before:
                line += ["yes" if not g.before else "no", "; ".join(g.before)]
            handle.write("\t".join(map(str, line)) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--ogrdb", type=Path, default=DEFAULT_OGRDB)
    parser.add_argument("--out-dir", type=Path, default=ROOT / "docs/validation")
    parser.add_argument(
        "--before-ref", default=None, help="git ref of the mapping to compare as 'before' (mouse: e48952e)"
    )
    args = parser.parse_args()

    for organism in (Organism.HOMO_SAPIENS, Organism.MUS_MUSCULUS):
        result = validate(organism, args.ogrdb, args.before_ref)
        n = len(result.genes)
        counts = Counter(
            {"mapping": sum(not g.mapping for g in result.genes), "hmm": sum(not g.hmm for g in result.genes)}
        )
        print(f"\n== {organism.value}: riot V genes {result.riot_genes}, OGRDB V alleles {result.ogrdb_alleles}")
        print(f"   matched (identical sequence over >= {MIN_OVERLAP} residues): {n}; unmatched: {result.unmatched[:5]}")
        print(
            f"   riot genes whose identical OGRDB entries are gapped differently among themselves: {result.inconsistent_ogrdb}"
        )
        print(f"   residues compared: {sum(g.residues for g in result.genes)}")
        print(f"   riot mapping agrees for {counts['mapping']}/{n}; HMM agrees for {counts['hmm']}/{n}", end="")
        print(
            f"; mapping before ({args.before_ref}) agreed for {sum(not g.before for g in result.genes)}"
            if args.before_ref
            else ""
        )
        for g in result.genes:
            if g.mapping or g.hmm or g.before:
                print(
                    f"   {g.gene:12} {g.ogrdb_names[0]:15} mapping: {g.mapping[:4]} | HMM: {g.hmm[:4]}"
                    + (f" | before: {g.before[:3]}" if g.before else "")
                )
        out = args.out_dir / f"ogrdb_vs_riot_{organism.value}.tsv"
        write_tsv(result, out, bool(args.before_ref))
        print(f"   wrote {out}")


if __name__ == "__main__":
    main()
