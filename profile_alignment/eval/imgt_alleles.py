"""
Extract IMGT-gapped amino-acid sequences from saved IMGT "Alignment of alleles" gene pages.

IMGT®, the international ImMunoGeneTics information system® (https://www.imgt.org), IMGT Repertoire > Proteins and alleles.
IMGT data is open data under CC BY 4.0 (see profile_alignment/data/README.md for the credit and the changes made here).

The saved pages are untrusted data: this script has no third-party imports, run it in isolated mode:

    python3 -I profile_alignment/eval/imgt_alleles.py build RAW_PAGES_DIR OUT_DIR
    python3 -I profile_alignment/eval/imgt_alleles.py group GROUP_PAGE.md OUT.json   # a copied 'Protein displays' group page

Reads RAW_PAGES_DIR/<gene>.html and writes into OUT_DIR:
    alpaca_ighv_alleles.json      {allele: {"accession", "functionality", "positions": {"<imgt position>": "<aa>"}}}
    alpaca_ighv_alleles.tsv       allele, accession, functionality, residues, first/last position, gap positions, stops
    alpaca_ighv_gapped_aa.fasta   IMGT-gapped amino acids, positions 1..last, '.' = gap
    alpaca_ighv_ungapped_aa.fasta the same sequences without gaps
"""

import glob
import html
import json
import os
import re
import sys

HEADER = re.compile(r"^\s+(\d+)(?:\s+\d+)+\s*$")
NT = re.compile(r"^\s*(\S+)\s+(IGHV[0-9A-Za-z-]+\*\d+)\s+(\S+)\s+V-REGION")


def page_text(path: str) -> str:
    raw = open(path, encoding="utf-8", errors="replace").read()
    text = re.sub(r"(?is)<(script|style).*?</\1>", "", raw)
    text = re.sub(r"(?i)<br\s*/?>|</tr>|</p>|</pre>|</div>", "\n", text)
    text = re.sub(r"(?s)<[^>]+>", "", text)
    return html.unescape(text)


def parse(path: str) -> dict[str, dict]:
    """Alleles of one page. The page shows blocks of 20 IMGT positions: a header line with the position numbers, the
    amino-acid line (each residue under the first digit of its position, blank = gap) and the nucleotide line with the
    allele name."""
    lines = page_text(path).splitlines()
    alleles: dict[str, dict] = {}
    i = 0
    while i < len(lines) - 2:
        if HEADER.match(lines[i]) and not NT.match(lines[i + 1]):
            header, aa, nt = lines[i], lines[i + 1], lines[i + 2]
            match = NT.match(nt)
            if match:
                accession, allele, functionality = match.groups()
                entry = alleles.setdefault(
                    allele, {"accession": accession, "functionality": functionality, "positions": {}}
                )
                for token in re.finditer(r"\d+", header):
                    position, column = int(token.group()), token.start()
                    if column < len(aa) and aa[column] != " ":
                        entry["positions"][str(position)] = aa[column]
                i += 3
                continue
        i += 1
    return alleles


def parse_group_display(path: str) -> dict[str, dict]:
    """Alleles of an IMGT "Protein displays" group page copied as text (header line `Musmus<TAB>gene<TAB>allele<TAB>accession
    <TAB>label<TAB>functionality`, then the gapped sequence). Strands are separated by single spaces; every other character
    (residue or `.` gap) is the next IMGT position (1-based). Returns the same structure as parse()."""
    lines = open(path, encoding="utf-8").read().split("\n")
    alleles: dict[str, dict] = {}
    for i, line in enumerate(lines[:-1]):
        fields = line.split("\t")
        if len(fields) >= 6 and re.match(r"IG[HKL]V", fields[2]) and not line.startswith(" "):
            chars = [c for c in lines[i + 1] if c != " "]
            positions = {str(p + 1): c for p, c in enumerate(chars) if c != "."}
            alleles[fields[2]] = {"accession": fields[3], "functionality": fields[5], "positions": positions}
    return alleles


def parse_genedb_fasta(path: str, regions: tuple[str, ...] = ("V-REGION",)) -> list[dict]:
    """Records of an IMGT/GENE-DB download (IMGTGENEDB-ReferenceSequences.fasta-AA-WithGaps-F+ORF+inframeP): the header has
    pipe-separated fields (accession | allele | species | functionality | region | ...), the sequence is wrapped and IMGT-gapped,
    so the character index is the IMGT position and `.` a gap. Returns [{allele, species, functionality, accession, positions}].
    """
    records, header, parts = [], None, []

    def flush() -> None:
        if header is not None:
            fields = header.split("|")
            if len(fields) > 5 and fields[4] in regions:
                gapped = "".join(parts)
                records.append(
                    {"allele": fields[1], "species": fields[2], "functionality": fields[3], "accession": fields[0],
                     "positions": {str(i + 1): c for i, c in enumerate(gapped) if c != "."}}
                )  # fmt: skip

    for line in open(path, encoding="utf-8"):
        line = line.rstrip("\n")
        if line.startswith(">"):
            flush()
            header, parts = line[1:], []
        else:
            parts.append(line)
    flush()
    return records


def build(raw_dir: str, out_dir: str) -> None:
    alleles: dict[str, dict] = {}
    for path in sorted(glob.glob(os.path.join(raw_dir, "*.html"))):
        for allele, entry in parse(path).items():
            alleles[allele] = entry
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "alpaca_ighv_alleles.json"), "w") as handle:
        json.dump(alleles, handle, indent=0, sort_keys=True)
    with (
        open(os.path.join(out_dir, "alpaca_ighv_alleles.tsv"), "w") as tsv,
        open(os.path.join(out_dir, "alpaca_ighv_gapped_aa.fasta"), "w") as gapped,
        open(os.path.join(out_dir, "alpaca_ighv_ungapped_aa.fasta"), "w") as ungapped,
    ):
        tsv.write(
            "allele\taccession\tfunctionality\tresidues\tfirst_position\tlast_position\tgap_positions\tstop_codons\n"
        )
        for allele, entry in sorted(alleles.items()):
            positions = {int(k): v for k, v in entry["positions"].items()}
            first, last = min(positions), max(positions)
            gaps = [p for p in range(first, last + 1) if p not in positions]
            gapped_seq = "".join(positions.get(p, ".") for p in range(first, last + 1))
            ungapped_seq = "".join(positions[p] for p in sorted(positions))
            header = f">{allele} {entry['accession']} {entry['functionality']} IMGT_positions_{first}-{last}"
            gapped.write(f"{header}\n{gapped_seq}\n")
            ungapped.write(f"{header}\n{ungapped_seq}\n")
            tsv.write(
                f"{allele}\t{entry['accession']}\t{entry['functionality']}\t{len(positions)}\t{first}\t{last}\t"
                f"{','.join(map(str, gaps))}\t{ungapped_seq.count('*')}\n"
            )
    print(f"alleles: {len(alleles)} -> {out_dir}")


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "group":  # group GROUP_PAGE.md OUT.json
        with open(sys.argv[3], "w") as out:
            json.dump(parse_group_display(sys.argv[2]), out, indent=0, sort_keys=True)
        sys.exit(0)
    if len(sys.argv) != 4 or sys.argv[1] != "build":
        sys.exit(__doc__)
    build(sys.argv[2], sys.argv[3])
