"""
Number data/therapeutics.csv (or an amino-acid .fasta) with ANARCI (third opinion only, docs/PLAN.md D4). Runs in a separate venv with ANARCI
installed (NaturalAntibody fork), so it imports nothing from riot:

    <anarci-venv>/bin/python -I profile_alignment/eval/run_anarci.py data/therapeutics.csv OUT.jsonl [ncpu]

One JSON line per molecule: {"header", "domains": {scheme: [{"start", "end", "chain", "mapping"}]}} with labels in
riot's format (insertion letter A -> .1).
"""

import csv
import json
import multiprocessing
import sys

from anarci import anarci  # pylint: disable=import-error

SCHEMES = ("imgt", "kabat", "chothia", "martin")


def label(position, insertion):
    insertion = insertion.strip()
    if not insertion:
        return str(position)
    return f"{position}.{ord(insertion) - ord('A') + 1}"


def number_molecule(item):
    header, sequence = item
    result = {"header": header, "domains": {}, "errors": {}}
    for scheme in SCHEMES:
        try:
            numbered, details, _ = anarci([(header, sequence)], scheme=scheme, output=False, assign_germline=False)
        except Exception as err:  # pylint: disable=broad-except
            result["errors"][scheme] = f"{type(err).__name__}: {err}"
            continue
        entries = []
        for (numbering, start, end), domain_info in zip(numbered[0] or [], details[0] or []):
            entries.append(
                {
                    "start": start,
                    "end": end + 1,
                    "chain": domain_info.get("chain_type"),
                    "mapping": [[label(p, i), aa] for (p, i), aa in numbering if aa != "-"],
                }
            )
        result["domains"][scheme] = entries
    return result


def main():
    csv_path, out_path = sys.argv[1], sys.argv[2]
    ncpu = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    if csv_path.endswith(
        (".fasta", ".fa")
    ):  # amino-acid FASTA: header = first word of the description (as run_therapeutics --fasta)
        sequences, header = [], None
        for line in open(csv_path):
            line = line.strip()
            if line.startswith(">"):
                header = line[1:].split()[0]
            elif line:
                sequences.append((header, line.upper()))
    else:
        with open(csv_path, newline="") as handle:
            rows = list(csv.DictReader(handle))
        sequences = [(f"{r['therapeutic']}|{r['molecule_name']}", r["molecule_sequence"].upper()) for r in rows]
    with multiprocessing.Pool(ncpu) as pool, open(out_path, "w") as handle:
        for result in pool.imap(number_molecule, sequences, chunksize=4):
            handle.write(json.dumps(result) + "\n")


if __name__ == "__main__":
    main()
