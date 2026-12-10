"""
Number data/therapeutics.csv (or an amino-acid .fasta) with ANARCI (third opinion only, docs/PLAN.md D4). Runs in a separate venv with ANARCI
installed (NaturalAntibody fork), so it imports nothing from riot:

    <anarci-venv>/bin/python -I profile_alignment/eval/run_anarci.py data/therapeutics.csv OUT.jsonl [ncpu] [batch]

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


def entries_of(numbered_i, details_i):
    entries = []
    for (numbering, start, end), domain_info in zip(numbered_i or [], details_i or []):
        entries.append(
            {
                "start": start,
                "end": end + 1,
                "chain": domain_info.get("chain_type"),
                "mapping": [[label(p, i), aa] for (p, i), aa in numbering if aa != "-"],
            }
        )
    return entries


def number_batch(items):
    """Number a batch with one anarci call (one hmmscan process) per scheme; a failing batch falls back to one by one."""
    results = [{"header": header, "domains": {}, "errors": {}} for header, _ in items]
    for scheme in SCHEMES:
        try:
            numbered, details, _ = anarci(list(items), scheme=scheme, output=False, assign_germline=False, ncpu=1)
            for result, num_i, det_i in zip(results, numbered, details):
                result["domains"][scheme] = entries_of(num_i, det_i)
        except Exception:  # pylint: disable=broad-except
            if len(items) == 1:
                results[0]["errors"][scheme] = "anarci failed"
                continue
            for result, item in zip(results, items):
                single = number_batch([item])[0]
                result["domains"].update(single["domains"])
                result["errors"].update(single["errors"])
            return results
    return results


def main():
    csv_path, out_path = sys.argv[1], sys.argv[2]
    ncpu = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    batch = int(sys.argv[4]) if len(sys.argv) > 4 else 100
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
        batches = [sequences[i : i + batch] for i in range(0, len(sequences), batch)]
        for results in pool.imap(number_batch, batches):
            for result in results:
                handle.write(json.dumps(result) + "\n")


if __name__ == "__main__":
    main()
