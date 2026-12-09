"""Export the SSW / HMM numbering and region of every residue of the FI cases to JSON, for the notebook
docs/structures/fi_cases_viewer.ipynb (which then needs no riot install): SSW and HMM labels with regions,
the SSW alignment to the germline and the quality checks from riot's nucleotide output.

    python -m profile_alignment.eval.export_fi_labels [OUT.json]
"""

import csv
import json
import sys
from pathlib import Path

from profile_alignment.eval.compare import load
from profile_alignment.eval.report_cases import ssw_alignment_columns
from profile_alignment.eval.report_flat_regressions import region
from profile_alignment.eval.report_framework_indel_cases import igblast_regions
from profile_alignment.eval.vote import anarci_positions, load_anarci, positions
from riot_na.api.riot_numbering import create_riot_nt
from riot_na.common.fasta import parse_fasta

JSONL = Path(__file__).parent / "out" / "fi_cases.jsonl"
ANARCI_JSONL = Path(__file__).parent / "out" / "fi_cases_anarci.jsonl"
IGBLAST_TSVS = [Path(__file__).parent / "out" / "igblast" / n for n in ("fi_cases.tsv", "fi_cases_mouse.tsv")]
NT_FASTA = Path(__file__).parents[2] / "data" / "ngs_regression_data" / "ngs_sample_clean_nt.fasta"


def main(out: Path) -> None:
    cases = {}
    pairs = {k[0]: p for k, p in load(JSONL).items() if k[3] == "imgt"}
    wanted = set(pairs)
    nts = {
        r.description.split()[0]: r.seq.upper()
        for r in parse_fasta(str(NT_FASTA))
        if r.description.split()[0] in wanted
    }
    riot = create_riot_nt()
    anarci = load_anarci(ANARCI_JSONL)
    igblast = {}  # read -> IgBLAST row of the better-scoring organism (human or mouse database)
    for tsv in IGBLAST_TSVS:
        with open(tsv) as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                best = igblast.get(row["sequence_id"])
                if best is None or float(row["v_score"] or 0) > float(best["v_score"] or 0):
                    igblast[row["sequence_id"]] = row
    for (header, _, _, scheme), pair in load(JSONL).items():
        if scheme != "imgt":
            continue
        locus = pair["ssw"]["locus"]
        entry = {"header": header, "locus": locus, "query": pair["ssw"]["query"]}
        for name, rec in (("ssw", pair["ssw"]), ("hmm", pair["profile"])):
            # 1-based residue number -> [IMGT label, region]
            entry[name] = {str(i + 1): [lab, region(lab, "imgt", locus)] for i, lab in positions(rec, 0).items()}
        # ANARCI IMGT numbering (1-based residue -> [label, region]) and IgBLAST region (1-based residue -> region)
        labels = anarci_positions(anarci.get(header, {}).get("imgt", []), set(range(len(pair["ssw"]["query"]))))
        entry["anarci"] = {str(i + 1): [lab, region(lab, "imgt", locus)] for i, lab in labels.items()}
        row = igblast.get(header)
        entry["igblast"] = (
            {str(i + 1): reg for i, reg in igblast_regions(row, pair["ssw"]["query"]).items()} if row else {}
        )
        entry["igblast_call"] = [row["v_call"], row["j_call"]] if row else None
        # SSW V/J alignment to the germline: 1-based query residue -> [germline residue, op] with op '|' identical,
        # '.' mismatch, 'I' query residue with no germline partner; 'deleted': germline residues missing from the query,
        # keyed by the 1-based query residue they precede
        germline, deletions = ssw_alignment_columns(pair["ssw"], 0)
        query = entry["query"]
        entry["germline"] = {
            str(i + 1): [g, "I" if op == "I" else ("|" if g == query[i] else ".")] for i, (g, op) in germline.items()
        }
        entry["deleted"] = {str(i + 1): residues for i, residues in deletions.items()}
        entry["v_call"], entry["j_call"] = pair["ssw"]["v_call"], pair["ssw"]["j_call"]
        # quality checks from riot's own nucleotide AIRR output (create_riot_nt, run on the nucleotide read)
        airr = riot.run_on_sequence(header, nts[header]) if header in nts else None
        entry["quality"] = {
            "length": len(query),
            "riot_nt": airr is not None,
            "productive": airr.productive if airr else None,
            "vj_in_frame": airr.vj_in_frame if airr else None,
            "stop_codon": airr.stop_codon if airr else None,
            "v_frameshift": airr.v_frameshift if airr else None,
            "j_frameshift": airr.j_frameshift if airr else None,
            "complete_vdj": airr.complete_vdj if airr else None,
            "rev_comp": airr.rev_comp if airr else None,
            "v_call_nt": airr.v_call if airr else None,
            "j_call_nt": airr.j_call if airr else None,
        }
        cases[header] = entry
    out.write_text(json.dumps(cases))
    print(out, len(cases))


if __name__ == "__main__":
    main(Path(sys.argv[1] if len(sys.argv) > 1 else "profile_alignment/docs/structures/fi_cases_labels.json"))
