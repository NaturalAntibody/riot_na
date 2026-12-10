"""
Compare the profile numbering with and without strict_scheme_alignment for chosen NGS reads and write a markdown table per read.

    python -m profile_alignment.eval.report_strict RIOT.jsonl ANARCI.jsonl FASTA OUT.md HEADER [HEADER ...] [--scheme imgt]
"""

import json
import sys
from pathlib import Path

from profile_alignment.eval.compare import load
from profile_alignment.eval.vote import anarci_positions, load_anarci, positions
from riot_na.airr.airr_builder_aa import AirrBuilderAA
from riot_na.api.domain_numbering import number_domain_aa
from riot_na.api.riot_numbering import create_riot_aa
from riot_na.common.fasta import parse_fasta
from riot_na.data.model import AirrRearrangementEntryAA, Scheme
from riot_na.schemes.profile.aligner import ProfileSchemeAligner
from riot_na.schemes.profile.params import ProfileParams


def hmm_labels(riot, query: str, strict: bool, scheme: Scheme, overrides: dict | None = None):
    alignments = riot.vjc_aligner_aa.produce_aa_alignments(query, extend_equal_score=True)
    aligner = ProfileSchemeAligner(params=ProfileParams(**{**(overrides or {}), "strict_scheme_alignment": strict}))
    entry = AirrRearrangementEntryAA(sequence_header="x", sequence_aa=query, numbering_scheme=scheme.value)
    result = number_domain_aa(AirrBuilderAA(entry), alignments, aligner, scheme, True, None)
    mapping = result.scheme_residue_mapping or {}
    start = query.find("".join(mapping.values()))
    return {start + i: label for i, label in enumerate(mapping)}, aligner.window(alignments), alignments


def main() -> None:
    riot_path, anarci_path, fasta, out = (Path(a) for a in sys.argv[1:5])
    scheme_name = sys.argv[sys.argv.index("--scheme") + 1] if "--scheme" in sys.argv else "imgt"
    headers = [a for a in sys.argv[5:] if not a.startswith("--") and a != scheme_name]
    scheme = Scheme(scheme_name)
    pairs, anarci = load(riot_path), load_anarci(anarci_path)
    sequences = {r.description.split()[0]: r.seq for r in parse_fasta(str(fasta))}
    riot = create_riot_aa()
    lines: list[str] = []
    for header in headers:
        record = pairs[(header, "single", 0, scheme_name)]["ssw"]
        query = sequences[header]
        default, window_default, alignments = hmm_labels(riot, query, False, scheme)
        strict, window_strict, _ = hmm_labels(riot, query, True, scheme)
        ssw = positions(record, 0)
        ana = anarci_positions(anarci[header][scheme_name], set(ssw) | set(default))
        v, j = alignments.v, alignments.j
        lines += [
            f"## {header}",
            "",
            f"{record['species']} {v.locus.value.upper()}, {v.target_id} / {j.target_id if j else 'no J'}. Query {len(query)} aa.",
            "",
            f"- SSW V alignment: query {v.q_start + 1}-{v.q_end}.",
            f"- SSW J alignment: "
            + (f"query {v.q_end + j.q_start + 1}-{v.q_end + j.q_end}, {j.cigar}" if j else "none")
            + ".",
            f"- Default window: query {window_default[0] + 1}-{window_default[1]} ({len(default)} residues numbered).",
            f"- Strict window: query {window_strict[0] + 1}-{window_strict[1]} ({len(strict)} residues numbered).",
            "",
            "Labels from 8 residues before the end of the SSW V alignment to the end of the query; `·` = not numbered. **Bold** = the two HMM columns differ.",
            "",
            "| # | residue | SSW | HMM default | HMM strict | ANARCI |",
            "|---|---|---|---|---|---|",
        ]
        for i in range(max(0, v.q_end - 8), len(query)):
            d, s = default.get(i, "·"), strict.get(i, "·")
            cell = lambda x: f"**{x}**" if d != s else str(x)
            lines.append(f"| {i + 1} | {query[i]} | {ssw.get(i, '·')} | {cell(d)} | {cell(s)} | {ana.get(i, '·')} |")
        lines.append("")
    out.write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
