"""
Q5 check for parameter changes: cut reads inside / at the end of CDR3 and count how often the HMM puts a CDR3 residue into FR4
(label >= 118). Reads come from an eval jsonl (SSW mapping gives the label-117 residue).

    python -m profile_alignment.eval.cut_cdr3_check profile_alignment/eval/out/ngs10k_v9.jsonl '{"anchor_emission_strength": 1000}' [--n 600]
"""

import json
import random
import sys

from riot_na.airr.airr_builder_aa import AirrBuilderAA
from riot_na.api.domain_numbering import number_domain_aa
from riot_na.api.riot_numbering import create_riot_aa
from riot_na.data.model import AirrRearrangementEntryAA, Scheme
from riot_na.schemes.profile.aligner import ProfileSchemeAligner
from riot_na.schemes.profile.params import ProfileParams


def main() -> None:
    path, params_json = sys.argv[1], sys.argv[2]
    n = int(sys.argv[sys.argv.index("--n") + 1]) if "--n" in sys.argv else 600
    reads = []
    for line in open(path):
        r = json.loads(line)
        if r["aligner"] == "ssw" and r["scheme"] == "imgt" and r["mode"] == "single" and r["mapping"] and r["j_call"]:
            q = r["query"]
            if "*" in q or "X" in q:
                continue
            labels = list(r["mapping"])
            if "117" in labels and "118" in labels:
                residues = "".join(r["mapping"].values())
                reads.append((r["header"], q, q.find(residues) + labels.index("117")))
    random.Random(7).shuffle(reads)
    reads = reads[:n]
    riot = create_riot_aa()
    aligners = {
        "default": ProfileSchemeAligner(),
        "params": ProfileSchemeAligner(params=ProfileParams(**json.loads(params_json))),
    }
    bad = {k: 0 for k in aligners}
    total = 0
    shown = 0
    for header, q, end in reads:
        for cut in (end + 1, end, end - 1):  # ends at 117, at 116, at 115 (ends inside CDR3 / at its last residue)
            seq = q[:cut]
            alignments = riot.vjc_aligner_aa.produce_aa_alignments(seq, extend_equal_score=True)
            if not alignments.v:
                continue
            total += 1
            for name, aligner in aligners.items():
                entry = AirrRearrangementEntryAA(sequence_header=header, sequence_aa=seq, numbering_scheme="imgt")
                result = number_domain_aa(AirrBuilderAA(entry), alignments, aligner, Scheme.IMGT, True, None)
                labels = list((result.scheme_residue_mapping or {}))
                if any(float(label) >= 118 for label in labels):
                    bad[name] += 1
                    if name == "default" and shown < 6:
                        shown += 1
                        print(
                            "  cut at",
                            cut - end - 1,
                            "tail",
                            seq[-8:],
                            "labels",
                            labels[-6:],
                            "mapping tail",
                            list(result.scheme_residue_mapping.values())[-6:],
                        )
    print(f"{len(reads)} reads, {total} cut sequences; with a CDR3 residue labelled >= 118:", bad)


if __name__ == "__main__":
    main()
