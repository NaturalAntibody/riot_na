"""MolViewSpec (.mvsx) for the FI-1 Boltz model: cartoon coloured by region (FWR / CDR), IMGT number labels from the SSW or
the HMM numbering. Labels are 3D text anchored at the CA atoms.

    python -m profile_alignment.eval.make_mvs_fi1 PDB OUT_DIR
"""

import json
import sys
import zipfile
from pathlib import Path

from profile_alignment.eval.compare import load
from profile_alignment.eval.report_flat_regressions import region
from profile_alignment.eval.vote import positions

HEADER = "ERR2843419.5113"
JSONL = Path(__file__).parent / "out" / "ngs10k_v9.jsonl"
GREY = "#c8c8c8"
FWR, CDR = "#4c78a8", "#e45756"  # framework, CDR; residues without a number stay grey
N_RESIDUES = 124
LABELLED = range(47, 62)


def component(beg, end, color, children=()):
    return {
        "kind": "component",
        "params": {"selector": {"beg_label_seq_id": beg, "end_label_seq_id": end}},
        "children": [
            {
                "kind": "representation",
                "params": {"type": "cartoon"},
                "children": [{"kind": "color", "params": {"color": color}}],
            },
            *children,
        ],
    }


def colour_runs(labels: dict[int, str], locus: str) -> list[tuple[int, int, str]]:
    colours = []
    for i in range(1, N_RESIDUES + 1):
        reg = region(labels[i], "imgt", locus) if i in labels else "?"
        colours.append(CDR if reg.startswith("CDR") else FWR if reg.startswith("FW") else GREY)
    runs: list[tuple[int, int, str]] = []
    for i, c in enumerate(colours, 1):
        if runs and runs[-1][2] == c:
            runs[-1] = (runs[-1][0], i, c)
        else:
            runs.append((i, i, c))
    return runs


def build(pdb_name: str, title: str, labels: dict[int, str], locus: str) -> dict:
    comps = [component(b, e, c) for b, e, c in colour_runs(labels, locus)]
    prims = [
        {
            "kind": "primitive",
            "params": {
                "kind": "label",
                "position": {"label_seq_id": i, "label_atom_id": "CA"},
                "text": labels.get(i, "-"),
                "label_size": 1.6,
                "label_color": "#000000",
                "label_offset": 3.0,
            },
        }
        for i in LABELLED
    ]
    structure = {
        "kind": "structure",
        "params": {"type": "model"},
        "children": comps + [{"kind": "primitives", "params": {}, "children": prims}],
    }
    return {
        "metadata": {"version": "1", "title": title, "timestamp": "2026-12-07T00:00:00Z"},
        "root": {
            "kind": "root",
            "children": [
                {
                    "kind": "download",
                    "params": {"url": pdb_name},
                    "children": [{"kind": "parse", "params": {"format": "pdb"}, "children": [structure]}],
                }
            ],
        },
    }


def main(pdb: Path, out_dir: Path):
    pair = next(p for k, p in load(JSONL).items() if k[0] == HEADER and k[3] == "imgt")
    for name, rec in (("ssw", pair["ssw"]), ("hmm", pair["profile"])):
        labels = {i + 1: lab for i, lab in positions(rec, 0).items()}
        doc = build(
            pdb.name,
            f"FI-1 {HEADER}, Boltz-2 {pdb.stem}, FWR/CDR by {name.upper()} numbering, IMGT labels",
            labels,
            rec["locus"],
        )
        out = out_dir / f"{pdb.stem}_regions_{name}.mvsx"
        with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
            z.writestr("index.mvsj", json.dumps(doc))
            z.write(pdb, pdb.name)
        print(out, {i: labels.get(i) for i in LABELLED})


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
