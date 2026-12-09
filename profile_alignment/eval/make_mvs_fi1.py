"""MolViewSpec (.mvsx) for a Boltz model of an FI case (docs/structures): two copies of the model side by side (the second one's
coordinates shifted by 50 angstrom along x in a second file inside the archive), cartoon coloured by region (FWR / CDR) and IMGT number labels from the SSW numbering (copy 1) and the HMM
numbering (copy 2). Labels are 3D text anchored at the CA atoms.

    python -m profile_alignment.eval.make_mvs_fi1 PDB_OR_CIF OUT_DIR [HEADER] [RECORDS.jsonl]

HEADER defaults to FI-1's read. Number labels cover the residues where SSW and the HMM differ, plus 3 on each side.
"""

import json
import sys
import zipfile
from pathlib import Path

from profile_alignment.eval.compare import load
from profile_alignment.eval.report_flat_regressions import region
from profile_alignment.eval.vote import positions

HEADER = "ERR2843419.5113"
JSONL = Path(__file__).parent / "out" / "fi_cases.jsonl"
GREY = "#c8c8c8"
FWR, CDR = "#4c78a8", "#e45756"  # framework, CDR; residues without a number stay grey
CONTEXT = 3
SHIFT = 50.0  # angstrom between the SSW copy and the HMM copy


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


def colour_runs(labels: dict[int, str], locus: str, n_residues: int) -> list[tuple[int, int, str]]:
    colours = []
    for i in range(1, n_residues + 1):
        reg = region(labels[i], "imgt", locus) if i in labels else "?"
        colours.append(CDR if reg.startswith("CDR") else FWR if reg.startswith("FW") else GREY)
    runs: list[tuple[int, int, str]] = []
    for i, c in enumerate(colours, 1):
        if runs and runs[-1][2] == c:
            runs[-1] = (runs[-1][0], i, c)
        else:
            runs.append((i, i, c))
    return runs


def structure_node(title: str, labels: dict[int, str], locus: str, n_residues: int, labelled: range) -> dict:
    """One copy of the structure, coloured by region from `labels`."""
    comps = [component(b, e, c) for b, e, c in colour_runs(labels, locus, n_residues)]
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
        for i in labelled
    ]
    prims.append(
        {
            "kind": "primitive",
            "params": {
                "kind": "label",
                "position": {"label_seq_id": 1, "label_atom_id": "CA"},
                "text": title,
                "label_size": 4.0,
                "label_color": "#000000",
                "label_offset": 8.0,
            },
        }
    )
    return {
        "kind": "structure",
        "params": {"type": "model"},
        "children": comps + [{"kind": "primitives", "params": {}, "children": prims}],
    }


def shifted_copy(text: str, is_cif: bool, shift: float) -> str:
    """The structure file with x += shift on every atom. The shift is baked into the coordinates (no MolViewSpec
    transform), so labels and colours of the copy are anchored on the moved atoms."""
    lines, columns, x_index = [], [], None
    for line in text.splitlines():
        if is_cif:
            if line.startswith("_atom_site."):
                columns.append(line.split()[0])
            elif line.startswith(("ATOM", "HETATM")):
                if x_index is None:
                    x_index = columns.index("_atom_site.Cartn_x")
                parts = line.split()
                parts[x_index] = f"{float(parts[x_index]) + shift:.5f}"
                line = " ".join(parts)
        elif line.startswith(("ATOM", "HETATM")):
            line = f"{line[:30]}{float(line[30:38]) + shift:8.3f}{line[38:]}"
        lines.append(line)
    return "\n".join(lines) + "\n"


def build(files: list[str], title: str, copies: list[dict]) -> dict:
    """One download -> parse -> structure chain per file."""
    chains = []
    for name, copy in zip(files, copies):
        fmt = "mmcif" if name.endswith(".cif") else "pdb"
        chains.append(
            {
                "kind": "download",
                "params": {"url": name},
                "children": [{"kind": "parse", "params": {"format": fmt}, "children": [copy]}],
            }
        )
    return {
        "metadata": {"version": "1", "title": title, "timestamp": "2026-12-07T00:00:00Z"},
        "root": {"kind": "root", "children": chains},
    }


def main(pdb: Path, out_dir: Path, header: str = HEADER, jsonl: Path = JSONL):
    pair = next(p for k, p in load(jsonl).items() if k[0] == header and k[3] == "imgt")
    n_residues = len(pair["ssw"]["query"])
    ssw, hmm = positions(pair["ssw"], 0), positions(pair["profile"], 0)
    diff = [i + 1 for i in set(ssw) | set(hmm) if ssw.get(i) != hmm.get(i)]
    labelled = range(max(1, min(diff) - CONTEXT), min(n_residues, max(diff) + CONTEXT) + 1)
    case = out_dir.name.split("_")[0]
    copies = []
    for name, rec in (("SSW numbering", pair["ssw"]), ("HMM numbering", pair["profile"])):
        labels = {i + 1: lab for i, lab in positions(rec, 0).items()}
        copies.append(structure_node(name, labels, rec["locus"], n_residues, labelled))
    shifted_name = f"{pdb.stem}_shifted_x{int(SHIFT)}{pdb.suffix}"
    doc = build(
        [pdb.name, shifted_name],
        f"{case} {header}, Boltz-2 {pdb.stem}: SSW (left) and HMM (right) numbering, FWR/CDR colours",
        copies,
    )
    out = out_dir / f"{pdb.stem}_regions_ssw_vs_hmm.mvsx"
    with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("index.mvsj", json.dumps(doc))
        z.write(pdb, pdb.name)
        z.writestr(shifted_name, shifted_copy(pdb.read_text(), pdb.suffix == ".cif", SHIFT))
    print(out)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]), *(sys.argv[3:4] or [HEADER]), *(Path(a) for a in sys.argv[4:5]))
