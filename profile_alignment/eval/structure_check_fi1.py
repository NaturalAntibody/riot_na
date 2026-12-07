"""Per-residue pLDDT, relative SASA and crude phi/psi class of the Boltz models of FI-1 (docs/structures/FI-1_ERR2843419.5113), next to the SSW / HMM / ANARCI labels.

python -m profile_alignment.eval.structure_check_fi1
"""

import json
import math
import sys

from Bio.PDB import PDBParser, PPBuilder, ShrakeRupley

from profile_alignment.eval.compare import load
from profile_alignment.eval.vote import anarci_positions, load_anarci, positions

h = "ERR2843419.5113"
D = "profile_alignment/docs/structures/FI-1_ERR2843419.5113"
pairs = load("profile_alignment/eval/out/ngs10k_v9.jsonl")
an = load_anarci("profile_alignment/eval/out/ngs10k_anarci.jsonl")
r = pairs[(h, "single", 0, "imgt")]
q = r["ssw"]["query"]
ps, pp = positions(r["ssw"], 0), positions(r["profile"], 0)
pa = anarci_positions(an[h]["imgt"], set(ps) | set(pp))
MAXSASA = {
    "A": 129,
    "R": 274,
    "N": 195,
    "D": 193,
    "C": 167,
    "Q": 225,
    "E": 223,
    "G": 104,
    "H": 224,
    "I": 197,
    "L": 201,
    "K": 236,
    "M": 224,
    "F": 240,
    "P": 159,
    "S": 155,
    "T": 172,
    "W": 285,
    "Y": 263,
    "V": 174,
}
three = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}
res = {}
for m in (0, 1, 2):
    s = PDBParser(QUIET=True).get_structure("x", f"{D}/FI-1_model_{m}.pdb")
    ShrakeRupley().compute(s[0], level="R")
    ch = list(s[0])[0]
    residues = list(ch)
    phipsi = {}
    for pp_ in PPBuilder().build_peptides(ch):
        for rr, (phi, psi) in zip(pp_, pp_.get_phi_psi_list()):
            phipsi[rr.id[1]] = (None if phi is None else math.degrees(phi), None if psi is None else math.degrees(psi))
    for i, rr in enumerate(residues):
        aa = three.get(rr.get_resname(), "X")
        assert aa == q[i], (i, aa, q[i])
        plddt = sum(a.get_bfactor() for a in rr) / len(rr)
        phi, psi = phipsi.get(rr.id[1], (None, None))
        ss = (
            "?"
            if phi is None or psi is None
            else (
                "E" if phi < -45 and (psi > 90 or psi < -150) else "H" if -160 < phi < -20 and -80 < psi < 10 else "L"
            )
        )
        res.setdefault(i, []).append((plddt, rr.sasa / MAXSASA[aa], ss))
print("idx res | SSW | HMM | ANARCI | pLDDT(m0,m1,m2) | relSASA | SS (3 models)")
for i in range(44, 70):
    d = res[i]
    f = lambda m: m.get(i, "·")
    print(
        f"{i+1:3d} {q[i]} | {f(ps):>5s} | {f(pp):>5s} | {f(pa):>5s} | {'/'.join(str(round(x[0])) for x in d)} | {'/'.join(f'{x[1]:.2f}' for x in d)} | {''.join(x[2] for x in d)}"
    )
import statistics

print("mean pLDDT per model:", [round(statistics.mean(res[i][m][0] for i in res), 1) for m in range(3)])
