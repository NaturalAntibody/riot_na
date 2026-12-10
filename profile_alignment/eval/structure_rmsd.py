"""
CA spread per IMGT position of the therapeutic Fv structures, numbered with riot's SSW scheme aligner and with the
profile HMM (docs/analysis/structural_rmsd_per_position.md).

A numbering that gives equivalent residues the same label has a small spread of the CA atoms of that label once the
structures are superposed.

1. every data/therapeutics_structures/*.pdb is read with structural_utils; its chain sequences are joined with
   data/therapeutics.csv (the file name is not a row number, so the join is validated by sequence)
2. the chains are numbered (IMGT) by riot with the SSW scheme aligner and with the HMM, the numbering is written to the
   structure with structural_utils (`pdb.apply_numbering`); H / L is taken from the locus, not from the chain id
3. all structures are superposed on a reference with ProDy `calcTransformation` over the common framework CA atoms
   (as abdesign/data/abb2_modelling/align.py)
4. for every IMGT position the CA of every structure is compared with the mean CA of that position: the distance is
   the RMSD of one atom; the list of values per position is summarised (mean, median, min, max, 25th / 75th percentile)

    python -m profile_alignment.eval.structure_rmsd
"""

import re
from pathlib import Path
from typing import Optional

import click
import numpy as np
import pandas as pd
from prody import calcTransformation
from structural_utils import load_pdb
from tqdm import tqdm

from riot_na import ChainType, Locus
from riot_na.api.riot_numbering import RiotNumberingAA, create_riot_aa
from riot_na.schemes.profile.aligner import ProfileSchemeAligner

REPO = Path(__file__).resolve().parents[2]
STRUCTURES = REPO / "data" / "therapeutics_structures"
THERAPEUTICS = REPO / "data" / "therapeutics.csv"
OUT = REPO / "profile_alignment" / "eval" / "out" / "structure_rmsd"
DOCS = REPO / "profile_alignment" / "docs" / "analysis"

CHAIN_IDS = ("H", "L")
XYZ = ["x_coord", "y_coord", "z_coord"]
IMGT_REGIONS = (
    ("FR1", 1, 26),
    ("CDR1", 27, 38),
    ("FR2", 39, 55),
    ("CDR2", 56, 65),
    ("FR3", 66, 104),
    ("CDR3", 105, 117),
    ("FR4", 118, 128),
)
FRAMEWORK = [(lo, hi) for name, lo, hi in IMGT_REGIONS if name.startswith("FR")]
MIN_COMMON = 30  # framework CA atoms shared with the reference needed to superpose a structure


def region(number: int) -> str:
    return next((name for name, lo, hi in IMGT_REGIONS if lo <= number <= hi), "other")


# --------------------------------------------------------------------------------------------------------------------
# 1. sequences and the join with therapeutics.csv
# --------------------------------------------------------------------------------------------------------------------
def structure_ids() -> list[int]:
    return sorted(int(p.stem) for p in STRUCTURES.glob("*.pdb"))


def join_therapeutics(sequences: dict[int, dict[str, str]]) -> pd.DataFrame:
    """One row per structure: the csv rows whose molecule_sequence contains the H / L chain sequence.

    status: unique (one therapeutic), shared (identical Fv in several therapeutics), no_match, or inconsistent (the H
    and L chain do not belong to a common therapeutic). name_check: ok (heavy / light chain names), swapped (the H
    chain of the file is a light chain of the therapeutic or the reverse), other (scFv, bispecific, unnamed chains).
    """
    table = pd.read_csv(THERAPEUTICS).iloc[:, :3]
    full = table.molecule_sequence.fillna("").tolist()
    rows = []
    for sid, seqs in sequences.items():
        hits = {c: [i for i, s in enumerate(full) if seqs[c] in s] for c in CHAIN_IDS}
        common = sorted({table.therapeutic[i] for i in hits["H"]} & {table.therapeutic[i] for i in hits["L"]})
        if not hits["H"] or not hits["L"]:
            status = "no_match"
        elif not common:
            status = "inconsistent"
        else:
            status = "unique" if len(common) == 1 else "shared"
        names = {
            c: " ".join(table.molecule_name[i].lower() for i in hits[c] if table.therapeutic[i] in common)
            for c in CHAIN_IDS
        }
        if ("light" in names["H"] and "heavy" not in names["H"]) or (
            "heavy" in names["L"] and "light" not in names["L"]
        ):
            name_check = "swapped"
        elif "heavy" in names["H"] and "light" in names["L"]:
            name_check = "ok"
        else:
            name_check = "other"
        rows.append(
            {
                "structure": sid,
                "status": status,
                "name_check": name_check,
                "therapeutics": ";".join(common),
                "h_rows": ",".join(map(str, hits["H"])),
                "l_rows": ",".join(map(str, hits["L"])),
                "h_names": ";".join(sorted({table.molecule_name[i] for i in hits["H"]})),
                "l_names": ";".join(sorted({table.molecule_name[i] for i in hits["L"]})),
                "vh": seqs["H"],
                "vl": seqs["L"],
            }
        )
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------------------------------------------------
# 2. numbering
# --------------------------------------------------------------------------------------------------------------------
def numbered_ca(structure: pd.DataFrame, riot: RiotNumberingAA, sid: int) -> Optional[pd.DataFrame]:
    """CA atoms of the structure with IMGT labels; chain_type (H / L) comes from the locus found by riot."""
    airrs = {
        chain: riot.run_on_sequence(f"{sid}|{chain}", sequence)
        for chain, sequence in structure.pdb.get_sequences().items()
    }
    if any(a.sequence_alignment_aa is None or not a.scheme_residue_mapping for a in airrs.values()):
        return None
    ca = structure.pdb.apply_numbering(airrs).pdb.select_atom_names("CA")
    ca = ca.dropna(subset=["scheme_residue_number"])
    ca = ca.assign(structure=sid)
    ca["chain_type"] = ca.chain_id.map({c: ChainType.from_locus(Locus(a.locus)).value for c, a in airrs.items()})
    return ca


# --------------------------------------------------------------------------------------------------------------------
# 3. superposition
# --------------------------------------------------------------------------------------------------------------------
def position_key(ca: pd.DataFrame) -> pd.Series:
    """Position label such as H111A (chain type, IMGT number, insertion)."""
    return ca.chain_type + ca.scheme_residue_number.astype(int).astype(str) + ca.scheme_insertion.fillna("")


def is_framework(ca: pd.DataFrame) -> pd.Series:
    number = ca.scheme_residue_number.astype(int)
    return pd.concat([(number >= lo) & (number <= hi) for lo, hi in FRAMEWORK], axis=1).any(axis=1)


def superpose(ca: pd.DataFrame, reference: pd.DataFrame) -> Optional[pd.DataFrame]:
    """CA atoms moved onto the reference; None when fewer than MIN_COMMON framework CA atoms are shared."""
    mine = ca[is_framework(ca)].assign(key=lambda d: position_key(d)).drop_duplicates("key").set_index("key")
    ref = reference[is_framework(reference)].assign(key=lambda d: position_key(d)).drop_duplicates("key")
    ref = ref.set_index("key")
    common = sorted(set(mine.index) & set(ref.index))
    if len(common) < MIN_COMMON:
        return None
    transformation = calcTransformation(mine.loc[common, XYZ].to_numpy(float), ref.loc[common, XYZ].to_numpy(float))
    moved = ca.copy()
    moved[XYZ] = transformation.apply(ca[XYZ].to_numpy(float))
    return moved


# --------------------------------------------------------------------------------------------------------------------
# 4. statistics
# --------------------------------------------------------------------------------------------------------------------
def distances(moved: dict[int, pd.DataFrame], aligner: str) -> pd.DataFrame:
    """Per structure and position: distance of the CA to the mean CA of the position (RMSD of a single atom)."""
    atoms = pd.concat(
        [ca.assign(position=position_key(ca)).drop_duplicates("position") for ca in moved.values()], ignore_index=True
    )[["structure", "chain_id", "residue_number", "position"] + XYZ]
    centroid = atoms.groupby("position")[XYZ].transform("mean").to_numpy(float)
    n = atoms.groupby("position").position.transform("size")
    atoms["rmsd"] = np.linalg.norm(atoms[XYZ].to_numpy(float) - centroid, axis=1)
    # distance to the mean of the other structures: no self term, so a rare label is not favoured by a small centroid
    atoms["rmsd_loo"] = np.where(n > 1, atoms.rmsd * n / (n - 1), np.nan)
    atoms["aligner"] = aligner
    return atoms.drop(columns=XYZ)


def sort_key(position: str) -> tuple:
    m = re.fullmatch(r"([HL])(\d+)([A-Z]*)", position)
    return (m.group(1), int(m.group(2)), m.group(3)) if m else (position, 0, "")


def summarise(values: pd.DataFrame) -> pd.DataFrame:
    stats = values.groupby(["aligner", "position"]).rmsd.agg(
        n="size",
        mean="mean",
        median="median",
        min="min",
        max="max",
        p25=lambda x: x.quantile(0.25),
        p75=lambda x: x.quantile(0.75),
    )
    stats = stats.reset_index()
    stats["order"] = stats.position.map(sort_key)
    stats["region"] = stats.position.str.extract(r"(\d+)")[0].astype(int).map(region)
    return stats.sort_values(["aligner", "order"]).drop(columns="order")


def report(stats: pd.DataFrame, values: pd.DataFrame, info: dict, min_n: int) -> str:
    superposed = ", ".join(f"{a} {n}" for a, n in info["superposed"].items())
    out = [
        "# CA spread per IMGT position, SSW vs HMM",
        "",
        "Generated by `profile_alignment/eval/structure_rmsd.py`. Method: structures numbered (IMGT) with riot (SSW) and",
        "with the HMM (v9) and labelled with structural_utils; superposed on a reference with ProDy over the common",
        "framework CA; per IMGT position, distance of each structure's CA to the mean CA of that position (RMSD of one",
        "atom).",
        "",
        f"Structures: {info['structures']}; numbered and superposed: {superposed}. Reference: structure "
        f"{info['reference']}. Join with therapeutics.csv: {info['join']}; chain names {info['names']}.",
        f"Positions with fewer than {min_n} structures are left out of the aggregate tables (all values are in the TSVs).",
        "",
        "## Pooled over every structure x position (Å)",
        "",
        "| aligner | CA values | mean | median | p75 | p95 |",
        "|---|---|---|---|---|---|",
    ]
    for aligner in ("ssw", "profile"):
        v = values[values.aligner == aligner].rmsd
        out.append(
            f"| {aligner} | {len(v)} | {v.mean():.3f} | {v.median():.3f} | {v.quantile(.75):.3f} | {v.quantile(.95):.3f} |"
        )

    wide = stats[stats.n >= min_n].pivot_table(index="position", columns="aligner", values=["mean", "median", "n"])
    wide.columns = [f"{a}_{b}" for a, b in wide.columns]
    wide = wide.dropna().reset_index()
    wide["region"] = wide.position.str.extract(r"(\d+)")[0].astype(int).map(region)
    wide["chain"] = wide.position.str[0]
    wide["diff"] = wide.mean_profile - wide.mean_ssw
    out += [
        "",
        f"Positions with n >= {min_n} in both: {len(wide)}; HMM lower mean by > 0.05 Å: {(wide['diff'] < -0.05).sum()}; "
        f"SSW lower by > 0.05 Å: {(wide['diff'] > 0.05).sum()}; within 0.05 Å: {(wide['diff'].abs() <= 0.05).sum()}.",
        "",
        "## Per region (mean over positions of the per-position statistic, Å)",
        "",
        "| chain | region | positions | SSW mean | HMM mean | SSW median | HMM median |",
        "|---|---|---|---|---|---|---|",
    ]
    for chain in "HL":
        for name, _, _ in IMGT_REGIONS:
            r = wide[(wide.chain == chain) & (wide.region == name)]
            if len(r):
                out.append(
                    f"| {chain} | {name} | {len(r)} | {r.mean_ssw.mean():.3f} | {r.mean_profile.mean():.3f} | "
                    f"{r.median_ssw.mean():.3f} | {r.median_profile.mean():.3f} |"
                )

    out += [
        "",
        "## Positions with the largest difference",
        "",
        "| position | n SSW | n HMM | SSW mean | HMM mean | SSW median | HMM median |",
        "|---|---|---|---|---|---|---|",
    ]
    ordered = wide.sort_values("diff")
    for _, r in pd.concat([ordered.head(6), ordered.tail(6)]).iterrows():
        out.append(
            f"| {r.position} | {int(r.n_ssw)} | {int(r.n_profile)} | {r.mean_ssw:.3f} | {r.mean_profile:.3f} | "
            f"{r.median_ssw:.3f} | {r.median_profile:.3f} |"
        )

    both = values[values.aligner == "ssw"].merge(
        values[values.aligner == "profile"], on=["structure", "chain_id", "residue_number"], suffixes=("_ssw", "_hmm")
    )
    d = both[both.position_ssw != both.position_hmm].dropna(subset=["rmsd_loo_ssw", "rmsd_loo_hmm"])
    out += [
        "",
        "## Residues labelled differently by SSW and HMM (paired, leave-one-out distance, Å)",
        "",
        f"{len(d)} residues in {d.structure.nunique()} structures (of {both.structure.nunique()}). The distance is taken to",
        "the mean of the *other* structures with that label, so a rare label is not favoured by its own weight.",
        "",
        "| HMM closer | SSW closer | SSW mean | HMM mean | SSW median | HMM median |",
        "|---|---|---|---|---|---|",
        f"| {(d.rmsd_loo_hmm < d.rmsd_loo_ssw - 1e-6).sum()} | {(d.rmsd_loo_ssw < d.rmsd_loo_hmm - 1e-6).sum()} | "
        f"{d.rmsd_loo_ssw.mean():.3f} | {d.rmsd_loo_hmm.mean():.3f} | {d.rmsd_loo_ssw.median():.3f} | "
        f"{d.rmsd_loo_hmm.median():.3f} |",
    ]
    return "\n".join(out) + "\n"


# --------------------------------------------------------------------------------------------------------------------
@click.command()
@click.option("--out-dir", type=click.Path(path_type=Path), default=OUT)
@click.option("--min-n", type=int, default=10)
@click.option("--limit", type=int, default=None, help="only the first N structures (debugging)")
@click.option("--docs/--no-docs", default=True)
def main(out_dir: Path, min_n: int, limit: Optional[int], docs: bool) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    ssw = create_riot_aa()
    riots = {"ssw": ssw, "profile": RiotNumberingAA(ssw.vjc_aligner_aa, ProfileSchemeAligner())}

    ids = structure_ids()[:limit]
    structures, sequences = {}, {}
    for sid in tqdm(ids, desc="load"):
        structure = load_pdb(str(STRUCTURES / f"{sid}.pdb"))
        if structure["alt_loc"].any():
            structure = structure.pdb.drop_altloc_atoms()
        structures[sid] = structure
        sequences[sid] = structure.pdb.get_sequences()
    join = join_therapeutics(sequences)
    join.to_csv(out_dir / "structures_join.tsv", sep="\t", index=False)
    print(join.status.value_counts().to_dict(), join.name_check.value_counts().to_dict())

    numbered: dict[str, dict[int, pd.DataFrame]] = {a: {} for a in riots}
    for aligner, riot in riots.items():
        for sid in tqdm(ids, desc=f"number {aligner}"):
            ca = numbered_ca(structures[sid], riot, sid)
            if ca is not None and ca.chain_type.nunique() == 2:  # one heavy and one light chain
                numbered[aligner][sid] = ca
    # reference: the structure with most framework positions under SSW numbering (the same for both aligners)
    reference_id = max(numbered["ssw"], key=lambda s: (is_framework(numbered["ssw"][s]).sum(), -s))
    values, superposed = [], {}
    for aligner in riots:
        reference = numbered[aligner].get(reference_id, numbered["ssw"][reference_id])
        moved = {}
        for sid, ca in tqdm(numbered[aligner].items(), desc=f"superpose {aligner}"):
            result = superpose(ca, reference)
            if result is not None:
                moved[sid] = result
        superposed[aligner] = len(moved)
        values.append(distances(moved, aligner))
    values_df = pd.concat(values, ignore_index=True)
    values_df.to_csv(out_dir / "rmsd_values.tsv.gz", sep="\t", index=False, float_format="%.4f")
    stats = summarise(values_df)
    stats.to_csv(out_dir / "rmsd_per_position.tsv", sep="\t", index=False, float_format="%.4f")
    info = {
        "structures": len(ids),
        "superposed": superposed,
        "reference": reference_id,
        "join": join.status.value_counts().to_dict(),
        "names": join.name_check.value_counts().to_dict(),
    }
    text = report(stats, values_df, info, min_n)
    (out_dir / "summary.md").write_text(text)
    if docs:
        DOCS.mkdir(parents=True, exist_ok=True)
        (DOCS / "structural_rmsd_per_position.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()  # pylint: disable=no-value-for-parameter
