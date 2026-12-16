"""Aggregation across poses: contact occupancy, single-vs-mixture comparison, site retention."""
from __future__ import annotations

import pandas as pd

KEY = ["ligand", "partner", "type"]


def occupancy(df: pd.DataFrame, total_poses: int, protein_only: bool = False) -> pd.DataFrame:
    """Fraction of poses in which each (ligand, partner, type) interaction occurs at least once."""
    if df.empty or total_poses == 0:
        return pd.DataFrame(columns=KEY + ["n_poses", "median_distance", "occupancy"])
    d = df[~df["partner_is_ligand"]] if protein_only else df
    g = d.groupby(KEY).agg(n_poses=("pose", "nunique"), median_distance=("distance", "median")).reset_index()
    g["occupancy"] = (g["n_poses"] / total_poses).round(3)
    g["median_distance"] = g["median_distance"].round(2)
    return g.sort_values(["ligand", "occupancy"], ascending=[True, False]).reset_index(drop=True)


def residue_occupancy(df: pd.DataFrame, total_poses: int) -> pd.DataFrame:
    """Occupancy of contact with each partner (any interaction type)."""
    cols = ["ligand", "partner", "partner_is_ligand", "n_poses", "types", "occupancy"]
    if df.empty or total_poses == 0:
        return pd.DataFrame(columns=cols)
    g = df.groupby(["ligand", "partner", "partner_is_ligand"]).agg(
        n_poses=("pose", "nunique"), types=("type", lambda s: ",".join(sorted(set(s))))).reset_index()
    g["occupancy"] = (g["n_poses"] / total_poses).round(3)
    return g.sort_values(["ligand", "occupancy"], ascending=[True, False]).reset_index(drop=True)


def consensus_partners(res_occ: pd.DataFrame, ligand: str, min_occupancy: float = 0.5) -> set:
    d = res_occ[(res_occ.ligand == ligand) & (~res_occ.partner_is_ligand.astype(bool)) & (res_occ.occupancy >= min_occupancy)]
    return set(d.partner)


def jaccard(a: set, b: set) -> float:
    return len(a & b) / len(a | b) if (a | b) else float("nan")


def compare_conditions(single_inter: pd.DataFrame, single_total: int, mix_inter: pd.DataFrame, mix_total: int,
                       min_occupancy: float = 0.5) -> dict:
    """Single docking (reference) vs mixture docking, per ligand.

    Returns {"retention": DataFrame, "delta": DataFrame}.
      retention : Jaccard of consensus contact residues (occupancy >= min_occupancy), the median fraction of the
                  single-docking consensus residues that each mixture pose keeps, and which residues were lost/gained
      delta     : per (ligand, residue) occupancy single, mixture and difference
    """
    so, mo = residue_occupancy(single_inter, single_total), residue_occupancy(mix_inter, mix_total)
    so, mo = so[~so.partner_is_ligand.astype(bool)], mo[~mo.partner_is_ligand.astype(bool)]
    ligands = sorted(set(mo.ligand) | set(so.ligand))
    ret_rows = []
    for L in ligands:
        ref = consensus_partners(so, L, min_occupancy)
        mix = consensus_partners(mo, L, min_occupancy)
        per_pose = []
        sub = mix_inter[(mix_inter.ligand == L) & (~mix_inter.partner_is_ligand.astype(bool))]
        for _, g in sub.groupby("pose"):
            per_pose.append(len(set(g.partner) & ref) / len(ref) if ref else float("nan"))
        n_zero = mix_total - sub["pose"].nunique()
        per_pose += [0.0 if ref else float("nan")] * max(n_zero, 0)
        kept = [x for x in per_pose if x == x]
        ret_rows.append({"ligand": L, "n_ref_residues": len(ref), "n_mixture_residues": len(mix),
                         "consensus_jaccard": round(jaccard(ref, mix), 3),
                         "median_fraction_of_ref_kept": round(float(pd.Series(kept).median()), 3) if kept else float("nan"),
                         "lost_residues": ",".join(sorted(ref - mix)), "gained_residues": ",".join(sorted(mix - ref))})
    m = so[["ligand", "partner", "occupancy"]].rename(columns={"occupancy": "occupancy_single"}).merge(
        mo[["ligand", "partner", "occupancy"]].rename(columns={"occupancy": "occupancy_mixture"}),
        on=["ligand", "partner"], how="outer").fillna(0.0)
    m["delta"] = (m["occupancy_mixture"] - m["occupancy_single"]).round(3)
    return {"retention": pd.DataFrame(ret_rows), "delta": m.sort_values(["ligand", "delta"]).reset_index(drop=True)}
