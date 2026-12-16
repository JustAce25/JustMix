"""Built-in quality control: what was perceived, what was not evaluated, and a recomputation of every
reported distance from the original coordinates."""
from __future__ import annotations

import numpy as np

from .config import Thresholds


def verify_distances(interactions, pose, receptor, tol: float = 0.002):
    checked = bad = 0
    for it in interactions:
        L = pose.ligands[it.ligand]
        la = np.mean([L.atoms[i].xyz for i in it.l_atoms], axis=0)
        P = pose.ligands[it.partner].atoms if it.partner_is_ligand else receptor.atoms
        pa = np.mean([P[i].xyz for i in it.p_atoms], axis=0)
        checked += 1
        if abs(float(np.linalg.norm(la - pa)) - it.distance) > tol:
            bad += 1
    return checked, bad


def pose_qc(pose, receptor, rec_feat, lig_feats, interactions, th: Thresholds) -> dict:
    warnings, ligs = [], {}
    heavy_mask = np.array([not a.is_h for a in receptor.atoms]) if receptor.atoms else np.array([], bool)
    for k, L in pose.ligands.items():
        F = lig_feats[k]
        n_arom = sum(r.aromatic for r in L.rings)
        info = {"n_atoms": len(L.atoms), "n_heavy": len(L.heavy), "has_hydrogens": L.has_hydrogens,
                "has_ad_types": L.has_ad_types, "n_rings": len(L.rings), "n_aromatic_rings": n_arom,
                "ring_sources": sorted({r.source for r in L.rings}), "notes": list(F.notes)}
        hv = np.array([L.atoms[i].xyz for i in L.heavy])
        close, mind = 0, float("inf")
        for x in hv:
            for j in receptor.tree.query_ball_point(x, th.clash_dist):
                if heavy_mask[j]:
                    close += 1
                    mind = min(mind, float(np.linalg.norm(x - receptor.xyz[j])))
        info["receptor_clash_pairs"] = close
        ligs[k] = info
        if close:
            warnings.append(f"{k}: {close} heavy-atom pair(s) with the receptor closer than {th.clash_dist} A (min {mind:.2f})")
        if L.rings and n_arom == 0:
            warnings.append(f"{k}: {len(L.rings)} ring(s) found but none perceived aromatic "
                            f"(source: {info['ring_sources']}) — check ring typing if the ligand should be aromatic")
        if any("no hydrogens" in n for n in F.notes):
            warnings.append(f"{k}: no hydrogens — H-bond donors are guessed from N/O atoms (confidence 'heavy_atom_only'), "
                            f"charged groups are not evaluated (use --ligand-donors explicit if the file keeps all polar H)")
    keys = list(pose.ligands)
    for i in range(len(keys)):
        for j in range(i + 1, len(keys)):
            a = np.array([pose.ligands[keys[i]].atoms[x].xyz for x in pose.ligands[keys[i]].heavy])
            b = np.array([pose.ligands[keys[j]].atoms[x].xyz for x in pose.ligands[keys[j]].heavy])
            d = float(np.min(np.linalg.norm(a[:, None] - b[None], axis=2)))
            if d < th.clash_dist:
                warnings.append(f"{keys[i]}/{keys[j]}: ligands overlap (closest heavy atoms {d:.2f} A)")
    checked, bad = verify_distances(interactions, pose, receptor)
    if bad:
        warnings.append(f"internal check failed: {bad}/{checked} reported distances disagree with the coordinates")
    return {"pose": pose.pose_id, "ligands": ligs, "distances_checked": checked, "distances_mismatch": bad,
            "warnings": warnings}
