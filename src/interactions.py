"""Interaction detection (protein-ligand and ligand-ligand) with PLIP-style geometric rules."""
from __future__ import annotations

from dataclasses import dataclass, asdict

import numpy as np
import pandas as pd

from .config import Thresholds
from .features import Features, ligand_features, protein_features
from .structure import Pose, Receptor, angle_deg


@dataclass
class Interaction:
    pose: str
    kind: str            # "protein-ligand" | "ligand-ligand"
    ligand: str
    partner: str         # residue label, or the other ligand's label
    type: str            # hydrogen_bond | hydrophobic | pi_stacking | pi_cation | salt_bridge | halogen_bond | metal_coordination
    subtype: str
    ligand_atom: str
    partner_atom: str
    distance: float
    angle: float | None
    confidence: str      # explicit_H | heavy_atom_only | geometry
    l_atoms: tuple       # atom indices on the ligand side (for QC and plotting)
    p_atoms: tuple       # atom indices on the partner side
    partner_is_ligand: bool


def _emit(out, pose_id, A: Features, B: Features, a_idx, b_idx, typ, sub, dist, ang, conf, kind):
    out.append(Interaction(pose_id, kind, A.owner(a_idx), B.owner(b_idx), typ, sub, A.label(a_idx), B.label(b_idx),
                           round(float(dist), 3), None if ang is None else round(float(ang), 1), conf,
                           tuple(a_idx), tuple(b_idx), B.owner_kind == "ligand"))


def _hbonds(out, pid, A, B, th, kind):
    # A donors -> B acceptors, then B donors -> A acceptors
    for X, Y, role in ((A, B, "donor=ligand"), (B, A, "donor=partner")):
        if X.t_d is None or Y.t_a is None:
            continue
        for i, d_idx in enumerate(X.d_idx):
            dpos = X.xyz(d_idx)
            for j in Y.t_a.query_ball_point(dpos, th.hbond_dist_max):
                a_idx = Y.a_idx[j]
                if X.owner(d_idx) == Y.owner(a_idx):
                    continue
                apos = Y.xyz(a_idx)
                dist = float(np.linalg.norm(dpos - apos))
                if dist < th.min_dist:
                    continue
                hs = X.d_h[i]
                if hs:
                    ang = max(angle_deg(dpos, X.atoms[h].xyz, apos) for h in hs)
                    if ang < th.hbond_don_angle_min:
                        continue
                    conf = "explicit_H"
                else:
                    ang, conf = None, "heavy_atom_only"
                if X is A:
                    _emit(out, pid, A, B, d_idx, a_idx, "hydrogen_bond", role, dist, ang, conf, kind)
                else:
                    _emit(out, pid, A, B, a_idx, d_idx, "hydrogen_bond", role, dist, ang, conf, kind)


def _hydrophobic(out, pid, A, B, th, kind):
    if A.t_h is None or B.t_h is None:
        return
    best = {}
    for ai in A.h_idx:
        xa = A.xyz(ai)
        for j in B.t_h.query_ball_point(xa, th.hydrophobic_dist_max):
            bj = B.h_idx[j]
            if A.owner(ai) == B.owner(bj):
                continue
            d = float(np.linalg.norm(xa - B.xyz(bj)))
            if d < th.min_dist:
                continue
            key = (ai, B.owner(bj))
            if key not in best or d < best[key][0]:
                best[key] = (d, bj)
    for (ai, _), (d, bj) in best.items():
        _emit(out, pid, A, B, ai, bj, "hydrophobic", "", d, None, "geometry", kind)


def _pistack(out, pid, A, B, th, kind):
    if A.t_r is None or B.t_r is None:
        return
    for i, ai in enumerate(A.r_idx):
        ca, na = A.xyz(ai), A.r_n[i]
        for j in B.t_r.query_ball_point(ca, th.pistack_dist_max):
            bj = B.r_idx[j]
            if A.owner(ai) == B.owner(bj):
                continue
            nb = B.r_n[j]
            v = B.xyz(bj) - ca
            dist = float(np.linalg.norm(v))
            if dist < th.min_dist:
                continue
            ang = float(np.degrees(np.arccos(np.clip(abs(np.dot(na, nb)), -1, 1))))
            if ang <= th.pistack_ang_dev:
                h = abs(float(np.dot(v, na)))
                offset = float(np.sqrt(max(dist ** 2 - h ** 2, 0.0)))
                if offset <= th.pistack_offset_max:
                    _emit(out, pid, A, B, ai, bj, "pi_stacking", "parallel", dist, ang, "geometry", kind)
            elif abs(ang - 90.0) <= th.pistack_ang_dev:
                _emit(out, pid, A, B, ai, bj, "pi_stacking", "T-shaped", dist, ang, "geometry", kind)


def _pication(out, pid, A, B, th, kind):
    for X, Y, swap in ((A, B, False), (B, A, True)):      # X rings vs Y cations
        if X.t_r is None or Y.t_p is None:
            continue
        for i, ri in enumerate(X.r_idx):
            c, n = X.xyz(ri), X.r_n[i]
            for j in Y.t_p.query_ball_point(c, th.pication_dist_max):
                pj = Y.p_idx[j]
                if X.owner(ri) == Y.owner(pj):
                    continue
                v = Y.xyz(pj) - c
                dist = float(np.linalg.norm(v))
                if dist < th.min_dist:
                    continue
                h = abs(float(np.dot(v, n)))
                offset = float(np.sqrt(max(dist ** 2 - h ** 2, 0.0)))
                if offset <= th.pication_offset_max:
                    if not swap:
                        _emit(out, pid, A, B, ri, pj, "pi_cation", "ligand_ring+partner_cation", dist, None, "geometry", kind)
                    else:
                        _emit(out, pid, A, B, pj, ri, "pi_cation", "partner_ring+ligand_cation", dist, None, "geometry", kind)


def _salt(out, pid, A, B, th, kind):
    for X, Y, swap in ((A, B, False), (B, A, True)):      # X cations vs Y anions
        if X.t_p is None or Y.t_n is None:
            continue
        for pi in X.p_idx:
            c = X.xyz(pi)
            for j in Y.t_n.query_ball_point(c, th.saltbridge_dist_max):
                nj = Y.n_idx[j]
                if X.owner(pi) == Y.owner(nj):
                    continue
                dist = float(np.linalg.norm(c - Y.xyz(nj)))
                if dist < th.min_dist:
                    continue
                if not swap:
                    _emit(out, pid, A, B, pi, nj, "salt_bridge", "ligand_cation", dist, None, "geometry", kind)
                else:
                    _emit(out, pid, A, B, nj, pi, "salt_bridge", "ligand_anion", dist, None, "geometry", kind)


def _halogen(out, pid, A, B, th, kind):
    if not A.x_idx or B.t_a is None:
        return
    lo = th.halogen_don_angle - th.halogen_angle_dev
    for xi, ci in A.x_idx:
        xpos = A.atoms[xi].xyz
        for j in B.t_a.query_ball_point(xpos, th.halogen_dist_max):
            b_idx = B.a_idx[j]
            if A.owner((xi,)) == B.owner(b_idx):
                continue
            apos = B.xyz(b_idx)
            dist = float(np.linalg.norm(xpos - apos))
            if dist < th.min_dist:
                continue
            ang = angle_deg(A.atoms[ci].xyz, xpos, apos)
            if ang >= lo:
                _emit(out, pid, A, B, (xi,), b_idx, "halogen_bond", "C-X...acceptor", dist, ang, "geometry", kind)


def _metal(out, pid, A, B, th, kind):
    if B.t_m is None or not A.c_idx:
        return
    for ai in A.c_idx:
        xa = A.xyz(ai)
        for j in B.t_m.query_ball_point(xa, th.metal_dist_max):
            mj = B.m_idx[j]
            d = float(np.linalg.norm(xa - B.xyz(mj)))
            if d >= th.min_dist:
                _emit(out, pid, A, B, ai, mj, "metal_coordination", B.atoms[mj[0]].element, d, None, "geometry", kind)


def detect_pair(out, pid, A: Features, B: Features, th: Thresholds, kind: str):
    _hbonds(out, pid, A, B, th, kind)
    _hydrophobic(out, pid, A, B, th, kind)
    _pistack(out, pid, A, B, th, kind)
    _pication(out, pid, A, B, th, kind)
    _salt(out, pid, A, B, th, kind)
    _halogen(out, pid, A, B, th, kind)
    if kind == "protein-ligand":
        _metal(out, pid, A, B, th, kind)


def _collapse_hbonds(items: list[Interaction]) -> list[Interaction]:
    """One physical H-bond must appear once. Where hydrogens are known (explicit_H) that call wins; where
    they are not, both donor roles of the same atom pair collapse into one 'donor=either' row."""
    groups: dict[tuple, list[Interaction]] = {}
    rest = []
    for it in items:
        if it.type != "hydrogen_bond":
            rest.append(it)
            continue
        a, b = (it.ligand, it.ligand_atom), (it.partner, it.partner_atom)
        key = (it.pose, it.kind) + ((a, b) if not it.partner_is_ligand else tuple(sorted((a, b))))
        groups.setdefault(key, []).append(it)
    for g in groups.values():
        explicit = [x for x in g if x.confidence == "explicit_H"]
        if explicit:
            rest.extend(explicit)
        elif len({x.subtype for x in g}) > 1:
            g[0].subtype = "donor=either"
            rest.append(g[0])
        else:
            rest.append(g[0])
    return rest


def analyze_pose(pose: Pose, rec_feat: Features, th: Thresholds, lig_feats: dict | None = None,
                 donor_mode: str = "auto") -> list[Interaction]:
    out: list[Interaction] = []
    feats = lig_feats or {k: ligand_features(L, th, donor_mode) for k, L in pose.ligands.items()}
    for F in feats.values():
        detect_pair(out, pose.pose_id, F, rec_feat, th, "protein-ligand")
    keys = list(feats)
    for i in range(len(keys)):
        for j in range(i + 1, len(keys)):
            detect_pair(out, pose.pose_id, feats[keys[i]], feats[keys[j]], th, "ligand-ligand")
    out = _collapse_hbonds(out)
    seen, uniq = set(), []
    for it in out:
        key = (it.pose, it.type, it.ligand, it.partner, it.ligand_atom, it.partner_atom, it.subtype)
        alt = (it.pose, it.type, it.partner, it.ligand, it.partner_atom, it.ligand_atom, it.subtype) if it.partner_is_ligand else None
        if key in seen or (alt and alt in seen):
            continue
        seen.add(key); uniq.append(it)
    return uniq


_MET_COLS = ["pose", "ligand", "ligand_atom", "element", "metal", "distance", "height_above_plane"]


def metal_proximity(pose: Pose, rec_feat: Features, th: Thresholds) -> pd.DataFrame:
    rows = []
    if rec_feat.t_m is None:
        return pd.DataFrame(columns=_MET_COLS)
    for lk, L in pose.ligands.items():
        for a in L.atoms:
            if a.is_h:
                continue
            for j in rec_feat.t_m.query_ball_point(a.xyz, th.metal_proximity_max):
                mpos = rec_feat.xyz(rec_feat.m_idx[j])
                n = rec_feat.m_normal[j]
                rows.append({"pose": pose.pose_id, "ligand": lk, "ligand_atom": f"{lk}.{a.name}", "element": a.element,
                             "metal": rec_feat.label(rec_feat.m_idx[j]),
                             "distance": round(float(np.linalg.norm(a.xyz - mpos)), 3),
                             "height_above_plane": None if n is None else round(abs(float(np.dot(a.xyz - mpos, n))), 3)})
    return pd.DataFrame(rows, columns=_MET_COLS)


def analyze_poses(receptor: Receptor, poses: list[Pose], th: Thresholds, donor_mode: str = "auto"):
    """Run all poses. Returns (interactions DataFrame, metal-proximity DataFrame, list of QC dicts)."""
    from .qc import pose_qc
    rf = protein_features(receptor, th)
    rows, mets, qcs = [], [], []
    for p in poses:
        lf = {k: ligand_features(L, th, donor_mode) for k, L in p.ligands.items()}
        inter = analyze_pose(p, rf, th, lf)
        rows += [asdict(i) for i in inter]
        m = metal_proximity(p, rf, th)
        if len(m):
            mets.append(m)
        qcs.append(pose_qc(p, receptor, rf, lf, inter, th))
    df = pd.DataFrame(rows, columns=list(Interaction.__dataclass_fields__)) if rows else pd.DataFrame(
        columns=list(Interaction.__dataclass_fields__))
    mdf = pd.concat(mets, ignore_index=True) if mets else pd.DataFrame(columns=_MET_COLS)
    return df, mdf, qcs
