"""Interaction-relevant features (donors, acceptors, hydrophobic carbons, rings, charges, metals) for the
receptor and for ligands in one common container, so protein-ligand and ligand-ligand contacts share code."""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.spatial import cKDTree

from .config import Thresholds
from .structure import METALS, Atom, Ligand, Receptor, plane_fit

HYDROPHOBIC = {
    "ALA": {"CB"}, "VAL": {"CB", "CG1", "CG2"}, "LEU": {"CB", "CG", "CD1", "CD2"},
    "ILE": {"CB", "CG1", "CG2", "CD1"}, "MET": {"CB", "CG", "CE"}, "PRO": {"CB", "CG", "CD"},
    "PHE": {"CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"}, "TYR": {"CB", "CG", "CD1", "CD2", "CE1", "CE2"},
    "TRP": {"CB", "CG", "CD2", "CE3", "CZ2", "CZ3", "CH2"}, "LYS": {"CB", "CG", "CD"}, "ARG": {"CB", "CG"},
    "GLU": {"CB", "CG"}, "GLN": {"CB", "CG"}, "ASP": {"CB"}, "ASN": {"CB"}, "HIS": {"CB"}, "CYS": {"CB"},
    "THR": {"CG2"},
}
DONORS = {"ARG": {"NE", "NH1", "NH2"}, "ASN": {"ND2"}, "GLN": {"NE2"}, "HIS": {"ND1", "NE2"}, "LYS": {"NZ"},
          "SER": {"OG"}, "THR": {"OG1"}, "TRP": {"NE1"}, "TYR": {"OH"}}
ACCEPTORS = {"ASN": {"OD1"}, "ASP": {"OD1", "OD2"}, "GLN": {"OE1"}, "GLU": {"OE1", "OE2"}, "HIS": {"ND1", "NE2"},
             "SER": {"OG"}, "THR": {"OG1"}, "TYR": {"OH"}, "HEM": {"O1A", "O2A", "O1D", "O2D"},
             "HEC": {"O1A", "O2A", "O1D", "O2D"}}
STANDARD = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE",
            "PRO", "SER", "THR", "TRP", "TYR", "VAL"}
RINGS = {"PHE": [["CG", "CD1", "CE1", "CZ", "CE2", "CD2"]], "TYR": [["CG", "CD1", "CE1", "CZ", "CE2", "CD2"]],
         "TRP": [["CG", "CD1", "NE1", "CE2", "CD2"], ["CD2", "CE2", "CZ2", "CH2", "CZ3", "CE3"]],
         "HIS": [["CG", "ND1", "CE1", "NE2", "CD2"]]}
POS_CENTERS = {"LYS": [["NZ"]], "ARG": [["NE", "CZ", "NH1", "NH2"]]}
NEG_CENTERS = {"ASP": [["OD1", "OD2"]], "GLU": [["OE1", "OE2"]]}
_PYRROLES = [[f"N{x}", f"C1{x}", f"C2{x}", f"C3{x}", f"C4{x}"] for x in "ABCD"]
COFACTOR_RINGS = {"HEM": _PYRROLES, "HEC": _PYRROLES, "HEA": _PYRROLES, "HEB": _PYRROLES}


@dataclass
class Features:
    owner_kind: str                       # "protein" | "ligand"
    atoms: list = field(default_factory=list)
    d_idx: list = field(default_factory=list)
    d_h: list = field(default_factory=list)
    a_idx: list = field(default_factory=list)
    h_idx: list = field(default_factory=list)
    r_idx: list = field(default_factory=list)
    r_n: list = field(default_factory=list)
    r_src: list = field(default_factory=list)
    p_idx: list = field(default_factory=list)
    n_idx: list = field(default_factory=list)
    x_idx: list = field(default_factory=list)       # halogen donors: (X, C)
    c_idx: list = field(default_factory=list)       # ligand N/O/S atoms that can coordinate a metal
    m_idx: list = field(default_factory=list)
    m_normal: list = field(default_factory=list)    # heme plane normals of the metals (or None)
    notes: list = field(default_factory=list)
    _lig_label: str = ""

    def xyz(self, idx) -> np.ndarray:
        return np.mean([self.atoms[i].xyz for i in idx], axis=0)

    def owner(self, idx) -> str:
        if self.owner_kind == "protein":
            return self.atoms[idx[0]].res_label
        return self._lig_label

    def label(self, idx) -> str:
        if len(idx) == 1:
            return f"{self.owner(idx)}.{self.atoms[idx[0]].name}"
        names = ",".join(self.atoms[i].name for i in idx)
        return f"{self.owner(idx)}.[{names}]"

    def finalize(self):
        def tree(entries):
            return cKDTree(np.array([self.xyz(e) for e in entries])) if entries else None
        self.t_d, self.t_a, self.t_h = tree(self.d_idx), tree(self.a_idx), tree(self.h_idx)
        self.t_r, self.t_p, self.t_n = tree(self.r_idx), tree(self.p_idx), tree(self.n_idx)
        self.t_m = tree(self.m_idx)
        return self


def _group_residues(atoms: list[Atom]):
    res = {}
    for a in atoms:
        res.setdefault((a.chain, a.resseq, a.icode, a.resname), {}).setdefault(a.name, a.idx)
    return res


def protein_features(rec: Receptor, th: Thresholds) -> Features:
    atoms = rec.atoms
    f = Features("protein", atoms=atoms)
    heavy_idx = [a.idx for a in atoms if not a.is_h]
    heavy_tree = cKDTree(np.array([atoms[i].xyz for i in heavy_idx])) if heavy_idx else None
    h_of: dict[int, list[int]] = {}
    for a in atoms:
        if a.is_h and heavy_tree is not None:
            dist, j = heavy_tree.query(a.xyz)
            if dist <= 1.25:
                h_of.setdefault(heavy_idx[int(j)], []).append(a.idx)
    f.notes.append(f"receptor hydrogens: {sum(a.is_h for a in atoms)}")
    for (ch, rs, ic, rn), names in _group_residues(atoms).items():
        if rn in STANDARD:
            if "N" in names and rn != "PRO":
                f.d_idx.append((names["N"],)); f.d_h.append(h_of.get(names["N"], []))
            for nm in ("O", "OXT"):
                if nm in names:
                    f.a_idx.append((names[nm],))
            for nm in DONORS.get(rn, ()):
                if nm in names:
                    f.d_idx.append((names[nm],)); f.d_h.append(h_of.get(names[nm], []))
            for nm in ACCEPTORS.get(rn, ()):
                if nm in names:
                    f.a_idx.append((names[nm],))
            for nm in HYDROPHOBIC.get(rn, ()):
                if nm in names:
                    f.h_idx.append((names[nm],))
            for ring in RINGS.get(rn, ()):
                if all(n in names for n in ring):
                    ids = tuple(names[n] for n in ring)
                    _, nrm, _ = plane_fit(np.array([atoms[i].xyz for i in ids]))
                    f.r_idx.append(ids); f.r_n.append(nrm); f.r_src.append("residue-template")
            for grp in POS_CENTERS.get(rn, ()):
                if all(n in names for n in grp):
                    f.p_idx.append(tuple(names[n] for n in grp))
            for grp in NEG_CENTERS.get(rn, ()):
                if all(n in names for n in grp):
                    f.n_idx.append(tuple(names[n] for n in grp))
        else:
            for ring in COFACTOR_RINGS.get(rn, ()):
                if all(n in names for n in ring):
                    ids = tuple(names[n] for n in ring)
                    f.r_idx.append(ids); f.r_n.append(plane_fit(np.array([atoms[k].xyz for k in ids]))[1])
                    f.r_src.append("cofactor-template")
            polar = [atoms[k].xyz for k in names.values() if atoms[k].element in ("N", "O", "S")]
            for nm, i in names.items():
                el = atoms[i].element
                if el == "C" and not any(np.linalg.norm(atoms[i].xyz - p) < 1.7 for p in polar):
                    f.h_idx.append((i,))
                if el in METALS and atoms[i].record == "HETATM":
                    ids = [names[n] for n in ("NA", "NB", "NC", "ND") if n in names]
                    normal = None
                    if len(ids) == 4:
                        normal = plane_fit(np.array([atoms[k].xyz for k in ids]))[1]
                    f.m_idx.append((i,)); f.m_normal.append(normal)
                elif el == "O" and (rn in ACCEPTORS and nm in ACCEPTORS[rn] or rn not in ACCEPTORS):
                    f.a_idx.append((i,))
                    if h_of.get(i):
                        f.d_idx.append((i,)); f.d_h.append(h_of[i])
                elif el == "N" and h_of.get(i):
                    f.d_idx.append((i,)); f.d_h.append(h_of[i])
    return f.finalize()


def ligand_features(lig: Ligand, th: Thresholds, donor_mode: str = "auto") -> Features:
    atoms = lig.atoms
    f = Features("ligand", atoms=atoms)
    f._lig_label = lig.label
    if donor_mode not in ("auto", "explicit", "assume"):
        raise ValueError("donor_mode must be 'auto', 'explicit' or 'assume'")
    # explicit: donors are exactly the N/O atoms carrying an H in the file (right for Vina/PDBQT-derived files,
    # which keep every polar H). assume: every N/O may donate. auto: explicit if any H / AD type is present.
    explicit = (donor_mode == "explicit") or (donor_mode == "auto" and (lig.has_hydrogens or lig.has_ad_types))
    f.notes.append("explicit-H donors" if explicit else "no hydrogens: every N/O is treated as a possible donor")
    for a in atoms:
        i, el = a.idx, a.element
        hs = lig.h_neighbors(i)
        hv = lig.heavy_neighbors(i)
        if el in ("N", "O"):
            if explicit:
                if hs:
                    f.d_idx.append((i,)); f.d_h.append(hs)
            else:
                f.d_idx.append((i,)); f.d_h.append([])
            if lig.has_ad_types:
                if a.ad_type in ("OA", "OS", "NA", "NS"):
                    f.a_idx.append((i,))
            elif el == "O" or (not hs and len(hv) <= 2):
                f.a_idx.append((i,))
        if el in ("N", "O", "S"):
            f.c_idx.append((i,))
        if el == "C" and not any(atoms[j].element in ("N", "O", "S", "P") for j in hv):
            f.h_idx.append((i,))
        if el in ("CL", "BR", "I") and len(hv) == 1 and atoms[hv[0]].element == "C":
            f.x_idx.append((i, hv[0]))
    for r in lig.rings:
        if r.aromatic:
            f.r_idx.append(tuple(r.atoms)); f.r_n.append(r.normal); f.r_src.append(r.source)
    if explicit:
        for a in atoms:
            if a.element == "C":
                os_ = [j for j in lig.heavy_neighbors(a.idx) if atoms[j].element == "O"]
                if len(os_) == 2 and len(lig.heavy_neighbors(a.idx)) == 3 and all(
                        len(lig.heavy_neighbors(o)) == 1 and not lig.h_neighbors(o) for o in os_):
                    f.n_idx.append(tuple(os_))
            if a.element == "N" and len(list(lig.graph.neighbors(a.idx))) >= 4:
                f.p_idx.append((a.idx,))
    else:
        f.notes.append("no hydrogens: ligand charge groups (salt bridges, pi-cation) not evaluated")
    return f.finalize()
