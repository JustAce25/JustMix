"""Exporters: provenance JSON, PyMOL script."""
from __future__ import annotations

import hashlib
import platform
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from . import __version__
from .config import Thresholds

PYMOL_RGB = {"hydrogen_bond": (0.12, 0.47, 0.71), "hydrophobic": (0.55, 0.55, 0.55), "pi_stacking": (0.17, 0.63, 0.17),
             "pi_cation": (0.58, 0.40, 0.74), "salt_bridge": (0.84, 0.15, 0.16), "halogen_bond": (0.09, 0.75, 0.81),
             "metal_coordination": (1.0, 0.5, 0.05)}


def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def provenance(inputs, ligand_specs, th: Thresholds, n_poses: int, argv=None, extra=None) -> dict:
    import networkx, numpy, pandas, scipy
    d = {"justmix_version": __version__, "created_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
         "python": sys.version.split()[0], "platform": platform.platform(),
         "libraries": {"numpy": numpy.__version__, "pandas": pandas.__version__, "scipy": scipy.__version__,
                       "networkx": networkx.__version__},
         "command": argv, "inputs": [{"file": str(p), "sha256": sha256(p)} for p in inputs],
         "ligand_specs": list(ligand_specs), "n_poses": n_poses, "thresholds": th.to_dict()}
    if extra:
        d.update(extra)
    return d


def _sel(a, obj="mol"):
    ch = a.chain if a.chain.strip() else "''"
    return f"({obj} and chain {ch} and resi {a.resseq}{a.icode.strip()} and name {a.name})"


def write_pymol(path, structure_file, pose, receptor, inter_df) -> str:
    """PyMOL script that loads the structure and draws every interaction of one pose as a coloured distance
    object. Ring and charge-centre interactions use pseudoatoms at the group centroid. The script is plain
    generated text and has not been run against every PyMOL version."""
    lines = [f"# justmix — {pose.pose_id}", f"load {Path(structure_file).resolve()}, mol, state=0",
             "hide everything", "show cartoon, mol and polymer", "set cartoon_transparency, 0.6",
             "show sticks, mol and not polymer", "util.cbag mol and not polymer"]
    for t, rgb in PYMOL_RGB.items():
        lines.append(f"set_color mm_{t}, [{rgb[0]:.2f}, {rgb[1]:.2f}, {rgb[2]:.2f}]")
    n = 0
    for r in inter_df.itertuples():
        L = pose.ligands[r.ligand]
        P = pose.ligands[r.partner].atoms if r.partner_is_ligand else receptor.atoms

        def point(atoms, idx):
            nonlocal n
            if len(idx) == 1:
                return _sel(atoms[idx[0]])
            c = np.mean([atoms[i].xyz for i in idx], axis=0)
            n += 1
            name = f"mm_c{n}"
            lines.append(f"pseudoatom {name}, pos=[{c[0]:.3f}, {c[1]:.3f}, {c[2]:.3f}]")
            return name

        a, b = point(L.atoms, r.l_atoms), point(P, r.p_atoms)
        nm = f"mm_{r.type}_{n}_{r.ligand}"
        n += 1
        lines += [f"distance {nm}, {a}, {b}", f"color mm_{r.type}, {nm}", f"hide labels, {nm}"]
    lines += ["set dash_gap, 0.25", "set dash_radius, 0.06", "zoom mol and not polymer, 8"]
    Path(path).write_text("\n".join(lines) + "\n")
    return str(path)
