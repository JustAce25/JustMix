"""Structure parsing: PDB / PDBQT atoms, receptor and ligand objects, bond and ring perception."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.spatial import cKDTree

from .config import Thresholds

COV_R = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "S": 1.05, "P": 1.07, "F": 0.57, "CL": 1.02,
         "BR": 1.20, "I": 1.39, "SE": 1.20}
AD2EL = {"A": "C", "C": "C", "N": "N", "NA": "N", "NS": "N", "OA": "O", "OS": "O", "O": "O", "S": "S",
         "SA": "S", "HD": "H", "H": "H", "HS": "H", "F": "F", "CL": "CL", "BR": "BR", "I": "I", "P": "P",
         "FE": "FE", "ZN": "ZN", "MG": "MG", "MN": "MN", "CA": "CA"}
METALS = {"FE", "ZN", "MG", "MN", "CA", "CU", "NI", "CO", "K"}
WATER = {"HOH", "WAT", "DOD", "H2O"}
TWO_LETTER = {"CL", "BR", "FE", "ZN", "MG", "MN", "CA", "CU", "NI", "CO", "SE"}


@dataclass
class Atom:
    idx: int
    serial: int
    name: str
    resname: str
    chain: str
    resseq: int
    icode: str
    xyz: np.ndarray
    element: str
    record: str
    ad_type: str = ""
    charge: float = 0.0

    @property
    def res_label(self) -> str:
        return f"{self.chain}:{self.resname}{self.resseq}{self.icode.strip()}"

    @property
    def is_h(self) -> bool:
        return self.element == "H"


def _element(name: str, col: str, ad_type: str) -> str:
    if ad_type:
        el = AD2EL.get(ad_type.upper(), ad_type[:1].upper())
        return "H" if el in ("H", "D") else el
    col = col.strip().upper()
    if col:
        return "H" if col == "D" else col
    n = name.strip().lstrip("0123456789")
    if n[:2].upper() in TWO_LETTER and len(n) >= 2 and n[:2].isupper():
        return n[:2].upper()
    return n[:1].upper()


def parse_atoms(path: str | Path) -> dict[int, list[Atom]]:
    """Return {model number: atoms}. Handles PDB and PDBQT, with or without MODEL records."""
    path = Path(path)
    is_qt = path.suffix.lower() == ".pdbqt"
    models: dict[int, list[Atom]] = {}
    cur, mnum = [], 1
    started = False
    for raw in path.read_text().splitlines():
        rec = raw[:6].strip()
        if rec == "MODEL":
            if started and cur:
                models[mnum] = cur
            try:
                mnum = int(raw.split()[1])
            except (IndexError, ValueError):
                mnum = len(models) + 1
            cur, started = [], True
        elif rec == "ENDMDL":
            if cur:
                models[mnum] = cur
            cur = []
        elif rec in ("ATOM", "HETATM"):
            ln = raw.ljust(80)
            try:
                xyz = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
                resseq = int(ln[22:26])
            except ValueError:
                continue
            ad = raw.split()[-1] if is_qt else ""
            try:
                q = float(ln[70:76]) if is_qt else 0.0
            except ValueError:
                q = 0.0
            cur.append(Atom(len(cur), int(ln[6:11]) if ln[6:11].strip().isdigit() else len(cur) + 1,
                            ln[12:16].strip(), ln[17:20].strip(), ln[21], resseq, ln[26], xyz,
                            _element(ln[12:16], ln[76:78], ad), rec, ad, q))
    if cur:
        models[mnum] = cur
    return models


def angle_deg(a, b, c) -> float:
    v1, v2 = np.asarray(a) - np.asarray(b), np.asarray(c) - np.asarray(b)
    n = np.linalg.norm(v1) * np.linalg.norm(v2)
    if n == 0:
        return 0.0
    return float(np.degrees(np.arccos(np.clip(np.dot(v1, v2) / n, -1, 1))))


def plane_fit(P: np.ndarray):
    """centroid, unit normal, rms deviation from the best-fit plane."""
    c = P.mean(0)
    _, s, vt = np.linalg.svd(P - c)
    n = vt[-1]
    rms = float(np.sqrt(np.mean(((P - c) @ n) ** 2)))
    return c, n / np.linalg.norm(n), rms


def perceive_bonds(atoms: list[Atom], tol: float = 0.45) -> nx.Graph:
    g = nx.Graph()
    g.add_nodes_from(range(len(atoms)))
    if len(atoms) < 2:
        return g
    xyz = np.array([a.xyz for a in atoms])
    tree = cKDTree(xyz)
    for i, j in tree.query_pairs(3.2):
        ei, ej = atoms[i].element, atoms[j].element
        if ei == "H" and ej == "H":
            continue
        if ei in METALS or ej in METALS:
            continue
        d = float(np.linalg.norm(xyz[i] - xyz[j]))
        if 0.4 < d < COV_R.get(ei, 0.8) + COV_R.get(ej, 0.8) + tol:
            g.add_edge(i, j, length=d)
    return g


@dataclass
class Ring:
    atoms: list[int]
    centroid: np.ndarray
    normal: np.ndarray
    planarity_rms: float
    aromatic: bool
    source: str   # "ad_type" | "geometry" | "not-planar" | "size"


@dataclass
class Ligand:
    label: str
    atoms: list[Atom]
    graph: nx.Graph
    rings: list[Ring]
    has_hydrogens: bool
    has_ad_types: bool

    @property
    def heavy(self) -> list[int]:
        return [a.idx for a in self.atoms if not a.is_h]

    def xyz(self) -> np.ndarray:
        return np.array([a.xyz for a in self.atoms])

    def heavy_neighbors(self, i: int) -> list[int]:
        return [j for j in self.graph.neighbors(i) if not self.atoms[j].is_h]

    def h_neighbors(self, i: int) -> list[int]:
        return [j for j in self.graph.neighbors(i) if self.atoms[j].is_h]


_BOND_RANGE = {("C", "C"): (1.33, 1.46), ("C", "N"): (1.29, 1.42), ("C", "O"): (1.32, 1.40), ("C", "S"): (1.66, 1.78),
               ("N", "N"): (1.28, 1.40)}


def _ring_aromatic(atoms, ring_idx, graph, th: Thresholds, has_types: bool):
    P = np.array([atoms[i].xyz for i in ring_idx])
    c, n, rms = plane_fit(P)
    if len(ring_idx) not in (5, 6):
        return Ring(ring_idx, c, n, rms, False, "size")
    if rms > th.aromatic_planarity_rms:
        return Ring(ring_idx, c, n, rms, False, "not-planar")
    if has_types:
        carbons = [i for i in ring_idx if atoms[i].element == "C"]
        ok = bool(carbons) and all(atoms[i].ad_type == "A" for i in carbons)
        return Ring(ring_idx, c, n, rms, ok, "ad_type")
    for a, b in zip(ring_idx, ring_idx[1:] + ring_idx[:1]):
        pair = tuple(sorted((atoms[a].element, atoms[b].element)))
        lo, hi = _BOND_RANGE.get(pair, (1.25, 1.50))
        d = float(np.linalg.norm(atoms[a].xyz - atoms[b].xyz))
        if not lo <= d <= hi:
            return Ring(ring_idx, c, n, rms, False, "geometry")
    return Ring(ring_idx, c, n, rms, True, "geometry")


def _ordered_ring(cycle_nodes, graph):
    nodes = list(cycle_nodes)
    sub = graph.subgraph(nodes)
    start = nodes[0]
    order, prev, cur = [start], None, start
    while True:
        nxt = [n for n in sub.neighbors(cur) if n != prev and n not in order[1:]]
        if not nxt:
            break
        prev, cur = cur, nxt[0]
        if cur == start:
            break
        order.append(cur)
        if len(order) == len(nodes):
            break
    return order if len(order) == len(nodes) else nodes


def build_ligand(label: str, atoms: list[Atom], th: Thresholds) -> Ligand:
    for i, a in enumerate(atoms):
        a.idx = i
    g = perceive_bonds(atoms)
    heavy_g = g.subgraph([a.idx for a in atoms if not a.is_h])
    rings = []
    has_types = all(a.ad_type for a in atoms)
    try:
        cycles = nx.minimum_cycle_basis(heavy_g)
    except Exception:
        cycles = []
    for cyc in cycles:
        order = _ordered_ring(cyc, g)
        rings.append(_ring_aromatic(atoms, order, g, th, has_types))
    return Ligand(label, atoms, g, rings, any(a.is_h for a in atoms), has_types)


@dataclass
class Receptor:
    atoms: list[Atom]
    xyz: np.ndarray
    tree: cKDTree


def make_receptor(atoms: list[Atom]) -> Receptor:
    for i, a in enumerate(atoms):
        a.idx = i
    xyz = np.array([a.xyz for a in atoms]) if atoms else np.zeros((0, 3))
    return Receptor(atoms, xyz, cKDTree(xyz) if len(xyz) else cKDTree(np.zeros((1, 3))))


@dataclass
class Pose:
    pose_id: str
    ligands: dict[str, Ligand]
    source: str
    model: int


def parse_ligand_spec(spec: str) -> tuple[str, str | None, int | None]:
    """'AFB' -> ('AFB', None, None); 'AFB:L' -> ('AFB', 'L', None); 'AFB:L:1' -> ('AFB', 'L', 1)."""
    parts = [p.strip() for p in spec.split(":")]
    res = parts[0]
    chain = parts[1] if len(parts) > 1 and parts[1] else None
    resseq = None
    if len(parts) > 2 and parts[2]:
        try:
            resseq = int(parts[2])
        except ValueError:
            raise ValueError(f"ligand spec {spec!r}: residue number must be an integer")
    if not res or len(parts) > 3:
        raise ValueError(f"ligand spec {spec!r} must look like RES, RES:CHAIN or RES:CHAIN:RESNUM")
    return res, chain, resseq


def _instance_labels(instances: list[tuple]) -> dict[tuple, str]:
    """instances: [(resname, chain, resseq, icode)]. A residue name used once keeps its plain name; a name used by
    several selected instances (identical ligands) is disambiguated as RES_<chain><resseq>."""
    count: dict[str, int] = {}
    for r, *_ in instances:
        count[r] = count.get(r, 0) + 1
    out = {}
    for key in instances:
        r, ch, rs, ic = key
        out[key] = r if count[r] == 1 else f"{r}_{ch.strip() or '-'}{rs}{ic.strip()}"
    return out


def load_poses(paths, ligand_specs, th: Thresholds, keep_waters: bool = False):
    """Load complex files and split them into one receptor and a list of poses.

    The receptor is taken from the FIRST model of the FIRST file and assumed rigid; ligands are read from every
    model of every file. A ligand is a residue instance matched by ``RES``, ``RES:CHAIN`` or ``RES:CHAIN:RESNUM``;
    when a spec matches several residues (for example two copies of the same compound) each residue becomes its own
    ligand, labelled ``RES_<chain><resnum>``. A residue name that selects a single residue keeps the plain name.
    """
    if isinstance(paths, (str, Path)):
        paths = [paths]
    specs = [parse_ligand_spec(s) for s in ligand_specs]
    if not specs:
        raise ValueError("at least one ligand residue name is required (e.g. --ligand AFB BAP BPA)")

    def matches(a: Atom):
        return any(a.resname == r and (c is None or a.chain == c) and (n is None or a.resseq == n) for r, c, n in specs)

    receptor, poses = None, []
    for p in map(Path, paths):
        models = parse_atoms(p)
        if not models:
            raise ValueError(f"{p.name}: no ATOM/HETATM records found")
        for mnum, atoms in models.items():
            inst: dict[tuple, list[Atom]] = {}
            rec_atoms: list[Atom] = []
            for a in atoms:
                if matches(a):
                    inst.setdefault((a.resname, a.chain, a.resseq, a.icode), []).append(a)
                elif a.resname in WATER and not keep_waters:
                    continue
                else:
                    rec_atoms.append(a)
            for r, c, n in specs:
                if not any(k[0] == r and (c is None or k[1] == c) and (n is None or k[2] == n) for k in inst):
                    raise ValueError(f"{p.name} model {mnum}: ligand {r}" + (f":{c}" if c else "") + (f":{n}" if n is not None else "")
                                     + f" not found (residue names present as HETATM: "
                                       f"{sorted({a.resname for a in atoms if a.record == 'HETATM'})})")
            if receptor is None:
                if not rec_atoms:
                    raise ValueError(f"{p.name}: no receptor atoms left after removing the ligand(s)")
                receptor = make_receptor(rec_atoms)
            order = sorted(inst, key=lambda k: min(a.serial for a in inst[k]))
            labels = _instance_labels(order)
            ligs = {labels[k]: build_ligand(labels[k], inst[k], th) for k in order}
            poses.append(Pose(f"{p.stem}#{mnum}", ligs, str(p), mnum))
    return receptor, poses
