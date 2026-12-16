"""Command line interface: ``justmix analyze`` and ``justmix compare`` (the JustMix command line)."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

from . import __version__
from .analysis import compare_conditions, occupancy, residue_occupancy
from .config import PROFILES, get_profile
from .export import provenance, write_pymol
from .interactions import analyze_poses
from .structure import load_poses


def _parse_sets(items):
    out = {}
    for s in items or []:
        if "=" not in s:
            raise SystemExit(f"--set expects key=value, got {s!r}")
        k, v = s.split("=", 1)
        try:
            out[k.strip()] = float(v)
        except ValueError:
            out[k.strip()] = v.strip()
    return out


def cmd_analyze(a) -> int:
    th = get_profile(a.profile, _parse_sets(a.set), a.thresholds)
    receptor, poses = load_poses(a.inputs, a.ligand, th)
    df, mdf, qcs = analyze_poses(receptor, poses, th, a.ligand_donors)
    out = Path(a.out)
    (out / "plots").mkdir(parents=True, exist_ok=True)
    n = len(poses)

    df.drop(columns=["l_atoms", "p_atoms"]).to_csv(out / "interactions.csv", index=False)
    mdf.to_csv(out / "metal_proximity.csv", index=False)
    occ, rocc = occupancy(df, n), residue_occupancy(df, n)
    occ.to_csv(out / "occupancy.csv", index=False)
    rocc.to_csv(out / "contact_occupancy.csv", index=False)
    if len(df):
        (df.groupby(["pose", "ligand", "kind", "type"]).size().rename("count").reset_index()
           .to_csv(out / "summary_per_pose.csv", index=False))
    qc_rows = [{"pose": q["pose"], "ligand": k, **{kk: (";".join(map(str, vv)) if isinstance(vv, list) else vv)
                for kk, vv in info.items()}} for q in qcs for k, info in q["ligands"].items()]
    pd.DataFrame(qc_rows).to_csv(out / "ligand_qc.csv", index=False)
    warn = [f"{q['pose']}: {w}" for q in qcs for w in q["warnings"]]
    prov = provenance(a.inputs, a.ligand, th, n, argv=sys.argv, extra={
        "ligand_donors": a.ligand_donors,
        "qc": {"distances_checked": sum(q["distances_checked"] for q in qcs),
               "distances_mismatch": sum(q["distances_mismatch"] for q in qcs), "warnings": warn}})
    (out / "run.json").write_text(json.dumps(prov, indent=2))

    if not a.no_plots:
        from .plots import plot_occupancy_heatmap, plot_pose_diagram, plot_type_counts
        for p in poses[: a.diagram_poses]:
            sub = df[df.pose == p.pose_id]
            safe = p.pose_id.replace("#", "_model").replace("/", "_")
            plot_pose_diagram(p, receptor, sub, out / "plots" / f"{safe}_diagram.png", title=p.pose_id, view=a.view)
            if a.pymol:
                (out / "pymol").mkdir(exist_ok=True)
                write_pymol(out / "pymol" / f"{safe}.pml", p.source, p, receptor, sub)
        plot_occupancy_heatmap(rocc, out / "plots" / "contact_occupancy.png", title=f"Contact occupancy over {n} pose(s)")
        plot_type_counts(df, n, out / "plots" / "interactions_per_pose.png")

    ligs = sorted({k for p in poses for k in p.ligands})
    print(f"justmix {__version__}  profile={th.profile}  poses={n}  ligands={ligs}  -> {out}")
    if len(df):
        print((df.groupby(["ligand", "type"]).size().unstack(fill_value=0) / n).round(2).to_string())
    else:
        print("no interactions detected")
    print(f"distance self-check: {prov['qc']['distances_checked']} checked, {prov['qc']['distances_mismatch']} mismatched")
    for w in warn[:20]:
        print("WARNING:", w)
    if len(warn) > 20:
        print(f"... {len(warn) - 20} more warnings in run.json")
    return 2 if (a.fail_on_warning and warn) else 0


def cmd_compare(a) -> int:
    def load(d):
        d = Path(d)
        run = json.loads((d / "run.json").read_text())
        df = pd.read_csv(d / "interactions.csv")
        df["partner_is_ligand"] = df["partner_is_ligand"].astype(bool)
        return df, run["n_poses"]
    s_df, s_n = load(a.single)
    m_df, m_n = load(a.mixture)
    res = compare_conditions(s_df, s_n, m_df, m_n, a.min_occupancy)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    res["retention"].to_csv(out / "retention.csv", index=False)
    res["delta"].to_csv(out / "occupancy_delta.csv", index=False)
    print(res["retention"].to_string(index=False))
    return 0


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="justmix", description="Multi-ligand protein–ligand interaction analysis.")
    p.add_argument("--version", action="version", version=f"justmix {__version__}")
    sub = p.add_subparsers(dest="cmd", required=True)
    an = sub.add_parser("analyze", help="detect interactions in complex PDB/PDBQT files (all models of all files)")
    an.add_argument("inputs", nargs="+")
    an.add_argument("--ligand", nargs="+", required=True, metavar="RES[:CHAIN]", help="ligand residue(s): RES, RES:CHAIN or RES:CHAIN:RESNUM, e.g. AFB BAP BPA; a spec matching several residues gives one ligand per residue")
    an.add_argument("--ligand-donors", choices=["auto", "explicit", "assume"], default="auto",
                    help="how ligand H-bond donors are found: 'explicit' = only N/O carrying an H in the file (use for "
                         "Vina-derived files, which keep all polar H); 'assume' = every N/O; 'auto' (default) = explicit "
                         "if any H is present")
    an.add_argument("--profile", choices=sorted(PROFILES), default="plip")
    an.add_argument("--set", nargs="*", metavar="KEY=VALUE", help="override thresholds, e.g. hbond_dist_max=3.5")
    an.add_argument("--thresholds", help="JSON file with threshold overrides")
    an.add_argument("--out", default="justmix_out")
    an.add_argument("--diagram-poses", type=int, default=1, help="draw diagrams for the first N poses")
    an.add_argument("--view", default="all", metavar="LIGAND",
                    help="drawing plane: 'all' ligands (default) or one ligand label, to look down its ring plane")
    an.add_argument("--no-plots", action="store_true")
    an.add_argument("--pymol", action="store_true", help="also write PyMOL scripts for the diagrammed poses")
    an.add_argument("--fail-on-warning", action="store_true")
    an.set_defaults(fn=cmd_analyze)
    cp = sub.add_parser("compare", help="compare a single-ligand analysis with a mixture analysis")
    cp.add_argument("--single", required=True)
    cp.add_argument("--mixture", required=True)
    cp.add_argument("--out", default="justmix_compare")
    cp.add_argument("--min-occupancy", type=float, default=0.5)
    cp.set_defaults(fn=cmd_compare)
    a = p.parse_args(argv)
    return a.fn(a)


if __name__ == "__main__":
    raise SystemExit(main())
