"""Matplotlib figures: a multi-ligand interaction diagram, an occupancy heat map, and a type summary.

The diagram is a projection of the real 3-D arrangement onto a plane (principal plane of all ligand atoms,
or the ring plane of one chosen ligand), not a re-drawn template, so several ligands appear where they
actually sit relative to each other. Stacked ligands can hide one another in any 2-D projection; use
``--view LIGAND`` to change the plane or the PyMOL script for a 3-D look.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

TYPE_STYLE = {
    "hydrogen_bond": ("#1f77b4", (0, (4, 2)), "Hydrogen bond"),
    "hydrophobic": ("#8c8c8c", (0, (1, 2)), "Hydrophobic"),
    "pi_stacking": ("#2ca02c", "-", "π-stacking"),
    "pi_cation": ("#9467bd", "-", "π-cation"),
    "salt_bridge": ("#d62728", "-", "Salt bridge"),
    "halogen_bond": ("#17becf", (0, (4, 2)), "Halogen bond"),
    "metal_coordination": ("#ff7f0e", "-", "Metal coordination"),
}
ELEMENT_COLOR = {"C": "#555555", "N": "#3050f8", "O": "#e8302a", "S": "#d4a017", "CL": "#1ff01f", "BR": "#a62929",
                 "F": "#90e050", "H": "#bbbbbb"}
LIG_COLORS = ["#222222", "#b35806", "#542788", "#01665e", "#8c510a"]


def _spread(theta: np.ndarray, min_gap: float, iters: int = 400) -> np.ndarray:
    n = len(theta)
    if n < 2:
        return theta
    order = np.argsort(theta)
    t = theta[order].copy()
    min_gap = min(min_gap, 2 * np.pi / n * 0.999)
    for _ in range(iters):
        moved = False
        for i in range(n):
            j = (i + 1) % n
            gap = (t[j] - t[i]) % (2 * np.pi)
            if gap < min_gap:
                push = (min_gap - gap) / 2
                t[i] -= push; t[j] += push
                moved = True
        if not moved:
            break
    out = np.empty(n)
    out[order] = t
    return out


def plot_pose_diagram(pose, receptor, inter_df, out_path, title=None, min_node_gap_deg: float = 14.0, view: str = "all"):
    ligs = pose.ligands
    all_xyz = np.array([L.atoms[i].xyz for L in ligs.values() for i in L.heavy])
    c0 = all_xyz.mean(0)
    basis_xyz = all_xyz
    if view != "all":
        if view not in ligs:
            raise ValueError(f"view {view!r} is not a ligand in this pose ({list(ligs)})")
        basis_xyz = np.array([ligs[view].atoms[i].xyz for i in ligs[view].heavy])
    if len(basis_xyz) >= 3:
        _, _, vt = np.linalg.svd(basis_xyz - basis_xyz.mean(0))
        u, v = vt[0], vt[1]
    else:
        u, v = np.array([1, 0, 0.0]), np.array([0, 1, 0.0])

    def proj(x):
        d = np.asarray(x) - c0
        return np.array([d @ u, d @ v])

    fig, ax = plt.subplots(figsize=(9, 9))
    extent = max(np.linalg.norm([proj(x) for x in all_xyz], axis=1).max(), 3.0)
    for li, (k, L) in enumerate(ligs.items()):
        col = LIG_COLORS[li % len(LIG_COLORS)]
        for a, b in L.graph.edges:
            if L.atoms[a].is_h or L.atoms[b].is_h:
                continue
            p, q = proj(L.atoms[a].xyz), proj(L.atoms[b].xyz)
            ax.plot([p[0], q[0]], [p[1], q[1]], color=col, lw=2.2, zorder=3, solid_capstyle="round")
        for i in L.heavy:
            ax.scatter(*proj(L.atoms[i].xyz), s=46, color=ELEMENT_COLOR.get(L.atoms[i].element, "#888"),
                       edgecolor=col, lw=1.2, zorder=4)
        pts = np.array([proj(L.atoms[i].xyz) for i in L.heavy])
        up = (li % 2 == 0)       # alternate label above / below so stacked ligands do not hide each other's name
        lab = np.array([pts[:, 0].mean(), (pts[:, 1].max() + 1.0) if up else (pts[:, 1].min() - 1.0)])
        ax.annotate(k, lab, fontsize=11, fontweight="bold", color=col, ha="center", va="center", zorder=6,
                    bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=col, alpha=0.9))
    pl = inter_df[~inter_df["partner_is_ligand"].astype(bool)] if len(inter_df) else inter_df
    partners = list(dict.fromkeys(pl["partner"])) if len(pl) else []
    chains = {p.split(":")[0] for p in partners}
    R = extent + 3.6
    nodes = {}
    if partners:
        ang = []
        for p in partners:
            pts = [np.mean([receptor.atoms[i].xyz for i in r.p_atoms], axis=0) for r in pl[pl.partner == p].itertuples()]
            pp = proj(np.mean(pts, axis=0))
            ang.append(np.arctan2(pp[1], pp[0]) if np.linalg.norm(pp) > 1e-6 else 0.0)
        ang = _spread(np.array(ang) % (2 * np.pi), np.radians(min_node_gap_deg))
        for p, th in zip(partners, ang):
            nodes[p] = R * np.array([np.cos(th), np.sin(th)])
    for r in (inter_df.itertuples() if len(inter_df) else []):
        col, ls, _ = TYPE_STYLE.get(r.type, ("#000", "-", r.type))
        src = proj(np.mean([ligs[r.ligand].atoms[i].xyz for i in r.l_atoms], axis=0))
        if r.partner_is_ligand:
            dst = proj(np.mean([ligs[r.partner].atoms[i].xyz for i in r.p_atoms], axis=0))
            ax.plot([src[0], dst[0]], [src[1], dst[1]], color=col, ls=ls, lw=2.6, zorder=5, alpha=0.95)
            ax.text(*((src + dst) / 2), f"{r.distance:.1f}", fontsize=7, color=col, ha="center", va="bottom", zorder=6)
        else:
            dst = nodes[r.partner]
            ax.plot([src[0], dst[0]], [src[1], dst[1]], color=col, ls=ls, lw=1.4, zorder=2, alpha=0.9)
    for p, xy in nodes.items():
        types = sorted(set(pl[pl.partner == p]["type"]))
        face = TYPE_STYLE.get(types[0], ("#ccc",))[0]
        lab = p if len(chains) > 1 else p.split(":", 1)[1]
        ax.scatter(*xy, s=900, color="white", edgecolor=face, lw=2.4, zorder=7)
        ax.text(*xy, lab, fontsize=7.5, ha="center", va="center", zorder=8)
    present = sorted(set(inter_df["type"])) if len(inter_df) else []
    handles = [plt.Line2D([0], [0], color=TYPE_STYLE[t][0], ls=TYPE_STYLE[t][1], lw=2.2, label=TYPE_STYLE[t][2])
               for t in present if t in TYPE_STYLE]
    if handles:
        ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.0, 1.0), frameon=False, fontsize=9)
    lim = R + 3.0
    ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_aspect("equal"); ax.axis("off")
    ax.set_title(title or pose.pose_id, fontsize=12)
    fig.text(0.01, 0.01, "Projection of the 3-D pose onto a plane (ligands' principal plane unless --view is set); "
             "line style = interaction type; ligand–ligand contacts are drawn between ligands with distance (Å).",
             fontsize=6.5, color="#555")
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return str(out_path)


def plot_occupancy_heatmap(res_occ, out_path, top_n: int = 30, title: str = "Contact occupancy"):
    d = res_occ[~res_occ["partner_is_ligand"].astype(bool)] if len(res_occ) else res_occ
    if d.empty:
        return None
    piv = d.pivot_table(index="partner", columns="ligand", values="occupancy", fill_value=0.0)
    piv = piv.loc[piv.max(axis=1).sort_values(ascending=False).head(top_n).index]
    piv = piv.sort_index(key=lambda s: [int("".join(ch for ch in x.split(":")[1] if ch.isdigit()) or 0) for x in s])
    fig, ax = plt.subplots(figsize=(1.6 + 1.3 * piv.shape[1], 0.32 * len(piv) + 1.6))
    im = ax.imshow(piv.values, aspect="auto", cmap="viridis", vmin=0, vmax=1)
    ax.set_xticks(range(piv.shape[1])); ax.set_xticklabels(piv.columns)
    ax.set_yticks(range(len(piv))); ax.set_yticklabels(piv.index, fontsize=8)
    for i in range(piv.shape[0]):
        for j in range(piv.shape[1]):
            val = piv.values[i, j]
            if val > 0:
                ax.text(j, i, f"{val:.2f}", ha="center", va="center", fontsize=7, color="white" if val < 0.6 else "black")
    fig.colorbar(im, ax=ax, label="fraction of poses with contact")
    ax.set_title(title, fontsize=11)
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return str(out_path)


def plot_type_counts(df, total_poses, out_path, title: str = "Interactions per pose"):
    if df.empty or total_poses == 0:
        return None
    g = df.groupby(["ligand", "type"]).size().unstack(fill_value=0) / total_poses
    fig, ax = plt.subplots(figsize=(1.5 + 1.2 * len(g), 4))
    bottom = np.zeros(len(g))
    for t in g.columns:
        ax.bar(g.index, g[t].values, bottom=bottom, color=TYPE_STYLE.get(t, ("#999",))[0],
               label=TYPE_STYLE.get(t, (None, None, t))[2])
        bottom += g[t].values
    ax.set_ylabel("mean interactions per pose"); ax.set_title(title, fontsize=11)
    ax.legend(frameon=False, fontsize=8, bbox_to_anchor=(1.0, 1.0), loc="upper left")
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return str(out_path)
