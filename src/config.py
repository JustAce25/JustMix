"""Detection thresholds.

Every distance/angle used anywhere in JustMix lives in :class:`Thresholds`, is written into
``run.json`` next to the results, and can be overridden (``--set hbond_dist_max=3.5`` or a JSON file).

The ``plip`` profile follows the default values of the PLIP detection rules as reproduced in the
stcrpy documentation of PLIP's ``config.py`` (hydrophobic 4.0 A, H-bond D...A 4.1 A with donor angle
>= 100 deg, pi-stacking 5.5 A / 30 deg / 2.0 A offset, pi-cation 6.0 A, salt bridge 5.5 A, halogen bond
4.0 A, metal 3.0 A). Always compare with the ``config.py`` of the PLIP release you use before claiming
equivalence. The ``strict`` profile is stricter and is JustMix's own choice, not taken from a paper.
Values marked "JustMix" below are JustMix's own additions.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, asdict, replace, fields
from pathlib import Path


@dataclass(frozen=True)
class Thresholds:
    profile: str = "plip"
    min_dist: float = 0.5               # minimum distance for any interaction (A)
    hydrophobic_dist_max: float = 4.0   # C...C, both non-polar carbons
    hbond_dist_max: float = 4.1         # donor...acceptor heavy-atom distance
    hbond_don_angle_min: float = 100.0  # angle D-H...A at H, used when the H is present
    pistack_dist_max: float = 5.5       # ring centroid distance
    pistack_ang_dev: float = 30.0       # allowed deviation from parallel / perpendicular
    pistack_offset_max: float = 2.0     # lateral offset of parallel rings
    pication_dist_max: float = 6.0      # cation...ring centroid
    pication_offset_max: float = 2.0    # JustMix: lateral offset of the cation from the ring axis
    saltbridge_dist_max: float = 5.5    # charge centre to charge centre
    halogen_dist_max: float = 4.0       # X...acceptor
    halogen_don_angle: float = 165.0    # optimal C-X...A angle
    halogen_angle_dev: float = 30.0     # allowed deviation
    metal_dist_max: float = 3.0         # metal...N/O/S
    aromatic_planarity_rms: float = 0.15  # JustMix: ring planarity (A) for geometric aromaticity
    clash_dist: float = 2.0             # JustMix: heavy-atom distance flagged as a clash in QC
    metal_proximity_max: float = 6.0    # JustMix: report ligand atoms within this distance of a metal

    def to_dict(self) -> dict:
        return asdict(self)


PROFILES = {
    "plip": Thresholds(),
    "strict": Thresholds(profile="strict", hydrophobic_dist_max=3.8, hbond_dist_max=3.5,
                         hbond_don_angle_min=120.0, pistack_dist_max=5.0, pistack_ang_dev=20.0,
                         pication_dist_max=5.0, saltbridge_dist_max=4.5),
}


def get_profile(name: str = "plip", overrides: dict | None = None, json_file: str | Path | None = None) -> Thresholds:
    if name not in PROFILES:
        raise ValueError(f"unknown profile {name!r}; choose from {sorted(PROFILES)}")
    th = PROFILES[name]
    valid = {f.name for f in fields(Thresholds)}
    merged = {}
    if json_file:
        merged.update(json.loads(Path(json_file).read_text()))
    if overrides:
        merged.update(overrides)
    bad = set(merged) - valid
    if bad:
        raise ValueError(f"unknown threshold(s): {sorted(bad)}; valid: {sorted(valid)}")
    for k, v in merged.items():
        if k != "profile" and not isinstance(v, (int, float)):
            raise ValueError(f"threshold {k} must be numeric, got {v!r}")
    if merged:
        th = replace(th, **{k: (str(v) if k == "profile" else float(v)) for k, v in merged.items()})
        if "profile" not in merged:
            th = replace(th, profile=f"{name}+custom")
    return th
