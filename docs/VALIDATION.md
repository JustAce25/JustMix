# Validation status and protocol

**Status (1.1.0): unit-tested on synthetic geometries only (31 tests). The validation notebook below exists and has been
exercised on synthetic complexes, but it has not yet been run on the real benchmark. Do not describe JustMix as validated
until that run is done and reported.**

## 1. Unit tests (done)
`pytest` — parsing, ring perception (AutoDock type vs geometry vs non-planar), each interaction class with
distance/angle/offset gates, single-count of one physical H-bond, ligand–ligand contacts, identical-ligand instances,
metal and heme-plane geometry, occupancy, single-vs-mixture comparison, threshold overrides, CLI end to end, and the
distance self-check (including that it catches a tampered value).

## 2. Docking-based validation on crystal complexes (notebook provided, run it)
`notebooks/justmix_validation_codocking.ipynb` docks the ten two-ligand complexes of the Moldina benchmark (Halfar et al.,
J Cheminform 17:61, 2025) with Vina, many seeds each, and measures how much of the crystal contact pattern JustMix recovers
from each docked pose. It includes displaced and rotated decoys as negative controls and evaluates acceptance criteria that are
fixed in the notebook **before** any result is seen. Report the generated `validation_report.md` with its caveats.

## 3. Agreement with PLIP (to do; optional phase V3b of the notebook)
Run PLIP and JustMix (`--profile plip`) on the same crystal complexes, compare (residue, class) pairs per interaction class,
inspect every disagreement and classify it as a threshold/typing difference, a JustMix bug, or a PLIP rule.

## 4. Experimentally annotated complexes (to do)
Compare against interactions curated by hand or from a trusted annotated set; none is used so far.

## Reporting
Cite PLIP for the detection rules and state the JustMix version, profile and any `--set` overrides (all in `run.json`).
