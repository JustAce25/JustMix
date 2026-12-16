# JustMix

Interaction analysis and figures for **docking of mixtures**: several ligands in one binding site, many poses from
stochastic docking, and the question *"what changes for ligand A when ligands B and C are present?"*

> **Status: alpha.** Version 1.1.0 is the second feature release (formerly "mixmap"). It is unit-tested on synthetic
> geometries; it has **not yet been validated on real structures or against PLIP** — see
> [docs/VALIDATION.md](docs/VALIDATION.md) and run the validation notebook. JustMix reports geometry only; it does not estimate binding energies.

## What it does
- Detects hydrogen bonds, hydrophobic contacts, π-stacking, π-cation, salt bridges, halogen bonds and metal coordination
  between each ligand and the receptor **and between ligands**; identical compounds are handled as separate ligands.
- Aggregates across poses/seeds: contact **occupancy** (fraction of poses with each contact).
- Compares a single-ligand analysis with a mixture analysis: contacts **retained, lost, gained** per ligand.
- Heme/metal proximity table (distance and height above the heme plane for ligand atoms within 6 Å of a metal).
- Figures: multi-ligand interaction diagram (a projection of the real 3-D arrangement), occupancy heat map,
  interactions-per-pose bars. Optional PyMOL script that draws every interaction.
- Built-in QC: every distance recomputed from the coordinates, clash and aromaticity warnings, thresholds and input hashes in `run.json`.

## Install
```bash
git clone https://github.com/JustAce/JustMix && cd JustMix
pip install -e ".[dev]"
pytest -q
```

## Quick start
```bash
python examples/make_synthetic_example.py          # tiny synthetic complex, not a real protein
justmix analyze examples/synthetic_complex.pdb --ligand LGA LGB --out out --pymol --view LGA
```
Several files (one complex per docking seed) or multi-MODEL files are analysed together; the receptor is taken from the
first model and assumed rigid.

```bash
justmix analyze seed*.pdb --ligand AFB BAP BPA --ligand-donors explicit --out mix
justmix analyze single_AFB.pdb --ligand AFB --ligand-donors explicit --out single
justmix compare --single single --mixture mix --out cmp
```
Ligand specs: `RES`, `RES:CHAIN` or `RES:CHAIN:RESNUM`. Two copies of one compound become `RES_<chain><resnum>`.

## Output (`--out DIR`)
| File | Content |
|---|---|
| `interactions.csv` | one row per interaction: pose, kind (protein-ligand / ligand-ligand), ligand, partner, type, atoms, distance, angle, confidence |
| `occupancy.csv`, `contact_occupancy.csv` | occupancy per (ligand, partner, type) and per (ligand, partner) |
| `metal_proximity.csv` | ligand atoms near metals / heme: distance, height above heme plane |
| `ligand_qc.csv`, `run.json` | what was perceived and what was not evaluated; thresholds, versions, input SHA-256, warnings |
| `plots/` | diagram per pose, occupancy heat map, interactions per pose |
| `pymol/` | generated PyMOL script (with `--pymol`) |

## Using it with Vina-derived files
Vina keeps every polar hydrogen on the ligand but drops non-polar ones, so use `--ligand-donors explicit`
(donors = N/O that carry an H). Plain PDB exports have no bond orders: aromatic rings are then perceived from planarity and
bond lengths, or from AutoDock atom types when you pass PDBQT. Check the `ring_sources` column of `ligand_qc.csv`.

## Validation
`notebooks/justmix_validation_codocking.ipynb` docks two-ligand crystal complexes and tests whether JustMix's contact
analysis tracks pose accuracy (with decoys and pre-set pass/fail criteria). Upload the repository zip (or set `JUSTMIX_PATH`) and run it.

## Thresholds
`--profile plip` (default) follows PLIP's default rules; `--profile strict` is stricter. See [docs/THRESHOLDS.md](docs/THRESHOLDS.md);
override with `--set key=value`.

## Limitations
See [docs/DESIGN.md](docs/DESIGN.md): no water bridges, limited charge handling, halogen-bond acceptor angle not checked, 2-D
diagrams can hide stacked ligands, PyMOL script not tested on every version.

## Credits and license
Default thresholds follow the detection rules of **PLIP** (Salentin et al.); please cite PLIP when you use the `plip` profile,
and cite JustMix (`CITATION.cff`). MIT licensed.
