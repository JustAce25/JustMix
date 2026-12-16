# Design notes

## Why JustMix?
Docking studies of **mixtures** ask a question that single-ligand interaction profilers are not built for:
*what happens to a ligand's contacts when other ligands are present, and do the ligands touch each other?*
JustMix is designed around that question.

| Goal | What JustMix does |
|---|---|
| Several ligands in one complex | All ligands of a pose are analysed together; ligand–ligand contacts are first-class rows (`kind = ligand-ligand`) |
| Identical compounds (e.g. two copies of one ligand) | Each residue is its own ligand (`RES_<chain><resnum>`); specs `RES`, `RES:CHAIN`, `RES:CHAIN:RESNUM` |
| Stochastic docking gives many poses | Occupancy = fraction of poses showing each contact; `justmix compare` reports lost/gained residues and retention versus single docking |
| Files without bond orders (PDB exports, Vina poses) | Ring aromaticity comes from AutoDock atom types when present (PDBQT), otherwise from planarity + bond lengths; the source is recorded per ring and flagged in QC |
| Hydrogens are often missing | Donor handling is explicit (`--ligand-donors explicit/assume/auto`); heavy-atom-only H-bond calls are labelled `heavy_atom_only`; one physical H-bond is never counted twice |
| Heme / metal proteins | Metal coordination plus a *metal proximity* table: ligand atoms within 6 Å of any metal, with height above the heme plane |
| Trust | Every reported distance is recomputed from the coordinates, clashes and unperceived aromatic rings raise warnings, thresholds and input hashes go to `run.json` |
| No uncalibrated energetics | JustMix reports geometry only; it does not estimate binding free energies |

## Scope
PDB and PDBQT input, one rigid receptor (taken from the first model), ligands identified by residue (name, chain, number).

## Known limitations
- Not yet benchmarked on real structures (see VALIDATION.md).
- Water-mediated contacts are not evaluated (waters are dropped).
- Protein charges: Lys, Arg (cations) and Asp, Glu (anions); His protonation is not handled.
- Ligand charge groups: carboxylate-like and ammonium-like only, and only when hydrogens or AutoDock types are present.
- Halogen bonds check the C–X···A donor angle but not the acceptor angle.
- Nitrogen acceptors in plain PDB ligands are guessed from connectivity (no bond orders).
- The 2-D diagram is a projection of a 3-D arrangement; stacked ligands can overlap (use `--view`, or the PyMOL script).
- The PyMOL script is generated text and has not been run against every PyMOL version.
