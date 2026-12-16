# Changelog

## 1.1.0
- **Renamed from "mixmap" to JustMix.** Python package `justmix`, command `justmix`, output key `justmix_version`.
- **Identical ligands are now separate ligands.** Previously every atom of a residue name was merged into one ligand, so
  two copies of the same compound (e.g. two ZEA) became a single odd molecule. Now each residue is its own ligand and a
  spec may be `RES`, `RES:CHAIN` or `RES:CHAIN:RESNUM`. A residue name that selects one residue keeps its plain label;
  several copies are labelled `RES_<chain><resnum>`. (Labels no longer carry the chain when a `RES:CHAIN` spec selects
  one residue — files analysed with 0.1.0 and `RES:CHAIN` specs get the plain label now.)
- Validation notebook added (`notebooks/justmix_validation_codocking.ipynb`): docks two-ligand crystal complexes
  with Vina and tests whether JustMix's contact analysis tracks pose accuracy, with decoys and pre-set pass/fail criteria.
- 31 unit tests. Still **alpha**: not yet benchmarked against PLIP or run on real structures (docs/VALIDATION.md).

## 0.1.0 (as "mixmap")
- First version: PDB/PDBQT parsing; protein–ligand and ligand–ligand interaction detection (hydrogen bonds, hydrophobic,
  π-stacking, π-cation, salt bridges, halogen bonds, metal coordination); metal/heme proximity table; occupancy across
  poses; single-vs-mixture comparison; multi-ligand 2-D diagram; occupancy heat map; PyMOL scripts; built-in QC and a
  provenance file.
