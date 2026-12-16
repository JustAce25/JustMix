# Detection thresholds

Generated from `justmix.config`. Every run writes the thresholds it used into `run.json`.

`plip` follows the PLIP default values as reproduced in the stcrpy documentation of PLIP's `config.py`; **check them against the `config.py` of the PLIP release you compare with**. `strict` is JustMix's own, stricter choice (not from a paper).

| Parameter | `plip` | `strict` | Origin |
|---|---|---|---|
| `min_dist` | 0.5 | 0.5 | JustMix |
| `hydrophobic_dist_max` | 4.0 | 3.8 | PLIP default |
| `hbond_dist_max` | 4.1 | 3.5 | PLIP default |
| `hbond_don_angle_min` | 100.0 | 120.0 | PLIP default |
| `pistack_dist_max` | 5.5 | 5.0 | PLIP default |
| `pistack_ang_dev` | 30.0 | 20.0 | PLIP default |
| `pistack_offset_max` | 2.0 | 2.0 | PLIP default |
| `pication_dist_max` | 6.0 | 5.0 | PLIP default |
| `pication_offset_max` | 2.0 | 2.0 | JustMix (own addition) |
| `saltbridge_dist_max` | 5.5 | 4.5 | PLIP default |
| `halogen_dist_max` | 4.0 | 4.0 | PLIP default |
| `halogen_don_angle` | 165.0 | 165.0 | PLIP default |
| `halogen_angle_dev` | 30.0 | 30.0 | PLIP default |
| `metal_dist_max` | 3.0 | 3.0 | PLIP default |
| `aromatic_planarity_rms` | 0.15 | 0.15 | JustMix (own addition) |
| `clash_dist` | 2.0 | 2.0 | JustMix (QC only) |
| `metal_proximity_max` | 6.0 | 6.0 | JustMix (reporting only) |

Override at run time: `--set hbond_dist_max=3.5`, or `--thresholds my.json`.
