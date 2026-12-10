# pDynamoWrapper examples

The input filenames keep their historical number and add a short underscore-separated description. Run an input from the repository root, for example:

```bash
ooccupy pDynamo --input Examples/pDynamoWrapper/Example_1_load_geometry.input
```

Output directories retain their legacy names (`example1BbyInput`, `example3BbyInput`, and so on) because later examples consume artifacts from those locations.

## Execution order and dependencies

| Input | Purpose | Requires output from |
| --- | --- | --- |
| `Example_1_load_geometry.input` | Load XYZ geometry | `data/` only |
| `Example_1b_load_gromacs.input` | Load GROMACS system | `data/` only |
| `Example_1c_load_amber_prune_fix.input` | Load/prune/fix AMBER system | `data/` only |
| `Example_1d_load_protein.input` | Load protein PDB | `data/` only |
| `Example_1e_load_pkl_prune_fix.input` | Load/prune/fix serialized system | Example 1c (`example1CbyInput/7tim.pkl`) |
| `Example_2_qm_smo.input` | Semiempirical QM setup | `data/` only |
| `Example_2b_qm_orca.input` | ORCA QM setup | `data/` only; ORCA required |
| `Example_2c_qm_pyscf.input` | PySCF QM setup | `data/` only; PySCF required |
| `Example_2d_qmmm_pyscf_gromacs.input` | PySCF QM/MM setup | Example 1b |
| `Example_2qmmm_a_qmmm_orca.input` | ORCA QM/MM setup | Example 1b; ORCA required |
| `Example_2qmmm_b_qmmm_smo.input` | Semiempirical QM/MM setup | Example 1b |
| `Example_2qmmm_c_qmmm_pyscf_amber.input` | PySCF QM/MM setup | Example 1c; PySCF required |
| `Example_3_geometry_optimization_mm.input` | MM geometry optimization | Example 1e |
| `Example_3b_geometry_optimization_qmmm.input` | QM/MM geometry optimization | Example 1e |
| `Example_4_molecular_dynamics_mm.input` | MM molecular dynamics | Example 1e |
| `Example_5_relaxed_scan_1d_distance.input` | 1D relaxed distance scan | Example 3b |
| `Example_5b_relaxed_scan_1d_multiple_distance.input` | 1D multiple-distance scan | Example 3b |
| `Example_6_relaxed_scan_2d_distances.input` | 2D distance scan | Example 3b |
| `Example_6b_relaxed_scan_2d_mixed_distances.input` | 2D mixed-distance scan | Example 3b |
| `Example_6c_relaxed_scan_2d_multiple_distances.input` | 2D multiple-distance scan | Example 3 |
| `Example_7_molecular_dynamics_qmmm.input` | QM/MM molecular dynamics | Example 3b |
| `Example_8_restricted_molecular_dynamics_qmmm.input` | Restricted QM/MM MD | Example 3b |
| `Example_9_energy_refinement_pdynamo.input` | pDynamo energy refinement | Examples 3b and 5b |
| `Example_9b_energy_refinement_mopac.input` | MOPAC energy refinement | Examples 3b and 5b; MOPAC required |
| `Example_10_energy_refinement_qmmm_pdynamo.input` | pDynamo QM/MM refinement | Examples 3b and 5b |
| `Example_10b_energy_refinement_qmmm_orca.input` | ORCA QM/MM refinement | Examples 3b and 5b; ORCA required |
| `Example_11_umbrella_sampling_1d.input` | 1D umbrella sampling | Examples 3b and 5b |
| `Example_12_umbrella_sampling_2d.input` | 2D umbrella sampling | Example 6c |
| `Example_13_nudged_elastic_band.input` | Nudged elastic band | Examples 3b and 5b |
| `Example_14_normal_modes.input` | Normal modes | Examples 3b and 5b |
| `Example_15_energy_refinement_2d.input` | 2D energy refinement | Examples 3b and 6c |
| `Example_16_energy_surface_analysis.input` | 2D energy-surface analysis | Examples 3b and 6c |

Use `--proj_folder Examples/pDynamoWrapper/<legacy-output-directory>` when producing an artifact expected by a later input. The dependency paths inside the inputs are portable through `@OOCCUPY_ROOT@`.
