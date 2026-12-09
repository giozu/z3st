# FE101 fixed-state power stress test

This is a thermo-mechanical parametric stress test at fixed 3500 h irradiation state. Scaling q''' while holding FIMA fixed does not represent a physically self-consistent reactor operating history.

Run from the repository's `z3st` Conda environment:

```bash
python z3st/triga/verification/coupling/fe101_power_stress_test/run_power_stress_test.py
```

The runner reads the existing verified `fe101_native_power/runs/full_native` configuration and native CSV. It uses the committed OpenMC native transfer path without reimplementing transfer or invoking OpenMC. All four stationary solves evaluate the final 3500 h state directly. Only the local power CSV's `deposited_power_W` column is multiplied by 1, 1.5, 2 or 3; native FIMA reads the original source unchanged. Mesh, material cards, physics and solver settings come from the verified case. No input or output in another case is written.

`POWER_STRESS_TEST_REPORT.md` contains all requested quantities, replay tolerances, invariance checks and engineering interpretation. `power_stress_test_results.json` retains unrounded diagnostics and verification results. Local `runs/sP_*` directories contain configuration, scaled CSV, solver logs, VTU output, temperature/displacement/FIMA arrays, mapped power and evaluated swelling tensors. The generated cache is also case local.

The runner refuses to overwrite an existing experiment or run directory. Archive the existing generated results, runs and manifests before rerunning. Failed runs retain logs and any partial outputs, and do not prevent the remaining requested factors from being attempted. A successful open/closed pair triggers bisection until the bracket width is ≤0.1; a failed midpoint stops the search and preserves the unresolved bracket. No search occurs when all requested factors remain open.

Contact status checks both local reconstructed gap closure and the existing model's whole-interface mean-gap pressure. These criteria are recorded separately in JSON. The existing mean-gap contact model cannot resolve local contact pressure. Gap-conductance contact coupling remains disabled, as in the verified configuration.

Baseline replay tolerances are 0.01 K for the entire temperature field and 10 nm for displacement components, accounting for the existing staggered stopping tolerances when solving the final state directly instead of replaying 21 warm-started steps. No material failure threshold is supplied or inferred. SHA256 before/after manifests verify preservation of pre-existing files outside this case. Nothing is committed or pushed.
