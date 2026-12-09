# FE101 power stress test

This is a thermo-mechanical parametric stress test at fixed 3500 h irradiation state. Scaling q''' while holding FIMA fixed does not represent a physically self-consistent reactor operating history.

The existing verified Phase-2 mesh, materials, boundary conditions, native bindings and solver settings are reused. Each solve evaluates only t = 12,600,000 s (3500 h), from the standard initial fields. No irradiation trajectory is solved. The original FIMA history is read directly; local copies change only deposited_power_W. The source is never written and OpenMC is never run.

Locations below use the Z3ST local axial origin; add 0.102 m for the original OpenMC axial coordinate. Mean q is volume weighted; surface temperatures, gaps and cladding displacement means are axial trapezoidal averages. Stresses use the verified DG0 sampling.

| sP | Fuel power W | q min / mean / max MW/m³ | Tmax K / °C | Tmax (r,z) m | Surface T min / mean / max K |
|---:|---:|---|---|---|---|
| 1 | 5265.814464 | 9.219739 / 14.694769 / 21.928562 | 483.866300 / 210.716300 | (4.14e-20, 0.189653333) | 367.272283 / 393.954060 / 415.633394 |
| 1.5 | 7898.721696 | 13.829608 / 22.042153 / 32.892843 | 558.115838 / 284.965838 | (4.14e-20, 0.189653333) | 391.923160 / 428.550416 / 458.263628 |
| 2 | 10531.628928 | 18.439478 / 29.389538 / 43.857124 | 624.929041 / 351.779041 | (4.14e-20, 0.189653333) | 412.876948 / 458.022500 / 494.599276 |
| 3 | 15797.443392 | 27.659217 / 44.084306 / 65.785687 | 742.393553 / 469.243553 | (4.14e-20, 0.189653333) | 446.856929 / 505.936845 / 553.709182 |

| sP | Gap min / mean / max µm | Minimum-gap z m | Fuel ur max µm | Clad inner ur mean µm | Fuel / clad VM max MPa | Contact |
|---:|---|---:|---:|---:|---|---|
| 1 | 109.911505 / 114.003470 / 119.170717 | 0.189653333 | 23.119174 | 3.009252 | 26.054177 / 0.554488 | open |
| 1.5 | 102.575116 / 108.004851 / 114.906777 | 0.189653333 | 30.512793 | 3.055707 | 40.433596 / 0.832004 | open |
| 2 | 96.094391 / 102.696952 / 111.137245 | 0.189653333 | 37.050762 | 3.102151 | 54.327240 / 1.109611 | open |
| 3 | 84.984122 / 93.574887 / 104.663068 | 0.189653333 | 48.275576 | 3.195040 | 81.020181 / 1.664942 | open |

Contact is checked independently as local reconstructed gap ≤ 0 and as model contact pressure > 0. The existing solver uses a whole-interface mean gap for contact traction; local closure is diagnostic, not a resolved local contact solution. Contact conductance coupling remains disabled as in Phase-2.

Verification evidence:

- sP=1: FIMA bitwise unchanged=True; evaluated swelling tensor bitwise unchanged=True; q scaling relative error=0.000e+00; integrated deposited-power scaling relative error=9.770e-15; checks pass=True.
- sP=1.5: FIMA bitwise unchanged=True; evaluated swelling tensor bitwise unchanged=True; q scaling relative error=2.265e-16; integrated deposited-power scaling relative error=6.661e-16; checks pass=True.
- sP=2: FIMA bitwise unchanged=True; evaluated swelling tensor bitwise unchanged=True; q scaling relative error=0.000e+00; integrated deposited-power scaling relative error=9.770e-15; checks pass=True.
- sP=3: FIMA bitwise unchanged=True; evaluated swelling tensor bitwise unchanged=True; q scaling relative error=2.265e-16; integrated deposited-power scaling relative error=6.661e-16; checks pass=True.

Baseline replay compares complete saved T and u fields, not just extrema: maximum T difference 0.00388426873 K (tolerance 0.01 K), maximum displacement-component difference 9.25238888 nm (tolerance 10 nm). These tolerances accommodate starting the stationary solve directly at the final state with the existing staggered stopping tolerances (T=1e-5, u=1e-4), rather than warm-starting via 21 history steps. Baseline replay pass=True. Reference values are checks only; no output value is a solver input.

All pre-existing protected workspace files unchanged: True. The before/after SHA256 manifests include source data, core implementation, regression cases, prior run outputs and pre-existing working-tree edits. No commit or push was performed. FE-integrated power agrees with the scaled source in every diagnostic, and the full mapped q field agrees with sP times the native field: no downstream renormalization is detected.

The native swelling callable returns FIMA times the identity tensor, independent of temperature and the internal BU accumulator. The diagnostic exports and compares the actual callable tensor. Internal BU can change with power; it is not the source of swelling or a physical operating-history prediction here.

A. Tmax increases from 483.866 to 742.394 K: +258.527 K from 1× to 3×. Successive interval sensitivities are 148.499, 133.626, 117.465 K per unit sP.

B. Minimum gap decreases from 109.912 to 84.984 µm. Successive sensitivities are -14.673, -12.961, -11.110 µm per unit sP.

C–D. No contact occurs through sP=3. No bracket search is performed; onset is not established and is not extrapolated.

E. Cladding remains weakly stressed relative to fuel: maximum cladding stress is approximately 2.1% of maximum fuel stress across these factors. At 3×, fuel/cladding maxima are 81.020/1.665 MPa.

F. Nonlinearity is evident before contact: Tmax and gap-change slopes decrease with increasing power. Temperature-dependent fuel conductivity and displacement-dependent gas-gap conductance are retained. The end-to-end Tmax secant is about 129.3 K per unit sP, but a single linear slope misses the declining sensitivity. These results quantify geometric gap margin, not a material failure limit or licensed safety margin.
