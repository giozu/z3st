# 2013 TRIGA Mark II position screening

The screening identifies which 2013 core positions maximize different instantaneous ageing drivers. It does not identify the real most-aged fuel element because the pre-2013 irradiation state and subsequent movement history are not yet available.

## Model and provenance

The full-core thesis notebook `triga_2013_2026_FULLCORE_CLEAN.ipynb` places 50 FE101 and 30 FE103 pins in rings B–F, using shared fuel universes by family and unique parent pin IDs `100*(i+3)+j`. Here `i` indexes A–F and `j` increases counterclockwise from the positive x axis. The repository's documented 2013 mapping gives the physical slot number as `((i-j) % ring_size)+1`. The serials come from the external `FE_2013_2026_BU_with_physical_ID.csv` by physical slot. For example, B1 is FE103 serial 10901. Legacy depletion material IDs and historical output columns are excluded from the screening. Every fuel slot and family matched between the model and the serial map.

The model uses its documented nominal 250 kW, modelled control-rod settings, temperatures and reference FE101/FE103 material cards. The reference recipes are a modelling condition for the instantaneous position comparison. Actual 2013 isotopics are unknown and could affect the ordering. The existing notebook tallies are a whole-model spectrum, an unmasked Cartesian flux mesh, and system heating. The inspected user-profile statepoints expose those same tally kinds. The mesh integrates over coolant and structure as well as fuel and has no energy filter. It cannot supply material-specific group flux, deposition, fission or fuel peaking.

## Calculation and metric definitions

One static, continuous-energy OpenMC eigenvalue calculation uses the existing 2013 geometry and ENDF/B-VIII.0 library. For scoring, each active fuel region is divided into ten equal-length slices and three equal-area radial bands, giving 30 equal-volume bins per pin and 2,400 bins in total. FE101 bands cover the fuel cylinder. FE103 bands cover the fuel annulus outside the central zirconium. The subdivision preserves the fuel region and reference recipe.

- **Deposited power [W]** uses active-fuel track-length `heating-local`, consistent with the baseline system-heating score. This is the neutron-only local-deposition approximation, including locally assigned secondary photon energy. It does not resolve gamma transport between materials. The source rate in particles/s is 250,000 W divided by system heating in J/source. Fuel power sums to the active-fuel share of system power.
- **Mean q''' [W/m³]** is active-fuel deposited power divided by active-fuel volume. This is the primary thermal-loading criterion for each family.
- **Maximum local q''' [W/m³]** is the largest 3-by-10 bin-average power density. It depends on the scoring resolution.
- **Total fission rate [fissions/s]** is the volume-integrated `fission` score multiplied by the source rate.
- **Mean thermal and fast flux [n/(m²·s)]** are track-length group flux scores scaled by source rate and divided by active-fuel volume, with cm⁻² converted to m⁻². The repository's spectrum defines a 20 MeV top edge and does not define thermal or fast group boundaries. This case uses 0–0.625 eV for thermal and 1–20 MeV for fast, with the intervening band scored separately and excluded from both metrics. The cutoffs are screening assumptions. A future cladding damage assessment would need its own region and response function.
- **Axial peaking** is the maximum cross-section-averaged slice q''' divided by pin mean q'''. **Radial peaking** is the maximum full-length radial-band mean q''' divided by pin mean q'''. Both are dimensionless.
- **Axial imbalance** is (upper-half power minus lower-half power) divided by total pin power. This case resolves axial asymmetry and radial variation. Azimuthal asymmetry requires angular sectors.

The script reports relative standard errors (RSE) of the raw tally means. Absolute rates also share system-normalization uncertainty. A contender is flagged when its gap from the leader is at most twice the sum of their standard errors, using raw-score RSEs. This is a screening rule for overlaps under unknown batch covariance. The script withholds local metrics when any of a position's 30 bins has zero heating or exceeds 5% RSE. Within each family it flags resolved axial peaks, radial peaks and absolute axial imbalances above the third quartile plus 1.5 interquartile ranges. These are descriptive candidates for thermo-mechanical follow-up. Review source convergence and repeat close rankings or outliers with an independent seed before treating them as robust selections.

## Pavia records needed for historical screening

- Dated loading maps and serial-resolved movements, including insertion, removal, storage, replacement and orientation where recorded.
- Pre-2013 serial-resolved burnup or isotopic inventories and uncertainty. If inventories are unavailable, cycle-by-cycle power, dwell times and pre-2013 loading maps are needed to reconstruct them.
- Post-2013 operating power and time records, outages, core configurations, control-rod settings, and irradiation or experiment changes.
- As-built fuel and cladding specifications by serial, inspection records and relevant thermal or coolant conditions for linking calculated exposure to actual ageing.

## Transport status and cost

The pilot configuration is 5,000 particles per batch with 40 batches, 20 inactive (200,000 total histories and 100,000 active). Use the measured pilot precision and source diagnostics to set the production budget.

For scale, the repository's full-geometry FE101 axial run recorded about 18 s wall time on eight OpenMP threads, including about 10 s in simulation for 150,000 histories. Comparable thesis notebook transport logs record roughly 22–33 s wall time for 150,000 histories. Extrapolating historical transport rates and allowing for the changed scoring geometry gives a planning estimate of 30–60 s for the pilot and 6–15 min for the initial production estimate on eight threads. Measured pilot timing supersedes that extrapolation for this environment.

Input export and a Python XML round-trip across all 80 pins were verified with OpenMC 0.16.0. The installed MPI build required `UCX_TLS=self` in this environment for the single-rank pilot with eight OpenMP threads.

## Pilot acceptance criteria

- Report k-effective and its 1σ uncertainty. Check for source drift using mean Shannon entropy over batches 11–20, 21–30 and 31–40. A spread above 0.05 bits, missing windows or a visible trend in the batch history calls for more inactive batches. The entropy threshold is a pilot diagnostic, with no imposed target k-effective.
- Require a positive score for each of the 80 positions for heating, fission and both flux groups. Check and report coverage across all 2,400 local bins. Require local heating to sum to the separately tallied whole-pin score to within one part per million for each pin.
- Report min, quartiles, P90, P95 and max RSE separately for each integrated metric and for the local bins, with zero-score bins counted separately. Use 2% RSE for each integrated quantity and 5% for each local bin as production precision targets. A position with a local bin above target has its maximum q''' and peaking withheld.
- Compare each family leader against all contenders using the raw-score rule above. Label contenders inside that uncertainty band as tied/uncertain. The common system-power multiplier cancels from the comparison. A small RSE alone does not settle close rankings.
- If coverage and source diagnostics pass, project a production starting budget from the largest squared ratio of observed RSE to target RSE, multiplied by active histories. At 10,000 particles per batch, round that projection up to a whole active batch and add inactive batches separately. The projection assumes inverse-square-root scaling and comparable source convergence. Use an independent seed to check close contenders and local peaks. Retain tied/uncertain candidates if the comparison remains unresolved. A pilot with zero scores or failed source diagnostics calls for a corrective pilot before extrapolation.
