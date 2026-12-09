# 2013 fuel-element position screening

See [the screening report](POSITION_SCREENING_REPORT.md) for production results, full family rankings, the pilot comparison and the deduplicated boundary shortlist. The CSV and JSON contain all 80 positions and serials. The production analysis retains local estimates and flags positions with at least one bin above the 5% RSE target. See the [CSG and tally audit](TALLY_AUDIT.md) for filter and volume checks.

Use the OpenMC environment (input preparation verified with OpenMC 0.16.0). Supply the trusted thesis full-core notebook, physical-ID CSV and ENDF/B-VIII.0 cross-section manifest. The script executes specific geometry, material and settings cells from the notebook with plotting disabled. It exports a new directory and never starts a solver. The notebook and map stay external and their hashes are recorded with the transport inputs.

```bash
conda activate openmc
python run_position_screening.py prepare \
  --notebook /path/to/triga_2013_2026_FULLCORE_CLEAN.ipynb \
  --serial-map /path/to/FE_2013_2026_BU_with_physical_ID.csv \
  --xs /path/to/endfb-viii.0-hdf5/cross_sections.xml \
  --output pilot --particles 5000 --batches 40 --inactive 20
```

The completed production run used 10,000 particles, 400 batches, 50 inactive, seed 2014 and eight threads. Its inputs were prepared in a separate directory. Run OpenMC explicitly from the prepared directory with `openmc -s 8 model.xml > transport.log 2>&1`. For the sandboxed single-rank pilot, the executable required `UCX_TLS=self`. The command below shows extraction for any completed statepoint. Keep the prepared `model.xml` and `manifest.json` alongside each other.

```bash
python run_position_screening.py extract \
  --statepoint production/statepoint.BATCH.h5 \
  --manifest production/manifest.json --output production/results
```

Extraction writes a fresh ranked report, CSV and JSON to the specified output directory. The report uses [the method template](REPORT_METHOD.md). To regenerate the inventory without exporting transport inputs, add `--inventory-only` to `prepare`.

Before starting a prepared pilot, audit the actual XML and manifest.

```bash
python run_position_screening.py audit --manifest pilot/manifest.json
```

For the pilot, extract from `pilot/statepoint.40.h5` with `--manifest pilot/manifest.json --output pilot/results`. The report and JSON include coverage, RSE distributions, candidate ties, and a projected active-history budget when source and coverage diagnostics pass.

The local `pilot_run/` directory retains the exact model XML, manifest, statepoint and final transport log used for this extraction. These generated transport artifacts are ignored by Git.

To reproduce the production analysis from the retained pilot and production statepoints, run `python compare_production.py` in the OpenMC environment. It checks the equivalence of the two model XML files and regenerates the report, CSV and JSON. The local `production_run/` directory retains the generated transport files and is ignored by Git.

For the independent high-stat replication, see [the production-to-production report](PRODUCTION_REPLICATION_REPORT.md). Run `python compare_high_stat.py` in the OpenMC environment to regenerate the report and JSON from the two production statepoints. The retained replica transport files are in `production_replica_run/`.
