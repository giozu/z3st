# FE101 full 2D — controlli termici a 3.500 h

Controlli stazionari isolati per attribuire lo scarto di Tmax tra il coupling sul solo attivo e il full-FE. Il runner riusa il modello Z3ST, la sorgente OpenMC archiviata e gli adapter conservativi. Il controllo `full_matched` conserva la geometria, i vincoli e le regioni terminali del full-FE e ripristina nell’attivo le leggi termiche del coupling originale.

Dalla radice del repository, con l’ambiente Python Z3ST attivo:

```bash
case_dir=z3st/triga/verification/fuel_element/fe101_full_2D_thermal_controls
run_dir=$(mktemp -d)
export XDG_CACHE_HOME="$run_dir/cache" MPLCONFIGDIR="$run_dir/matplotlib"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
python "$case_dir/run_controls.py" "$run_dir/controls"
```

La directory dei controlli contiene il JSON con metriche e tracce assiali, entrambe le mesh generate e lo snapshot XDMF/HDF5 di `full_matched`. L’opzione `--full-source` accetta il file `source_cells.npz` del precedente run C full-FE e verifica la riproduzione cella per cella. [Report](THERMAL_COMPARISON_REPORT.md) · [Risultati in unità SI](thermal_comparison.json)
