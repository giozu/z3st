# FE103 B1 — coupling termico statico

Questo è un coupling termico statico OpenMC→Z3ST.
La FIMA locale e lo swelling irradiation-driven non sono ancora disponibili
per FE103 e non vengono approssimati.

Il caso usa esclusivamente il tally di potenza 3×10 archiviato nello screening 2013 per il FE103 B1, seriale 10901. A usa una sorgente uniforme alla stessa potenza integrata. B usa i watt per bin, trasferiti per sovrapposizione conservativa. Entrambi leggono geometria, materiali e condizioni al contorno dal [baseline Chiesa](../fe103_full_2D/README.md).

[Report e mappe](STATIC_COUPLING_REPORT.md) · [Dati e profili in unità SI](results.json)

Dalla radice del repository, con l’ambiente Z3ST attivo:

```bash
case_dir=z3st/cases/verification/fuel_element/fe103_full_2D_static
run_dir=$(mktemp -d)
export XDG_CACHE_HOME="$run_dir/cache" MPLCONFIGDIR="$run_dir/matplotlib"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
python "$case_dir/run_verification.py" "$run_dir/states"
python "$case_dir/postprocess.py" "$run_dir/states" "$run_dir/figures"
```

Il runner legge i dati HDF5 già salvati ed esegue quattro solve stazionari Z3ST. Le directory dei run contengono mesh, campi XDMF e coefficienti di potenza DG0 negli NPZ. Le figure sono prodotte in PNG e PDF.
