# FE101 full 2D con sorgenti OpenMC archiviate

Caso isolato di verifica metodologica allo stato archiviato di **3.500 h** del FE101. Usa la mesh e le ipotesi del [prototipo full-FE](../../../regression/fe101/archive/uniform/README.md) e gli adapter conservativi del [coupling originale](../../coupling/fe101_native_power/README.md). Il riferimento temporale identifica lo snapshot sorgente. I tre solve sono stazionari e i risultati non descrivono la storia del FE critico del core 2013.

- **A** riproduce il full-FE con sorgente uniforme a 8.780 W/m e swelling disattivato.
- **B** usa il deposito di potenza nativo alla normalizzazione assoluta archiviata e swelling disattivato.
- **C** usa la stessa potenza di B e attiva lo swelling nativo da FIMA con la legge già verificata.

Dalla radice del repository, con l’ambiente Z3ST attivo:

```bash
case_dir=z3st/triga/verification/fuel_element/fe101_full_2D_native
run_dir=$(mktemp -d)
export XDG_CACHE_HOME="$run_dir/cache" MPLCONFIGDIR="$run_dir/matplotlib"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
python "$case_dir/run_verification.py" "$run_dir/states"
python "$case_dir/postprocess.py" "$run_dir/states"
```

Per ogni stato il runner salva campi XDMF/HDF5, coefficienti di potenza per cella e diagnostica nel percorso indicato. Il post-processing salva i confronti in formato JSON, PNG e PDF. [Report](FULL_FE101_NATIVE_REPORT.md) · [Profili PDF](postprocessing/axial_comparison.pdf) · [Profili numerici](postprocessing/profiles.json) · [Metriche e bilanci](postprocessing/comparison.json)
