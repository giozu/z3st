# FE101 full 2D di riferimento

Configurazione di riferimento per i prossimi studi FE101. Usa la geometria nominale full-FE con le leggi termiche del coupling active-only verificato. Il deposito di potenza e la FIMA nativi sono quelli archiviati a **3.500 h**, con swelling attivo. Lo snapshot serve al confronto metodologico e non ricostruisce la storia del FE critico del core 2013.

- [Report di riferimento](REFERENCE_REPORT.md)
- [Profilo termico in PDF](axial_temperature.pdf) e [tracce numeriche](reference_profiles.json)
- [Metriche e confronto](reference_results.json)
- [Campi nominali per ParaView](fields/fields.xdmf)

Dalla radice del repository, con l’ambiente Z3ST attivo:

```bash
case_dir=z3st/cases/verification/fuel_element/fe101_full_2D_reference
run_dir=$(mktemp -d)
export XDG_CACHE_HOME="$run_dir/cache" MPLCONFIGDIR="$run_dir/matplotlib"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
python "$case_dir/run_reference.py" "$run_dir/states"
```

Il runner esegue tre stati stazionari. Il nominale è `full`. Il caso `matched_active` usa le stesse celle attive e la stessa sorgente DG0 per misurare l’effetto dell’assieme. `refined_full` serve a verificare la sensibilità numerica. I campi nominali sono in `states/full`, insieme all’input effettivo e ai vincoli. I riepiloghi e la figura sono alla radice di `states`.
