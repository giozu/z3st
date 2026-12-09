# FE103 full-2D — predisposizione del caso C

Il caso usa geometria Chiesa e potenza statica 3×10 del FE103 B1 già verificato. Il coefficiente di swelling è un campo DG0 esplicito, posseduto dal solo caso FE103, separato da potenza e burnup interno. La sensitivity usa esclusivamente FIMA uniformi prescritte. [Report e verifiche](SWELLING_VERIFICATION_REPORT.md) · [Dati e profili](results.json)

Dalla radice del repository, con l’ambiente Z3ST attivo:

```bash
case_dir=z3st/triga/verification/fuel_element/fe103_full_2D_swelling
run_dir=$(mktemp -d)
export XDG_CACHE_HOME="$run_dir/cache" MPLCONFIGDIR="$run_dir/matplotlib"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
python "$case_dir/run_swelling.py" "$run_dir/states"
python "$case_dir/postprocess.py" "$run_dir/states" "$run_dir/figures"
```

Per ripetere anche il confronto nodale con B, passare al runner `--reference-fields` con il file `nominal/B/fields.h5` prodotto dal [runner statico](../../../regression/fe103/fe103_full_2D_static/README.md). Il confronto con le metriche archiviate di B viene svolto in ogni caso.

Quando sarà disponibile un CSV verificato di depletion FE103, il runner accetterà `--history /percorso/fe103_fima.csv --time-s SECONDI` e aggiungerà il solve `external`. La tabella usa lo schema dell’attuale lettore FE101 con indici 1-based, raggi e quote OpenMC in cm, volumi in cm³, tempi in secondi, atomi iniziali U+Zr, fissioni cumulative e FIMA coerente. L’identità del combustibile e la provenienza dei tally devono essere confermate a monte. L’esecuzione seleziona un singolo stato meccanico, con la sorgente termica statica di B.
