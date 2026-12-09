# FE101 completo 2D assialsimmetrico

Prototipo di fattibilità termoelastica con geometria nominale OpenMC, inclusi i perni equivalenti. La mesh è generata da [`mesh.py`](../../mesh.py) e [`geometry.yaml`](../../geometry.yaml). [Il report](FULL_FE101_PROTOTYPE_REPORT.md) documenta quote, assunzioni, confronto con l’attivo verificato e limiti. [`results.json`](results.json) contiene i risultati verificati in unità SI.

## Riproduzione

Dalla radice del repository, con l’ambiente Z3ST attivo e il modulo Python `gmsh` disponibile:

```bash
case_dir=z3st/triga/regression/fe101/archive/uniform
run_dir=$(mktemp -d)
export XDG_CACHE_HOME="$run_dir/cache" MPLCONFIGDIR="$run_dir/matplotlib"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
for variant in full segment refined cold; do
    python "$case_dir/run_verification.py" "$variant" "$run_dir/$variant" || break
done
```

Ogni invocazione esegue un singolo stato stazionario, con un processo MPI. Scrive una mesh Gmsh, i campi XDMF/HDF5 e un JSON diagnostico nella directory scelta. Sono disponibili il prototipo nominale (`full`), il segmento di controllo (`segment`), la mesh completa con due suddivisioni per ogni elemento in entrambe le direzioni (`refined`) e il controllo a potenza nulla e temperatura di riferimento (`cold`). La prima esecuzione può includere la compilazione JIT delle forme FEniCSx.

Il runner usa il solver Z3ST esistente e assegna prima dell’assemblaggio una sorgente DG0 confinata al tag `fuel`. La diagnostica calcola temperature, spostamenti, allungamenti, stress per cella, gap geometrico e flusso termico. La verifica fallisce in caso di mancata convergenza, Jacobiano non positivo, perdita di connettività, violazione dei vincoli, chiusura del gap, errore nel bilancio o scostamento del segmento dalla soluzione termica analitica.
