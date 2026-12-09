# Riprodurre lo studio OpenMC–Z3ST

Il [report](REPORT.md) documenta due pilot OpenMC 0.16.0 a risoluzione assiale doppia e sei solve Z3ST. Le tabelle, i CSV per bin, le figure e i JSON dei risultati si possono consultare senza eseguire le simulazioni.

## Prerequisiti

- OpenMC 0.16.0 con eseguibile e modulo Python nello stesso ambiente, e libreria ENDF/B-VIII.0 usata dai riferimenti. Impostare OPENMC_CROSS_SECTIONS se il percorso archiviato non esiste sulla macchina. Il driver verifica il digest dell’indice per FE103. La libreria deve includere anche i file nucleari a cui l’indice punta.
- Ambiente Z3ST con DOLFINx, MPI, Gmsh, MUMPS e Matplotlib. Le solve di questo studio usano un rank MPI.
- Archivi del meeting nel checkout. FE101 legge gli XML di trasporto, lo statepoint finale, il file di risultati depletion e il CSV FIMA già archiviati sotto z3st/cases/verification/neutronics/fe101_10x10_depletion. FE103 legge model.xml, manifest.json e statepoint.400.h5 da fe_position_screening_2013/production_run sotto la stessa directory. Il driver legge anche i materiali e gli script dei riferimenti full-2D in z3st/cases/verification/fuel_element.
- Risultati locali della Fase 1. Il coupling riusa il driver e i casi fe101_intermediate e fe103_coarse in mesh_convergence_study, inclusi mesh.msh, effective_input.yaml, metrics.json e, per FE101, boundary_conditions.yaml. Questi prerequisiti sono separati dal pacchetto della Fase 2. In un checkout che non li contiene, recuperare gli archivi e i risultati della Fase 1 prima di rigenerare il coupling. Le configurazioni JSON di questo studio identificano le sorgenti originali e i preflight registrano i digest delle mesh.

## Comandi

Dalla radice del repository, scegliere una directory di lavoro nuova e impostare i percorsi dei due interpreti.

```bash
export OPENMC_PYTHON=/path/to/openmc-env/bin/python
export Z3ST_PYTHON=/path/to/z3st-env/bin/python
export OPENMC_STUDY_WORK="$(mktemp -d)"
export OPENMC_CROSS_SECTIONS=/path/to/endfb-viii.0-hdf5/cross_sections.xml
mkdir -p "$OPENMC_STUDY_WORK/results"

TRIGA_OPENMC_STUDY=z3st/triga/studies/openmc_resolution_study
UCX_TLS=self "$OPENMC_PYTHON" -B "$TRIGA_OPENMC_STUDY/prepare.py" fe101 A
UCX_TLS=self "$OPENMC_PYTHON" -B "$TRIGA_OPENMC_STUDY/prepare.py" fe103 A
bash "$TRIGA_OPENMC_STUDY/post_pilot.sh" fe101 A
bash "$TRIGA_OPENMC_STUDY/post_pilot.sh" fe103 A
"$Z3ST_PYTHON" -B "$TRIGA_OPENMC_STUDY/make_tables.py"
```

Per costruire solo gli XML, aggiungere --prepare-only ai comandi prepare.py. Sostituire A con B per costruire la variante a statistica doppia. Nello studio sono stati eseguiti soltanto i pilot A. La variabile OPENMC_STUDY_WORK mantiene i nuovi file separati dai risultati pubblicati. Il trasporto FE101 ricostruisce le composizioni dal file di depletion esistente e non esegue depletion.

Gli statepoint e i summary dei pilot, tallies.out, gli XML prodotti dal driver, i log, le cache e gli snapshot completi dei controlli Git sono output locali rigenerabili. I JSON setup.json conservano i parametri e i digest dei deck usati, timing.json la durata misurata e i JSON in results le quantità derivate dai tally. Gli statepoint sono necessari per rifare l’estrazione dai momenti grezzi. Per rigenerarli eseguire i pilot sopra.
