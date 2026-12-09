# Basi TRIGA FE101 e FE103

| Elemento | File da leggere o modificare | Runner del riferimento | Output usato dalla convergenza |
|---|---|---|---|
| FE101 completo | [Geometria, BC e schede](fe101/fe101_full_2D/) | [run_reference.py](fe101/fe101_full_2D_reference/run_reference.py) | `fe101/run/full` e `fe101/run/refined_full` |
| FE103 completo | [Geometria, BC e schede](fe103/fe103_full_2D/) | [run_verification.py](fe103/fe103_full_2D_static/run_verification.py), variante B con sorgente OpenMC statica | `fe103/run/nominal/B` e `fe103/run/refined/B` |

[`101_rod_2D`](101_rod_2D/) è il test storico del solo tratto attivo. È riusato dal preparatore della verifica FIMA. I due riferimenti completi e lo studio di convergenza FEM leggono le basi indicate in tabella.

## Come passano le modifiche

- **FE101.** Il runner legge il caso completo nella cartella `fe101/fe101_full_2D`. Per la simulazione full di riferimento sostituisce la legge del gap, il contatto, la legge di conducibilità del fuel e lo swelling con le impostazioni del [caso accoppiato archiviato](../verification/coupling/fe101_native_power/runs/full_native/). Per seguire le sostituzioni apri [`solve`](fe101/fe101_full_2D_reference/run_reference.py). Le BC e la geometria vengono dalla base in tabella.
- **FE103.** Il runner legge geometria, BC e materiali da `fe103/fe103_full_2D`. Costruisce la Robin del gap da `gas_temperature_K` e dai raggi della base. Per la convergenza viene usata la variante B, con la sorgente dello [screening 2013](../verification/neutronics/fe_position_screening_2013/).
- **Convergenza FEM.** Lo [studio](../studies/mesh_convergence_study/run_study.py) legge le basi qui sopra e confronta le proprie mesh con i run nominali e raffinati salvati in `fe101/run` e `fe103/run`. Se si modifica una base, occorre generare un riferimento coerente prima di confrontare le nuove mesh. I risultati storici restano consultabili nei report.
- **Risoluzione OpenMC.** Lo [studio](../studies/openmc_resolution_study/couple.py) legge la base dell'elemento e riusa mesh e input effettivo già prodotti dalla convergenza FEM. Una modifica alle BC o alla geometria della base richiede quindi prima un nuovo studio FEM coerente, poi il confronto OpenMC.

## Generare i riferimenti

Dalla radice del repository, nell'ambiente Z3ST, questi comandi scrivono in nuove directory. I runner richiedono le sorgenti OpenMC archiviate e rifiutano una directory di destinazione già esistente.

```bash
python -B z3st/triga/regression/fe101/fe101_full_2D_reference/run_reference.py z3st/triga/regression/fe101/run
python -B z3st/triga/regression/fe103/fe103_full_2D_static/run_verification.py z3st/triga/regression/fe103/run
```

Per esempio, per una nuova griglia FE101 intermedia:

```bash
python -B z3st/triga/studies/mesh_convergence_study/run_study.py fe101 intermediate
```

Il risultato va in `mesh_convergence_study/runs/current/fe101_intermediate`. Usa `--output` per scegliere un'altra directory di lavoro. Per dare quei nuovi risultati allo studio OpenMC, imposta `TRIGA_MESH_STUDY_WORK` sulla stessa directory di lavoro della convergenza, quella che contiene le sottocartelle per elemento e livello di mesh.

In [`verification/fuel_element`](../verification/fuel_element/) rimangono i controlli dedicati su swelling, terminali, accoppiamento nativo ed elongazione. I runner dei controlli che condividono una base la leggono da questa directory di regressione.
