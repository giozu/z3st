# Basi TRIGA FE101 e FE103

| Elemento | File da leggere o modificare | Runner del riferimento | Output usato dalla convergenza |
|---|---|---|---|
| FE101 completo | [input.yaml](fe101/input.yaml) · [geometry.yaml](fe101/geometry.yaml) · [boundary_conditions.yaml](fe101/boundary_conditions.yaml) · [mesh.msh](fe101/mesh.msh) | [Allrun](fe101/Allrun) | `fe101/run/full` e `fe101/run/refined_full` |
| FE103 completo | [input.yaml](fe103/input.yaml) · [geometry.yaml](fe103/geometry.yaml) · [boundary_conditions.yaml](fe103/boundary_conditions.yaml) · [mesh.msh](fe103/mesh.msh) | [Allrun](fe103/Allrun), variante B con sorgente OpenMC statica | `fe103/run/nominal/B` e `fe103/run/refined/B` |

I due riferimenti completi e lo studio di convergenza FEM leggono le basi indicate in tabella. La [verifica FIMA sul tratto attivo](../verification/coupling/fe101_native_fima/) ha i propri input.

## Come passano le modifiche

- **FE101.** L'input espone la legge `Gas`, il contatto, il tempo e i dati OpenMC. Il blocco `fuel_models` seleziona (k(T)) e lo swelling per il riferimento. [`uniform_input.yaml`](fe101/uniform_input.yaml) documenta la variante storica a sorgente uniforme, riusata dai relativi controlli.
- **FE103.** L'input espone il coefficiente `Fixed` di 1589,7922251500222 W/(m²·K), derivato per elio a 300 K sul gioco nominale di 90 µm. Il valore resta fisso anche se si cambia la geometria. Per la convergenza viene usata la variante B, con la sorgente dello [screening 2013](../verification/neutronics/fe_position_screening_2013/).
- **Convergenza FEM.** Lo [studio](../studies/mesh_convergence_study/run_study.py) legge le basi qui sopra e confronta le proprie mesh con i run nominali e raffinati salvati in `fe101/run` e `fe103/run`. Se si modifica una base, occorre generare un riferimento coerente prima di confrontare le nuove mesh. I risultati storici restano consultabili nei report.
- **Risoluzione OpenMC.** Lo [studio](../studies/openmc_resolution_study/couple.py) legge la base dell'elemento e riusa mesh e input effettivo già prodotti dalla convergenza FEM. Una modifica alle BC o alla geometria della base richiede quindi prima un nuovo studio FEM coerente, poi il confronto OpenMC.

## Generare i riferimenti

Dalla radice del repository, nell'ambiente Z3ST, questi comandi scrivono in nuove directory. I runner richiedono le sorgenti OpenMC archiviate e rifiutano una directory di destinazione già esistente.

```bash
./z3st/triga/regression/fe101/Allrun
./z3st/triga/regression/fe103/Allrun
```

I `mesh.msh` alla radice dei casi sono le mesh archiviate da aprire in Gmsh. I runner generano la mesh coerente con il `geometry.yaml` corrente nella nuova directory di output.

Per esempio, per una nuova griglia FE101 intermedia:

```bash
python -B z3st/triga/studies/mesh_convergence_study/run_study.py fe101 intermediate
```

Il risultato va in `mesh_convergence_study/runs/current/fe101_intermediate`. Usa `--output` per scegliere un'altra directory di lavoro. Per dare quei nuovi risultati allo studio OpenMC, imposta `TRIGA_MESH_STUDY_WORK` sulla stessa directory di lavoro della convergenza, quella che contiene le sottocartelle per elemento e livello di mesh.

In [`verification/fuel_element`](../verification/fuel_element/) rimangono i controlli dedicati su swelling, terminali, accoppiamento nativo ed elongazione. I runner dei controlli che condividono una base la leggono da questa directory di regressione.
