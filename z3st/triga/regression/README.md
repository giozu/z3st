# Basi TRIGA FE101 e FE103

| Elemento | File da leggere o modificare | Runner del riferimento | Output usato dalla convergenza |
|---|---|---|---|
| FE101 completo | [input.yaml](fe101/input.yaml) · [geometry.yaml](fe101/geometry.yaml) · [boundary_conditions.yaml](fe101/boundary_conditions.yaml) · [mesh.msh](fe101/mesh.msh) | [Allrun](fe101/Allrun), comando standard `python3 -m z3st` | `fe101/output/` per il caso base. La convergenza rilegge gli input e usa la mesh base per confrontare i tag |
| FE103 completo | [input.yaml](fe103/input.yaml) · [geometry.yaml](fe103/geometry.yaml) · [boundary_conditions.yaml](fe103/boundary_conditions.yaml) · [mesh.msh](fe103/mesh.msh) | [Allrun](fe103/Allrun), comando standard `python3 -m z3st` con la sorgente statica del caso B | `fe103/output/` per il caso base. La convergenza rilegge gli input e usa la mesh base per confrontare i tag |

I due riferimenti completi e lo studio di convergenza FEM leggono le basi indicate in tabella. La [verifica FIMA sul tratto attivo](../verification/coupling/fe101_native_fima/) ha i propri input.

## Come passano le modifiche

- **FE101.** L'input espone la legge `Gas`, il contatto, il tempo e i dati OpenMC. La [scheda `fuel.yaml`](fe101/fuel.yaml) seleziona la conducibilità dipendente dalla temperatura, lo swelling e la sorgente FIMA. L'[input nell'archivio del prototipo](fe101/archive/uniform/input.yaml) contiene il valore costante usato dai controlli storici.
- **FE103.** L'input espone il coefficiente `Fixed` di 1589,7922251500222 W/(m²·K), derivato per elio a 300 K sul gioco nominale di 90 µm. Il valore resta fisso anche se si cambia la geometria. Il blocco `coupling.native_power` usa il [deposito statico B1 3×10](fe103/archive/static/results.json) dello [screening 2013](../verification/neutronics/fe_position_screening_2013/), senza FIMA. Il controllo uniforme a 1 kW e il confronto A/B stanno rispettivamente in [archive/uniform](fe103/archive/uniform/) e [archive/static](fe103/archive/static/).
- **Convergenza FEM.** Lo [studio](../studies/mesh_convergence_study/run_study.py) legge le basi qui sopra e usa le loro mesh nominali per verificare i tag delle nuove mesh. I risultati nominali e raffinati già pubblicati documentano le configurazioni originali. Se cambi l'input, confronta solo risultati ottenuti con la nuova configurazione.
- **Risoluzione OpenMC.** Lo [studio](../studies/openmc_resolution_study/couple.py) legge la base dell'elemento e riusa mesh e input effettivo già prodotti dalla convergenza FEM. Una modifica alle BC o alla geometria della base richiede quindi prima un nuovo studio FEM coerente, poi il confronto OpenMC.

## Generare i riferimenti

Dalla radice del repository, nell'ambiente Z3ST, i due comandi leggono le sorgenti OpenMC archiviate e scrivono nella rispettiva `output/`. Da ciascuna cartella si può anche usare direttamente `python3 -m z3st`.

```bash
./z3st/triga/regression/fe101/Allrun
./z3st/triga/regression/fe103/Allrun
```

I `mesh.msh` alla radice dei casi sono quelli letti dal comando standard e si possono aprire in Gmsh. Se modifichi le quote in `geometry.yaml`, rigenera anche la mesh prima di lanciare il caso base. `python plot.py` legge l'ultimo VTU in `output/` e salva i profili radiale e assiale.

Per esempio, per una nuova griglia FE101 intermedia:

```bash
python -B z3st/triga/studies/mesh_convergence_study/run_study.py fe101 intermediate
```

Il risultato va in `mesh_convergence_study/runs/current/fe101_intermediate`. Usa `--output` per scegliere un'altra directory di lavoro. Per dare quei nuovi risultati allo studio OpenMC, imposta `TRIGA_MESH_STUDY_WORK` sulla stessa directory di lavoro della convergenza, quella che contiene le sottocartelle per elemento e livello di mesh.

In [`verification/fuel_element`](../verification/fuel_element/) rimangono i controlli dedicati su swelling, terminali, accoppiamento nativo ed elongazione. I runner dei controlli che condividono una base la leggono da questa directory di regressione.
