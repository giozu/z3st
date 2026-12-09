# Audit CSG e tally del pilot 2013

Nel modello originale, l'universo radice `u11` contiene la cella reattore `c200`, che riempie l'universo del core `u10`. Le 80 celle parent di posizionamento sono univoche e traslate alle coordinate del rispettivo pin. Le 50 FE101 riutilizzano `u1` con foglia attiva `c1`. Le 30 FE103 riutilizzano `u2` con foglia attiva `c15`. Gli indici di istanza nella tabella provengono da `Geometry.determine_paths()`.

Un `CellFilter` sulle celle parent può distinguere la posizione anche quando la particella è nella foglia di un universo riempito. OpenMC 0.16.0 visita tutti i livelli della pila delle coordinate. Il solo filtro parent accetterebbe anche eventi in guaina, gap, grafite, acqua o zirconio del medesimo pin. Un filtro sulle sole foglie condivise `c1` e `c15` aggregherebbe le istanze per famiglia. Se si mantenessero quelle foglie condivise, `CellInstanceFilter` con coppie (ID foglia, istanza), oppure `DistribcellFilter` per ciascuna foglia, distinguerebbe le posizioni. [Implementazione CellFilter di OpenMC 0.16.0](https://github.com/openmc-dev/openmc/blob/v0.16.0/src/tallies/filter_cell.cpp#L43-L53)

Nell'XML del pilot ogni parent riempie un proprio universo. Le sole 30 foglie attive di quel pin usano un materiale con ID dedicato e la composizione di riferimento della famiglia. `fuel integrated` usa `MaterialFilter` con 80 ID per `heating-local` e `fission`. `fuel group flux` usa gli stessi ID e `EnergyFilter`. Il filtro materiale interroga il materiale effettivo della particella. `fuel local heating` usa `CellFilter` su 2.400 foglie attive, ognuna con ID univoco e una sola istanza. L'audit dell'XML ha controllato tutti i 2.400 percorsi CSG ai punti centrali dei bin, gli ordini dei filtri e che i materiali di tally compaiano esclusivamente nelle foglie attive designate. Entrambe le modalità di scoring fuel escludono i materiali al di fuori di quelle foglie. Il tally di normalizzazione è deliberatamente senza filtro. [Implementazione MaterialFilter di OpenMC 0.16.0](https://github.com/openmc-dev/openmc/blob/v0.16.0/src/tallies/filter_material.cpp#L42-L50)

Gli indici sono a base zero. L'indice integrato è comune ai due score integrati. Per il flusso i corrispondenti indici appiattiti sono `3i`, `3i+1`, `3i+2` per termico, intermedio e veloce. I bin locali sono ordinati per quota crescente, poi dal raggio più interno verso l'esterno.

| Integrated bin | Local bins | Original CSG path | Original instance | New material ID | New leaf IDs | Slot | Family | Serial |
|---:|---:|---|---:|---:|---:|---|---|---|
| 0 | 0–29 | `u11->c200->u10->c401->u2->c15` | 1 | 13 | 215–244 | B1 | FE103 | 10901 |
| 1 | 30–59 | `u11->c200->u10->c400->u2->c15` | 0 | 14 | 256–285 | B2 | FE103 | 10002 |
| 6 | 180–209 | `u11->c200->u10->c502->u2->c15` | 7 | 19 | 468–497 | C1 | FE103 | 10900 |
| 19 | 570–599 | `u11->c200->u10->c601->u1->c1` | 1 | 32 | 1088–1117 | D3 | FE101 | 3576 |
| 34 | 1020–1049 | `u11->c200->u10->c704->u1->c1` | 20 | 47 | 1717–1746 | E1 | FE101 | 3659 |
| 57 | 1710–1739 | `u11->c200->u10->c829->u1->c1` | 49 | 70 | 2683–2712 | F7 | FE101 | 3759 |

## Normalizzazione e volumi

Con potenza nominale 250.000 W, `Hsys` e `Hi` in eV per particella sorgente e `e = 1,602176634 × 10⁻¹⁹ J/eV`, il tasso sorgente è `S = 250000/(e × Hsys)` e il deposito nel fuel della posizione è `Pi = S × e × Hi = 250000 × Hi/Hsys`. Il rapporto è quello dell'approssimazione neutron-only `heating-local`, con deposito locale dell'energia fotonica secondaria. La densità di potenza è `Pi / (Vi × 10⁻⁶)` con `Vi` in cm³. L'equivalente locale usa lo score della foglia e il suo volume. Il volume cumulativo delle 30 foglie coincide con quello dell'intero fuel attivo.

| Famiglia | Estremi assiali attivi [cm] | Bordi radiali [cm] | Volume attivo [cm³] | Volume per bin [cm³] |
|---|---|---|---:|---:|
| FE101 | 10,20–45,76 | 0 / 1,034034 / 1,462345 / 1,791 | 358,346194 | 11,944873 |
| FE103 | 8,81–46,91 | 0,285 / 1,076236 / 1,495106 / 1,820 | 386,754458 | 12,891815 |

I bordi assiali sono equispaziati in z e i radiali in r². Ogni bin è verificato sulle superfici esportate con `Vij = π × Δz × (rout² − rin²)`. Il centro metallico FE103 resta fuori dal volume anulare del combustibile. Le bande energetiche restano 0–0,625 eV e 1–20 MeV come assunzioni della campagna. La banda intermedia è conteggiata a parte.


## Esito del pilot

Il primo tentativo di avvio si è fermato durante l'inizializzazione MPI/UCX. In modalità single-rank con `UCX_TLS=self` il pilot da 40 batch è partito, ma la griglia di entropia iniziale ha lasciato fuori alcuni siti sorgente. Il pilot di riferimento ha ripetuto la stessa configurazione statistica e lo stesso seed con la griglia estesa a ±55 cm in x e y e da −10 a 100 cm in z. Il log finale registra un processo MPI, otto thread, 15,49 s e nessun sito fuori griglia. Rimane un avviso della libreria ENDF/B-VIII.0 per la tabella di probabilità di Zr96 a 294 K, già presente nei calcoli di riferimento.

La proiezione più restrittiva è quella dei bin locali. Il budget raccomandato è 3,24 milioni di storie attive, circa 4 minuti alla velocità misurata, subordinato alla convergenza e alla verifica degli RSE effettivi. Nessun production run è stato avviato. Il valore di k-effective appartiene alla configurazione e alle ricette di riferimento del modello.
