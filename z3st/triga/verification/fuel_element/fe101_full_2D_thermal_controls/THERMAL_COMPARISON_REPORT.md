# Attribuzione dello scarto termico FE101 a 3.500 h

**Il controllo full-FE con le leggi dell’active-only dà Tmax = 481,174 K**, contro **483,863 K** nell’archivio. Lo scarto passa da **+36,585 K** a **−2,689 K**, una riduzione del **92,65%** in valore assoluto. Congelare la conduttanza e la conducibilità del fuel fa salire il Tmax del full-FE di **39,275 K**. Le regioni terminali tolgono circa **2,696 K** al picco soprattutto attraverso il feedback sulla conduttanza globale, e raffreddano molto le facce del fuel. [Dati e profili](thermal_comparison.json)

## Confronto delle configurazioni archiviate

| Voce | Active-only nativo | Full-FE nativo, caso C |
|---|---|---|
| Geometria dell’attivo | Fuel pieno, lunghezza **355,6 mm**, raggio **17,910 mm**. Tubo con raggi interni ed esterni **18,040** e **18,800 mm**. | Identica nell’attivo. La pila e il tubo proseguono nei terminali. |
| Mesh dell’attivo | 24 celle radiali uniformi nel fuel, 6 nel clad, 30 assiali in entrambi. | 5 celle radiali da 0 a 3,95 mm e 19 da 3,95 a 17,91 mm. Stesse 6 celle radiali del tubo e 30 assiali. 1.942 celle complessive nel full. |
| q‴ e FIMA | Stessa tabella a 3.500 h, stessa origine OpenMC a 10,20 cm, stessi adapter con overlap di volume cilindrico, coefficienti DG0. | Stessi dati sorgente e stessa mappatura. I coefficienti sui rettangoli radiali che intersecano diversamente i bin OpenMC variano con la proiezione. Sorgente e FIMA sono nulle fuori dal fuel. |
| Potenza integrata | **5.265,814464 W**. | **5.265,814464 W**. |
| Conducibilità del fuel | **k(T) = 18 + 0,0085 (T − 273,15)** W/(m K), aggiornata sul campo iterato. | **18,228225 W/(m K)**, pari a k(300 K). |
| Capacità termica del fuel | Scheda con correlazione cp(T). | **316,034755 J/(kg K)**, pari a cp(300 K). Il termine di accumulo è assente in entrambi i solve stazionari. |
| Clad | Al 1100, **k = 220 W/(m K)**, **cp = 904 J/(kg K)** e **Tref = 293,15 K**. Parete esterna **300 K**, picco alla parete interna **300,544 K** nel replay. | Stessa scheda Al e parete esterna dell’attivo a **300 K**. Picco interno **300,544 K**. La temperatura esterna si estende alle facce esposte delle regioni terminali. |
| Gap iniziale | **130 µm** radiali. | **130 µm** radiali. |
| Conduttanza del gap | Un singolo valore globale, **h = 15,8 × 10⁻⁴ Tgap⁰·⁷⁹ / gmedio**, con Tgap media delle temperature nodali delle due superfici e gmedio deformato dal modello di contatto. A convergenza **1407,244 W/(m² K)**, **Tgap ≈ 346,769 K** e **gmedio ≈ 114,004 µm**. | **1100,625 W/(m² K)**, derivata dalla stessa legge valutata a **300 K** e **130 µm**. Rimane costante nel solve anche se il gap si deforma. Entrambi applicano il fattore di area alle due facce Robin. |
| Contatto | Penalità media attiva come modello. Pressione **zero** allo snapshot, perciò l’effetto termico della deformazione passa dal denominatore della legge gas. Contributo termico da contatto solido disabilitato. | Il gap è aperto; deformazione del gap solo diagnostica. |
| Facce assiali | Fuel e clad adiabatici alle due estremità del segmento. I due corpi hanno riferimenti assiali indipendenti. | Le facce del fuel scambiano calore con i dischi Sm. Il tubo continua oltre l’attivo. La faccia di appoggio inferiore e le spalle interne del gap sono adiabatiche. L’appoggio meccanico è sul perno inferiore. |
| Regioni terminali e interfacce | Fuori dal dominio. | Dischi Sm surrogati **k = 22,4**, **cp = 880**; grafite surrogata **k = 95**, **cp = 710** nelle rispettive unità SI. Chiusure e perni usano Al 1100. Le interfacce solidali condividono temperatura e spostamento, con resistenza termica di interfaccia nulla. |

Le capacità termiche sono riportate per completezza. Nei replay si usa un cp scalare nel fuel, dato che il ramo stazionario non assembla accumulo. [Caso active-only](../../coupling/fe101_native_power/runs/full_native/input.yaml) · [Prototipo full](../../../regression/fe101/archive/uniform/FULL_FE101_PROTOTYPE_REPORT.md) · [Leggi gas e accoppiamento](../../../../models/gap_model.py#L19) · [Correlazioni del fuel](../../../../materials/fuel_thermal.py#L38)

## Verifica della sorgente

I replay riproducono i coefficienti delle rispettive mesh archiviate cella per cella. Per confrontare le due discretizzazioni ho integrato la differenza DG0 sulle intersezioni esatte dei rettangoli, con ponderazione cilindrica. Il bilancio con segno è **−5,9 × 10⁻¹⁴ W**, a precisione numerica. L’integrale del valore assoluto della differenza è **14,600 W**, cioè **0,2773%** della potenza totale. La differenza puntuale massima sulle intersezioni è **1,134 MW/m³**. Entrambe le proiezioni vanno da **9,220 a 21,929 MW/m³**.

La sorgente fisica prescritta e la potenza integrata sono quindi identiche. Le due rappresentazioni DG0 differiscono localmente a causa della partizione radiale. Nel controllo con il solo attivo, cambiare la mesh e quindi la sua proiezione sposta Tmax di circa **+0,0053 K**. Il segmento ricavato dalla mesh full e tutti i controlli full hanno le stesse celle attive e gli stessi coefficienti DG0 q‴ e FIMA, verificati per uguaglianza degli array.

## Attribuzione quantitativa

Ogni passaggio usa la sorgente OpenMC a 3.500 h e la legge di swelling nativa. Ho cambiato solo la voce indicata tra due righe consecutive. I solve controllati convergono senza pressione di contatto e con gap positivo. Il controllo full-FE con leggi attive identiche è contrassegnato in grassetto.

| Controllo, in sequenza | Tmax (K) | Δ rispetto alla riga precedente (K) |
|---|---:|---:|
| Active-only archiviato | 483,862787 | — |
| Replay stazionario sulla mesh archiviata | 483,864309 | +0,001522 |
| Solo attivo sulla mesh del full | 483,869570 | +0,005261 |
| Aggiunta delle regioni terminali, a h fissato al valore convergente del segmento | 483,869410 | −0,000160 |
| **Full con k(T), gas a Tgap e gap medio deformato** | **481,173553** | **−2,695857** |
| Full con k(T) e gas a Tgap, usando g₀ anziché il gap deformato | 498,706125 | +17,532572 |
| Full con k(T) e h fisso a 1100,625 W/(m² K) | 514,679554 | +15,973428 |
| Full con h fisso e k congelata a 300 K, replay del prototipo C | 520,448238 | +5,768684 |

La somma è **+36,585451 K**. Seguendo questa sequenza, il gap congelato vale **+33,506 K** complessivi, la conducibilità congelata **+5,769 K**, l’estensione ai terminali **−2,696 K**, e replay più mesh **+0,007 K**.

I contributi dipendono dall’ordine perché k(T), Tgap e deformazione sono accoppiati. Sul full, congelare prima k con il gas ancora attivo vale **+4,524 K**. Congelare poi h vale **+34,750 K**. La differenza di attribuzione di circa **1,24 K** misura l’interazione tra le due semplificazioni. Il totale tra lo stesso full termicamente accoppiato e il prototipo congelato è **+39,275 K** in entrambi gli ordini.

## Lettura fisica del controllo full

A **h = 1407,244 W/(m² K)** fissato in entrambi i domini, i terminali abbassano la temperatura d’asse alle facce da circa **409 K** a **318 K**, e circa **249 W** escono dal fuel per via assiale secondo il bilancio integrale. Il picco centrale cambia di **0,00016 K**, una variazione trascurabile alla risoluzione di questo confronto. Con il gas accoppiato, aggiungere l’assieme modifica anche il campo di spostamento. Il gap medio passa da **114,004 a 110,148 µm** e Tgap da **346,769 a 342,509 K**. Il minore denominatore prevale sul calo di Tgap e h sale a **1442,356 W/(m² K)**. Questo produce la riduzione del picco di circa **2,7 K**. Questi valori dipendono dalle interfacce solidali e dalle proprietà terminali assunte per il prototipo.

Come controllo di lettura, alla quota del Tmax il salto attraverso il gap è **115,0 K** nel replay active-only e **146,9 K** nel full congelato. La caduta asse–superficie fuel cresce da **68,3 a 73,0 K**. La caduta attraverso l’alluminio resta circa **0,54 K**. Questa scomposizione per temperature locali verifica che il salto nel gap domina il divario. Le differenze locali lungo la sezione e le differenze tra solve controllati sono due misure distinte.

L’obiettivo del controllo è confrontare implementazioni allo stesso snapshot FE101, con le assunzioni esplicite del prototipo. Il residuo di **−2,689 K** resta coerente con il percorso termico e meccanico dell’assieme e non è stato compensato con un adattamento di parametri.
