# Full-FE101 2D di riferimento a 3.500 h

Il riferimento mantiene geometria e vincoli del full-FE, alluminio a 300 K sulla parete bagnata, potenza e FIMA OpenMC native e swelling attivo. Nel fuel usa **k(T) = 18 + 0,0085 (T − 273,15) W/(m K)**. Nel gap usa la legge del gas del coupling active-only, **h = 15,8 × 10⁻⁴ Tgap⁰·⁷⁹ / gmedio**, con temperatura media delle due facce e gap medio deformato in metri. Il gap è aperto e la pressione di contatto è zero. [Controlli termici precedenti](../../../../verification/fuel_element/fe101_full_2D_thermal_controls/THERMAL_COMPARISON_REPORT.md)

La coerenza con l’active-only riguarda le leggi termiche del tratto attivo. Le interfacce solidali, l’appoggio al perno inferiore e le proprietà surrogate di grafite e dischi Sm restano ipotesi del prototipo full-FE. In particolare condizionano le tensioni terminali e il trasferimento assiale di carico.

## Risultati nominali e confronto

L’origine di z è il fondo del fuel attivo. Gli allungamenti sono differenze delle medie di sezione di spostamento, pesate con **2πr ds** sulla mesh indeformata. Il massimo radiale del full è in valore assoluto.

| Grandezza | Active-only archiviato | Full-FE di riferimento |
|---|---:|---:|
| Potenza integrata nel fuel (W) | 5265,814464 | 5265,814464 |
| Tmax (K) | 483,863 | **481,174** |
| Posizione Tmax nel fuel, (r, z) (mm) | (0; 189,653) | (0; 189,653) |
| Conduttanza del gap (W/(m² K)) | **1407,244** | **1442,356** |
| Gap minimo (µm) | 109,912 | **105,244** |
| z del minimo (mm) | 189,653 | 189,653 |
| Gap medio (µm) | 114,004 | **110,148** |
| Gap massimo (µm) | 119,171 | **129,916** |
| ΔL fuel (µm) | 377,347 | **340,266** |
| ΔL tubo sullo stesso tratto attivo (µm) | 59,316 | **341,167** |
| ΔL tubo tra le chiusure (µm) | — | **361,230** |
| ΔL assieme tra le facce dei perni (µm) | — | **383,425** |
| Massimo spostamento radiale (µm) | 23,119 | **23,052** |

Il gap massimo del full cade alla faccia superiore del fuel, **z = 355,600 mm**. Il grafico mostra quattro tracce termiche del full e l’asse del fuel nell’active-only archiviato. Nel full le facce del fuel scendono a **317,687 K** e **317,581 K**, mentre nell’archivio adiabatico sono a circa **409 K**. [Profili T(z)](axial_temperature.pdf) · [Valori numerici](reference_profiles.json) · [Metriche](reference_results.json)

**Conduttanza e unità.** I valori sono circa **1407 e 1442 W/(m² K)**, nell’ordine di 10³ W/(m² K). Qui e nel report precedente sono scritti senza separatore delle migliaia per evitare ambiguità. Il valore della legge del gas è riferito alla superficie del fuel e Z3ST applica il rapporto di area sull’altra faccia.

## Effetto netto delle regioni terminali

Il segmento di controllo usa le stesse celle attive del full nominale e gli stessi vettori DG0 di q‴ e FIMA, verificati per uguaglianza. Mantiene facce assiali adiabatiche e riferimenti assiali indipendenti di fuel e tubo, come nell’active-only verificato. La differenza full meno segmento misura quindi l’introduzione delle regioni terminali **insieme ai percorsi di calore e carico che esse introducono**.

| Metrica | Full meno segmento a mesh attiva uguale |
|---|---:|
| Tmax | **−2,696 K** |
| Conduttanza del gap | **+35,112 W/(m² K)** |
| Gap minimo | **−4,668 µm** |
| Gap medio | **−3,856 µm** |
| ΔL fuel | **−37,086 µm** |
| ΔL tubo sulla stessa lunghezza attiva | **+281,851 µm** |
| Massimo spostamento radiale | **−0,067 µm** |

Il full trasferisce circa **247 W** fuori dall’attivo per via assiale. Nel controllo precedente con la stessa conduttanza imposta su entrambi i domini, aggiungere i terminali cambiava il Tmax di appena **−0,00016 K**, pur raffreddando molto le facce. Con la legge del gas attiva, il gap medio più piccolo aumenta h e produce quasi tutta la riduzione di picco. Il confronto diretto con l’archivio dà **−2,689 K**, includendo lo scarto residuo di mesh e replay. L’aumento di ΔL del tubo a parità di lunghezza di misura quantifica il trasferimento di carico dovuto alla pila solidale del prototipo. [Attribuzione termica a h uguale](../../../../verification/fuel_element/fe101_full_2D_thermal_controls/THERMAL_COMPARISON_REPORT.md)

## Tensioni e sensibilità numerica

I valori sono massimi von Mises per cella. L’interno attivo esclude una fila di celle a ogni estremità.

| Regione (MPa) | Active-only archiviato | Full nominale | Full raffinato |
|---|---:|---:|---:|
| Fuel, massimo globale | 26,054 | **24,140** | 25,063 |
| Fuel, interno attivo | — | 24,140 | 25,063 |
| Fuel, file terminali | — | 13,303 | 16,321 |
| Clad Al, interno attivo | — | **55,655** | 55,986 |
| Al, massimo globale | 0,554 | **87,063** | 107,784 |

Il massimo globale dell’alluminio cade al bordo superiore del gap, presso il disco Sm, a **r = 17,975 mm** e **z = 355,925 mm** sulla mesh nominale. Raffinando la mesh cresce da **87,063 a 107,784 MPa**. È un picco dipendente dalla mesh e dalle giunzioni solidali. Anche l’aumento di stress del clad interno rispetto all’archivio riflette il carico imposto dalla pila nel prototipo. Il Tmax cambia di **−0,378 K** col raffinamento e i tre allungamenti principali cambiano di meno di **0,17 µm**.

I tre solve convergono. Il trasferimento conserva potenza, inventario iniziale e fissioni cumulative entro le tolleranze numeriche. Sorgente e FIMA sono nulle fuori dal fuel. [Dati e verifiche](reference_results.json)
