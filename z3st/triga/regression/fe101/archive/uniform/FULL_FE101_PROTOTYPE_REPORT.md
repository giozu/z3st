# FE101 completo 2D — verifica di fattibilità

Quattro stati stazionari sono stati risolti con Z3ST. Il prototipo comprende il tratto attivo, la pila terminale, la guaina, le chiusure e i perni nominali del CSG OpenMC. Rappresenta un assieme idealizzato con interfacce solidali. I risultati quantificano la risposta di questa configurazione e servono a verificare la fattibilità numerica.

## A. Geometria e dati dal repository

Si usa il riferimento `z = (z_OpenMC[cm] − 10,20)/100` in metri. Le quote terminali sono quelle del modello neutronico del core 1965. [Piani OpenMC](../../../../verification/neutronics/fe101_geometry_static/source_model.py#L186) · [Piano griglia](../../../../verification/neutronics/fe101_geometry_static/source_model.py#L324) · [Celle FE101](../../../../verification/neutronics/fe101_geometry_static/source_model.py#L365) · [Variante B1 con gap attivo](../../../../verification/neutronics/fe101_geometry_static/prepare.py#L39)

| Regione | Quota assiale locale (mm) | Raggio o sezione |
|---|---:|---|
| Perno inferiore | −152,5 a −114,7 | 3,95 mm |
| Chiusura inferiore | −114,7 a −102,0 | Disco da 18,800 mm di raggio |
| Grafite inferiore | −102,0 a −1,3 | 17,910 mm |
| Disco Sm inferiore | −1,3 a 0 | 17,910 mm |
| Fuel attivo | 0 a 355,6 | 17,910 mm |
| Disco Sm superiore | 355,6 a 356,9 | 17,910 mm |
| Grafite superiore | 356,9 a 456,3 | 17,910 mm |
| Chiusura superiore | 456,3 a 469,0 | Disco da 18,800 mm di raggio |
| Perno superiore | 469,0 a 540,6 | 3,95 mm |
| Tubo continuo | −102,0 a 456,3 | Raggio esterno 18,800 mm. Raggio interno 18,040 mm nell’attivo, 17,910 mm altrove. |

La lunghezza tra le facce dei perni nel CSG è **693,1 mm**. L’estremo inferiore coincide con il piano superiore della griglia, come nella cella OpenMC. Il tubo misura **558,3 mm**, dalle facce interne delle due chiusure. Nel tratto attivo il gap radiale iniziale è **130 µm**. I perni sono cilindri equivalenti e il segmento sotto il piano griglia resta fuori dal modello.

L’alluminio 1100 e le costanti elastiche e di dilatazione del fuel vengono dalle schede verificate. La sorgente uniforme riprende la Fase 1 a **8.780 W/m**, pari a **3.122,168 W** sul tratto attivo. Il runner assegna la sorgente per cella affinché resti esattamente confinata al fuel. [Scheda fuel verificata](../../../../verification/coupling/fe101_native_power/runs/full_native/fuel.yaml) · [Scheda clad verificata](../../../../verification/coupling/fe101_native_power/runs/full_native/clad.yaml) · [Baseline Fase 1](../../../../verification/coupling/fe101_native_fima/runs/baseline_no_swelling/input.yaml)

## B. Assunzioni del prototipo

- **Interfacce.** Fuel, dischi e grafite condividono i nodi sulle facce assiali. La pila passiva condivide i nodi con il tubo dove il CSG fa coincidere i raggi. Tubo, chiusure e perni formano un unico corpo in alluminio. Queste interfacce impongono continuità di temperatura e spostamento e trasmettono carico anche in trazione. È una scelta di fattibilità che rende esplicito il percorso di carico e rimuove il moto rigido indipendente della pila. La parete radiale del fuel si espande nel gap aperto con scambio termico Robin. Le spalle interne del gap sono adiabatiche. Il gap deformato è una diagnostica. Il solve usa una conduttanza fissa He di **1.100,625 W/(m² K)**, derivata dalla legge del caso verificato a 300 K sul gap a freddo. [Modello di conduttanza Z3ST](../../../../../models/gap_model.py#L19)
- **Vincoli.** Sull’asse `u_r = 0`. Sulla faccia del perno inferiore al piano griglia si impone `u_z = 0`, con scorrimento radiale libero. Le altre superfici esterne sono meccanicamente libere. La parete bagnata, le facce esposte delle chiusure e il terminale superiore sono a 300 K. La faccia di appoggio inferiore è termicamente isolata.
- **Leggi e materiali.** Elasticità lineare isotropa e termica stazionaria a proprietà costanti. Per il fuel si usa 18,228225 W/(m K), dalla correlazione Z3ST a 300 K. Per la grafite si adottano modulo elastico, conducibilità e dilatazione di AXF-5Q e un coefficiente di Poisson di 0,20 come valore tipico per grafite non irradiata. Per i dischi Sm si usa l’allumina AD-94 come surrogato termoelastico della matrice Al/O della composizione OpenMC. Le densità di grafite e dischi sono quelle delle celle OpenMC. La capacità termica serve alla scheda e non contribuisce alla soluzione stazionaria. Swelling, danno da irraggiamento, redistribuzione di idrogeno e campi nativi OpenMC sono esclusi. [Correlazioni del fuel](../../../../../materials/fuel_thermal.py#L38) · [Scheda Entegris AXF-5Q](https://poco.entegris.com/content/dam/shared-product-assets/specialty-shared/datasheet-premium-carbon-materials-10991.pdf#page=3) · [Rapporto DOE sulla grafite](https://www.osti.gov/servlets/purl/1509562#page=8) · [Scheda CoorsTek AD-94](https://www.coorstek.com/media/9268/advanced-alumina-01023-l-jp.pdf#page=2)

## C. Dati ancora necessari per il modello fisico

Servono i disegni o le misure del tubo, delle sedi, delle testate e degli appoggi reali. In particolare occorrono i giochi radiali fuori dall’attivo, i giochi assiali e il precarico della pila, le giunzioni con trasferimento di carico, l’area portante inferiore, la geometria dei perni vicino alle griglie ed eventuali ritegni superiori. Servono inoltre grado e proprietà di grafite e dischi Sm, conduttanze di interfaccia e condizioni termiche dell’acqua. Questi dati determinano se le interfacce possono scorrere o separarsi, quali superfici portano carico e dove le tensioni locali hanno significato fisico.

## Risultati

`ΔL` è la media di `u_z` in sommità meno la media al fondo, entrambe pesate con il peso assialsimmetrico `2πr ds` sulla mesh di riferimento. Le misure usano le facce del fuel attivo, le sezioni anulari del tubo alle giunzioni con le chiusure e le due facce terminali dei perni. Nelle sezioni interne si usa la traccia condivisa del campo continuo. I massimi di spostamento sono in valore assoluto. [Dati completi](results.json)

| Metrica | Full nominale | Full raffinato | Controllo attivo |
|---|---:|---:|---:|
| Quadrilateri | 1.942 | 7.768 | 900 |
| Tmax (K) | 409,542 | 409,498 | 409,542 |
| ΔL fuel (µm) | 215,791 | 216,396 | 241,853 |
| ΔL cladding (µm) | 236,904 | 237,245 | 58,571 |
| ΔL assieme (µm) | 259,098 | 259,403 | — |
| Spostamento assiale massimo (µm) | 259,098 | 259,403 | 243,541 |
| Spostamento radiale massimo (µm) | 12,336 | 12,337 | 12,655 |
| Gap deformato minimo (µm) | 117,981 | 117,982 | 120,320 |
| Potenza rimossa al contorno (W) | 3.122,167987 | 3.122,167984 | 3.122,167986 |
| Tempo della chiamata al solver, cache JIT già disponibile (s) | 0,77 | 2,51 | 0,37 |

| Von Mises massimo per cella (MPa) | Full nominale | Full raffinato | Controllo attivo |
|---|---:|---:|---:|
| Fuel | 16,114 | 16,220 | 17,020 |
| Alluminio, incluse chiusure e perni | 57,232 | 68,604 | 0,269 |
| Grafite surrogata | 0,715 | 1,297 | — |
| Dischi Sm surrogati | 36,216 | 49,875 | — |

**Mesh, convergenza e bilancio.** I Jacobiani minimi sono positivi. Il full forma un solo componente meccanico connesso per facce. I tre stati a potenza nominale convergono in 14 iterazioni ciascuno, con tolleranza relativa staggered di 10⁻⁹. La potenza integrata nelle regioni passive è zero. Con la somma delle reazioni termiche discrete sui gradi di libertà a temperatura imposta, lo sbilancio del full nominale è 1,34 × 10⁻⁵ W in valore assoluto, pari a circa 4,3 × 10⁻⁹ della potenza. Circa **2.895,22 W** attraversano il gap radiale e i rimanenti **226,95 W** seguono il percorso assiale verso le regioni terminali.

**Vincoli e continuità.** Gli spostamenti prescritti all’asse e all’appoggio sono zero nei campi salvati. Lo stato a 293,15 K e potenza nulla converge in un’iterazione, con `max(abs`u_z`) < 10⁻¹⁷ m`. Nel full nominale le 168 facce delle interfacce solidali tra materiali sono condivise e temperatura e spostamento hanno un’unica traccia. Attraverso il gap, che ha due superfici distinte, il salto termico a metà altezza è **70,889 K**. Con il raffinamento, tutti e tre gli allungamenti cambiano meno di **0,61 µm**. I picchi di stress in alluminio, grafite e dischi crescono sensibilmente con la risoluzione e risentono di spigoli e vincoli solidali. Sono risultati per la mesh indicata e il materiale surrogato.

**Confronto con l’attivo verificato.** Lo snapshot di Fase 1 senza swelling, a 8.780 W/m, riporta **398,831 K**, **217,054 µm** di ΔL fuel e **58,571 µm** di ΔL clad. Il segmento di controllo usa le stesse costanti termiche del full e ripristina le estremità adiabatiche e i due riferimenti assiali indipendenti. Il suo Tmax di **409,542 K** è entro **0,061 K** dalla soluzione cilindrica analitica (**409,481 K**). Lo scarto di **10,711 K** rispetto all’archivio è associato alle due semplificazioni termiche del prototipo. Il salto attraverso il gap aumenta di circa 9 K quando si congela la conduttanza, e la conducibilità del fuel congelata a 300 K aumenta la caduta interna. [Diagnostica archiviata Fase 1](../../../../verification/coupling/fe101_native_fima/runs/baseline_no_swelling/output/diagnostic_history.jsonl)

Con le proprietà termiche a parità di modello, a metà altezza il full differisce dal controllo di **0,00035 K** sull’asse e **0,155 µm** nello spostamento radiale della superficie del fuel. Alle facce del fuel la temperatura sull’asse scende a circa **316,5 K** per la conduzione assiale nel prototipo. Il fuel si allunga **26,06 µm** in meno del controllo. La vicinanza del suo ΔL al dato archiviato comprende effetti termici e di vincolo che si compensano. Il maggior allungamento del tubo include **202,7 mm** di tubo fuori dall’attivo e la trasmissione di carico imposta alle regioni solidali. La risposta locale a metà altezza riproduce il segmento equivalente, mentre l’allungamento dell’assieme e gli stress terminali dipendono dalle assunzioni del prototipo.
