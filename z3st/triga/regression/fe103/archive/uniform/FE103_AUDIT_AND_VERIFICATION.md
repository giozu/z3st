# FE103 Pavia — audit e verifica termoelastica

Il baseline termoelastico adotta le quote nominali della Fig. 2.6 di Chiesa tra le due punte. Il piano griglia del CSG resta il riferimento di appoggio. La tabella distingue le quote nominali del disegno dalle semplificazioni del modello OpenMC e dal precedente prototipo.

## Geometria e provenienza

| Dato | Baseline meccanica | CSG e precedente prototipo |
|---|---|---|
| Fuel e barra Zr | **Documentato**, attivo **381,0 mm**, OD fuel **36,40 mm**, diametro Zr **5,70 mm**. | Stessi raggi e lunghezza. |
| Guaina SS304 | **Documentato**, OD **37,60 mm** e parete **0,51 mm**. **Derivato**, ID **36,58 mm**. | Il CSG fa coincidere ID e OD fuel e risolve una parete efficace da **0,60 mm**. Il precedente prototipo meccanico usava già 0,51 mm. |
| Gap radiale | **Derivato**, **90 µm** da (36,58 − 36,40)/2. **Assunto** uniforme attorno a fuel e grafite nel modello. | Il CSG non risolve il gioco. I 90 µm sono nominali e dalle quote di Chiesa non si ricavano una misura del singolo FE103 o una sua tolleranza. |
| Riflettori | **Documentato**, **88,1 mm** inferiore e **87,4 mm** superiore. Raggio **18,20 mm** dal CSG, mantenuto per il rilievo radiale dei riflettori. | Stesse lunghezze e raggio. |
| Vano sopra la grafite | **Documentato**, **3,0 mm**, da z = **468,4** a **471,4 mm** nel riferimento con origine al fondo del fuel. | Il CSG e il primo prototipo inglobano il vano nella chiusura. |
| Chiusure | **Documentato**, **13,9 mm** inferiore e **13,6 mm** superiore. Dischi assialsimmetrici idealizzati. | 13,9 mm inferiore e **16,6 mm** di regione superiore piena. |
| Perni | **Documentato**, diametro equivalente **7,90 mm**, inferiore **62,0 mm**, superiore **71,6 mm**. | Il perno inferiore è troncato al piano griglia e misura **36,6 mm**. Il perno superiore coincide. |
| Lunghezza punta–punta | **Derivato** dalle quote assiali della figura, **720,6 mm**. | **695,2 mm** dal piano griglia alla punta. Il modello aggiornato conserva **695,2 mm** sopra quel piano e aggiunge **25,4 mm** sotto di esso. |

La chiusura superiore e lo spazio libero sommano **16,6 mm** anche nel baseline aggiornato. La punta superiore è quindi alla stessa quota del CSG. Il fuel FE103 ha **25,4 mm** di attivo in più del FE101, una barra centrale Zr, **H/Zr ≈ 1,6**, guaina inox e nessun disco Sm. [Chiesa, Fig. 2.6, p. 43](https://tesidottorato.depositolegale.it/bitstream/20.500.14242/106858/4/Phd_unimib_073111.pdf#page=49) · [AISI 304 a Pavia](https://re.public.polimi.it/retrieve/e74945fe-3cf0-4374-b777-7a05b9b376ae/1-s2.0-S0306454924001981-main.pdf#page=3) · [Piani e raggi CSG](../../../../verification/neutronics/fe101_geometry_static/source_model.py#L203) · [Celle FE103](../../../../verification/neutronics/fe101_geometry_static/source_model.py#L480) · [Riferimento FE101](../../../fe101/archive/uniform/FULL_FE101_PROTOTYPE_REPORT.md)

## Materiali e affidabilità

Valori riportati nelle [schede materiali FE103](../../). E in GPa, α in 10⁻⁶ K⁻¹, k in W/(m K), cp in J/(kg K) e ρ in kg/m³.

| Materiale e scheda disponibile | E | ν | α | k | cp | ρ | Fonte e affidabilità per il prototipo |
|---|---:|---:|---:|---:|---:|---:|---|
| U–ZrH₁.₆, scheda FE103 locale | 130 | 0,32 | 16,28 | 18 | 322 | 5950 | La scheda deriva E, ν e k dalla tabella Simnad–Konings citata, e α e cp dalle correlazioni valutate a 600 K. ρ da Fuel103 OpenMC. Affidabilità media per il benchmark. La costante α a 600 K introduce incertezza sulla dilatazione a circa 300–326 K. |
| SS304, scheda FE103 locale | 193 | 0,30 | 16 | 16 | 500 | 8030 | Tipo AISI 304 documentato a Pavia. La scheda usa valori generici 304/316, senza dipendenze in temperatura, e ρ dalla scheda OpenMC. Affidabilità media per materiale fresco nel modesto intervallo termico. |
| Zr, nessuna scheda di Zr metallico pronta | 95,89 | 0,35 | 5,841 | 23,11 | 293,3 | 6520 | Tabella INL per Zr commerciale grado 702, valori elastici e termici a circa 21–25 °C. La tabella pubblica valori in temperatura, ma qui si usano costanti. ρ da OpenMC. Affidabilità media come surrogato, con grado e stato metallurgico della barra effettiva da confermare. |
| Grafite, scheda surrogata già disponibile | 11 | 0,20 | 7,9 | 95 | 710 | 1675 | E, k e α da AXF-5Q, ν tipico per grafite non irradiata, cp indicativo come nella scheda FE101, ρ da OpenMC. Affidabilità limitata per la grafite effettiva di Pavia. |

Il modello è stazionario e cp non influenza la soluzione. Le correlazioni per Zr puro e il decadimento di E con T nella tabella del grado 702 diventano rilevanti a temperature maggiori. [Scheda fuel FE103](../../../../studies/triga_pin/fuel.yaml) · [Scheda clad FE103](../../../../studies/triga_pin/clad.yaml) · [Compendio IAEA, appendice I-7](https://www-pub.iaea.org/MTCD/Publications/PDF/te_643v1_prn.pdf#page=91) · [Zr-702, tabella A.2](https://inldigitallibrary.inl.gov/content/uploads/50/2026/04/6339807.pdf#page=16) · [Correlazioni Zr puro, INL](https://inldigitallibrary.inl.gov/sites/sti/sti/Sort_26794.pdf#page=25) · [Grafite AXF-5Q, Entegris](https://poco.entegris.com/content/dam/shared-product-assets/specialty-shared/datasheet-premium-carbon-materials-10991.pdf#page=3) · [Rapporto DOE sulla grafite](https://www.osti.gov/servlets/purl/1509562#page=8)

## Modello e verifica

Il confronto usa gli stessi materiali, vincoli d’asse, sorgente uniforme da **1000 W** nel solo fuel, parete esterna bagnata a **300 K** e Robin radiale da **1589,792 W/(m² K)** del prototipo precedente. Si conserva lo stesso appoggio u_z = 0 al piano griglia, ora sezione interna del perno. Il tratto aggiunto sotto griglia è adiabatico e scarico. La punta inferiore può spostarsi al di sotto del piano vincolato.

Il vano superiore è **non meshato**, delimitato dal tubo e dalle due facce separate di grafite e chiusura. Le sue superfici sono libere da trazioni e adiabatiche. È una semplificazione esplicita, adottata in assenza di dati sul gas, sulla pressione e sul dettaglio interno della chiusura. Il calore nel vano, anche per irraggiamento, è trascurato. Il gap radiale attorno a fuel e grafite conserva il precedente accoppiamento Robin. Si mantengono le interfacce solidali tra barra, fuel e riflettori e l’appoggio solidale inferiore. Il nuovo vano rimuove il collegamento solidale superiore tra grafite e chiusura. I materiali e i parametri del gap radiale non sono stati ricalibrati.

| Metrica | Prototipo precedente | Chiesa nominale | Chiesa raffinato |
|---|---:|---:|---:|
| Quadrilateri | 2328 | 2370 | 9480 |
| Tmax (K) | 325,683 | **325,683** | 325,679 |
| (r, z) al Tmax (mm) | (2,850; 190,500) | **(2,850; 190,500)** | (2,850; 190,500) |
| Gap min / medio / max (µm) | 83,205 / 83,496 / 87,429 | **84,069 / 84,360 / 88,331** | 84,069 / 84,355 / 88,107 |
| ΔL fuel (µm) | 158,156 | **162,867** | 162,985 |
| ΔL tubo tra chiusure (µm) | 143,410 | **63,497** | 63,494 |
| ΔL assieme tra estremità modellate (µm) | 159,449 | **81,261** | 81,255 |
| Massimo spostamento radiale assoluto (µm) | 8,112 | **8,040** | 8,040 |
| Von Mises massimo fuel / clad (MPa) | 50,018 / 28,544 | **49,768 / 1,535** | 52,750 / 1,799 |

Il gap radiale minimo resta all’altezza **z = 190,500 mm**. Il vano superiore resta aperto con **2,890 mm** di separazione assiale minima nel caso nominale. Entrambe le mesh hanno Jacobiani positivi e un unico componente connesso per facce. I due stati riscaldati convergono in 19 iterazioni. Gli sbilanci energetici assoluti sono **2,614 × 10⁻⁶ W** sul nominale e **2,618 × 10⁻⁶ W** sul raffinato, su 1000 W. Il controllo freddo converge in un’iterazione a **293,15 K**, con spostamento massimo dell’ordine di **10⁻¹⁷ m** e flusso netto al contorno dell’ordine di **10⁻⁹ W**. [Profili assiali](axial_profiles.pdf) · [Risultati completi](results.json)

### Confronto a sezioni di misura identiche

La riga ΔL tubo della tabella comprende 3 mm in più nel nuovo caso e la riga ΔL assieme include i 25,4 mm aggiunti sotto griglia. Per isolare il cambiamento della risposta, ho ricalcolato ΔL sulle **sezioni del vecchio prototipo**, con medie di u_z pesate con 2πr. Sul tubo, la nuova misura sulle vecchie sezioni è **63,168 µm**, con **−80,242 µm** di differenza. Per l’assieme tra piano griglia e punta superiore vale **78,477 µm**, con **−80,972 µm**. I 25,4 mm sotto griglia aggiungono **2,784 µm** alla misura punta–punta. Il fuel, con sezioni immutate, cresce di **+4,711 µm**.

Nel confronto nominale il gap min/medio/max cresce rispettivamente di **+0,864 / +0,865 / +0,902 µm**, il massimo radiale cala di **0,072 µm** e Tmax cambia di meno di **10⁻⁶ K**. Il von Mises massimo nel fuel cala di **0,250 MPa** e quello della guaina di **27,010 MPa**. Lo spazio libero consente alla pila di espandersi senza azionare la chiusura superiore. Il calo di tensione del tubo è quindi una conseguenza della correzione geometrica e della rimozione del vincolo superiore, che sono inseparabili in questo confronto. Il valore resta condizionato dall’idealizzazione del vano adiabatico. [Confronto numerico e misure omologhe](geometry_comparison.json)

### Sensibilità dei picchi terminali

Le bande terminali includono le zone oltre l’attivo e i primi **10,583 mm** di attivo da ciascuna faccia, con la stessa estensione fisica per entrambe le mesh. Sono confrontati i massimi von Mises per cella.

| Banda (MPa) | Chiesa nominale | Chiesa raffinato |
|---|---:|---:|
| Fuel, estremità inferiore | 28,805 | 34,946 |
| Fuel, estremità superiore | 28,818 | 34,953 |
| SS304, zona inferiore | 1,535 | 1,799 |
| SS304, zona superiore | 0,694 | 0,926 |

I picchi terminali nel fuel crescono di circa **21%**. I massimi SS304 crescono di circa **17%** in basso e **33%** in alto. Il massimo globale SS304 è presso la giunzione inferiore tubo–chiusura. Questi massimi restano dipendenti dalla discretizzazione e dalle interfacce idealizzate. Sul raffinamento, Tmax varia di **−0,0040 K** e i tre allungamenti principali variano di meno di **0,12 µm**.

## Prima di accoppiare OpenMC

- **Fonte già in repository.** Lo screening 2013 conserva stato OpenMC di produzione e manifest con domini FE103 **3 radiali × 10 assiali**, heating-local e fissioni statiche. Il manifest di B1, seriale **10901**, conferma raggio Zr 0,285 cm, raggio fuel 1,82 cm e piani 8,81–46,91 cm. Il profilo a 35 punti della scheda di studio fornisce solo una forma assiale normalizzata. [Manifest dello screening](../../../../verification/neutronics/fe_position_screening_2013/production_run/manifest.json) · [Definizione dei tally](../../../../verification/neutronics/fe_position_screening_2013/REPORT_METHOD.md)
- **Dati esterni locali.** Sono presenti due HDF5 FE103 B1 di depletion nella cartella utente. I metadati mostrano un solo materiale in ciascun file. Il file lungo arriva a **4290 h** di tempo OpenMC, il controllo breve a 1 h. Questi file contengono inventari; dai soli HDF5 non si ricava un campo FIMA radiale–assiale.
- **Trasferimento futuro.** Estrarre potenza depositata per bin e posizione con la normalizzazione verificata. Per la FIMA servono inventario iniziale e fissioni cumulative per gli stessi domini anulari. Con origine a z_OpenMC = 8,81 cm, i pesi di overlap vanno calcolati sui volumi del solo tag fuel, escludendo barra, guaina e grafite. Controllare integrali, corrispondenza del seriale e incertezza dei tally prima dell’uso.
- **Dati costruttivi da confermare.** Gioco a freddo fuel–tubo e fuel–Zr, tolleranze, giochi assiali, tipo e stato del gas, finitura e resistenza termica delle interfacce, dettaglio delle sedi e contatto effettivo del perno nella griglia, proprietà dei materiali effettivi e condizioni locali del refrigerante. Sono necessari per passare dalla fattibilità termoelastica a una previsione riferita a un elemento reale.
