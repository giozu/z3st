# Full-FE101 2D — verifica del coupling a 3.500 h

## Risultato numericamente verificato

Sono convergenti i tre solve stazionari sulla stessa mesh nominale da 1.942 quadrilateri. Il sottodominio del fuel contiene 720 celle rettangolari. Si conserva la trasformazione già verificata, con origine assiale a 10,20 cm nel sistema OpenMC, corrispondente a z = 0 nel modello strutturale. Gli adapter esistenti selezionano solo il tag fuel e usano le sovrapposizioni di volume cilindrico. Lo snapshot di 3.500 h è lo stato archiviato FE101. Il confronto riguarda la metodologia di trasferimento e non ricostruisce il FE critico del core 2013. [Sorgente e hash](postprocessing/comparison.json)

- **Potenza.** Il target OpenMC è **5.265,814464 W**. L’integrale FE in B e C differisce dal target di meno di **5 × 10⁻¹² W**. La copertura massima relativa dei volumi sorgente è entro **9,4 × 10⁻¹⁵**. Lo sbilancio energetico assoluto è inferiore a **1,7 × 10⁻⁵ W** in tutti gli stati.
- **FIMA.** In C, il trasferimento conserva separatamente **1,40198669668905 × 10²⁵** atomi iniziali e **2,14589279442274 × 10²¹** fissioni cumulative, con errore relativo inferiore a **3 × 10⁻¹⁵**. La media pesata sugli atomi iniziali vale **1,53061 × 10⁻⁴**. Il coefficiente FIMA massimo vale **2,23997 × 10⁻⁴**. Il replay sulla mesh attiva originale riproduce i campi q‴ e FIMA archiviati, cella per cella, entro la tolleranza relativa di **10⁻¹¹**.
- **Confinamento.** La sorgente termica è esattamente zero in grafite, dischi Sm e alluminio, che comprende tubo, chiusure e perni. In C sono esattamente zero nelle stesse regioni la FIMA, il coefficiente potenziale di swelling e le densità trasferite. A e B non istanziano il campo FIMA. B e C usano coefficienti q‴ identici cella per cella, e i campi termici concordano su tutti i nodi entro **1 µK**.
- **Controlli sui campi.** A riproduce Tmax e i tre allungamenti del prototipo verificato. Il gap è positivo su tutto l’attivo in ogni stato. I profili sono letti sulle facce della mesh e le medie di sezione di spostamento usano il peso **2πr ds**.

## Risultato del modello

Quote nel riferimento della mesh indeformata. L’origine è il fondo del fuel attivo. I massimi radiali sono in valore assoluto.

| Grandezza | A uniforme | B q‴ nativo | C q‴ e FIMA | B−A | C−B |
|---|---:|---:|---:|---:|---:|
| Potenza (W) | 3.122,168 | 5.265,814 | 5.265,814 | +2.143,646 | 0 |
| Tmax (K) | 409,542 | 520,448 | 520,448 | +110,907 | 0 |
| Tmax nel fuel, (r, z) (mm) | (0; 177,800) | (0; 189,653) | (0; 189,653) | | |
| Gap minimo (µm) | 117,981 | 103,768 | 99,469 | −14,213 | −4,299 |
| z del gap minimo (mm) | 177,800 | 189,653 | 189,653 | +11,853 | 0 |
| Gap medio (µm) | 118,839 | 109,142 | 105,558 | −9,697 | −3,585 |
| Gap massimo (µm) | 129,982 | 129,942 | 129,895 | −0,040 | −0,047 |
| ΔL fuel (µm) | 215,791 | 353,582 | 405,022 | +137,791 | +51,440 |
| ΔL tubo (µm) | 236,904 | 374,614 | 426,117 | +137,710 | +51,503 |
| ΔL assieme (µm) | 259,098 | 396,808 | 448,311 | +137,710 | +51,503 |
| Spostamento radiale massimo (µm) | 12,336 | 24,316 | 27,738 | +11,980 | +3,422 |

**B−A.** La potenza cresce del **68,66%** e cambia forma. La sorgente nativa mostra un massimo nella parte centrale dell’attivo. Per separare l’effetto della forma sul Tmax si riscalda la soluzione uniforme A in proporzione alla potenza, applicando il fattore **1,68659** a **T − 300 K**. È la soluzione uniforme a pari potenza del problema termico lineare del prototipo. Il suo Tmax è **484,752 K**, quindi **+75,210 K** da potenza totale e **+35,696 K** da forma spaziale. I valori meccanici B−A riportano la risposta combinata ai due cambiamenti.

**C−B.** Questo confronto isola lo swelling alla stessa potenza e allo stesso campo termico. Il fuel si allunga di **51,440 µm** in più e il gap minimo si riduce di **4,299 µm**. La crescita quasi uguale del tubo e dell’assieme riflette il percorso di carico imposto dalle interfacce solidali. Il gap minimo di C resta a **99,469 µm**, senza chiusura geometrica.

| Von Mises max per cella (MPa) | A | B | C |
|---|---:|---:|---:|
| Fuel, interno attivo e massimo globale | 16,114 | 30,822 | 25,734 |
| Fuel, prima e ultima fila attiva | 11,545 | 15,244 | 15,017 |
| Clad Al, interno attivo | 31,145 | 58,043 | 68,415 |
| Al, massimo terminale e globale | 57,232 | 91,289 | 104,276 |

L’interno attivo esclude una fila di celle a ciascuna estremità. I massimi terminali dell’alluminio sono tutti presso il bordo del gap al disco Sm superiore, con centro cella a **r = 17,975 mm**, **z = 355,925 mm**. Sono picchi mesh-sensitive già individuati nel prototipo e vanno interpretati come risposta discreta delle giunzioni idealizzate. Nell’interno attivo, C−B riduce il massimo nel fuel di **5,088 MPa** e aumenta quello del tubo di **10,372 MPa**, coerentemente con una redistribuzione delle tensioni nel modello solidale.

[Profili q‴, T, gap e spostamento · PDF](postprocessing/axial_comparison.pdf) · [PNG](postprocessing/axial_comparison.png) · [Dati assiali, incluse quattro tracce termiche](postprocessing/profiles.json)

## Confronto con il caso nativo sul solo attivo

La potenza integrata coincide con quella dell’archivio e il replay dei campi sorgente passa. Lo stato C riproduce la posizione del Tmax e del gap minimo, entrambi a **z = 189,653 mm**. Sul solo attivo archiviato si hanno **483,863 K**, **109,912 µm** di gap minimo e **377,347 µm** di ΔL fuel. Il full restituisce **+36,585 K**, **−10,443 µm** di gap minimo e **+27,675 µm** di ΔL fuel rispetto a quei valori.

Il profilo differisce soprattutto alle facce del fuel. Nel full l’asse si raffredda a **319,365 K** e **319,269 K** per la dispersione verso le regioni terminali. Nell’archivio le facce adiabatiche sono a circa **409 K**. Al centro, le differenze includono il gap termico e la conducibilità del fuel congelati nel full, mentre il riferimento usa le leggi termiche dipendenti dallo stato. È compatibilità di sorgente e posizione dei massimi, con differenze di campo documentate. La misura del tubo nel full abbraccia inoltre regioni oltre l’attivo.

## Assunzioni del prototipo full-FE

Si mantengono le proprietà termoelastiche del prototipo, le interfacce solidali della pila, le proprietà surrogate di grafite e dischi Sm, l’appoggio assiale al perno inferiore e la parete bagnata a 300 K. Il gap radiale usa una conduttanza fissa, senza contatto meccanico e senza feedback termico dalla deformazione. L’uguaglianza termica B–C deriva da questa scelta. Le tensioni terminali e l’allungamento dell’assieme dipendono da appoggi e unioni idealizzati. [Geometria, assunzioni e verifica di mesh del prototipo](../../../regression/fe101/archive/uniform/FULL_FE101_PROTOTYPE_REPORT.md)
