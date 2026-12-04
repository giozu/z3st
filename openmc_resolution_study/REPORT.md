# Fase 2 · Risoluzione assiale dei tally e statistica Monte Carlo

## Riferimenti, piano e controlli

Il confronto riguarda FE101 B1 nella configurazione 1965 a 3500 h e FE103 B1 seriale 10901 dello screening statico 2013. Si aggiunge solo un tally locale `heating-local` track-length su una griglia cilindrica. Ogni bin assiale originale è diviso in due, mantenendo frontiere radiali, coordinate globali, geometria CSG, materiali e potenza di normalizzazione del core (250 kW). I tally originali sono raccolti anche nel pilot, così che il confronto appaiato tra mappa grossolana e fine usi le stesse histories.

| Caso | Tally archivio → pilot | Particelle per batch | Batch inattivi + attivi A | Histories attive / totali A | Errore heating-local archiviato, min / media / max | Tempo archivio |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| FE101 | 10×10 → 10×20 | 40.000 | 15 + 25 | 1,0 M / 1,6 M | 1,730 / 3,542 / 6,315% | 311,17 s al passo finale |
| FE103 | 3×10 → 3×20 | 10.000 | 50 + 350 | 3,5 M / 4,0 M | 1,328 / 1,849 / 2,731% | 363,89 s, 8 thread |

Opzione **A** usa lo stesso numero di histories del riferimento. L’opzione **B** predisposta raddoppia i batch attivi e mantiene fissi particelle per batch e batch inattivi. FE101 usa 15 + 50 batch, 2,0 M histories attive e 2,6 M totali. FE103 usa 50 + 700, 7,0 M attive e 7,5 M totali. Il rapporto del numero totale di histories B/A è 1,625 e 1,875 rispettivamente. Questi rapporti danno l’ordine di grandezza del costo senza correzioni per inizializzazione, tally aggiuntivo o contesa CPU.

Per FE101 i materiali depletabili sono ricostruiti dallo snapshot finale con le densità atomiche positive per i nuclidi presenti nella stessa libreria neutronica. Gli altri materiali, la geometria e i parametri del trasporto provengono dagli XML archiviati. Lo statepoint finale del riferimento non contiene il banco sorgente, quindi il pilot parte dalla sorgente iniziale delle impostazioni originali e ripete i batch inattivi. Il confronto con k-eff e con il tally grossolano archiviato quantifica il riscontro del trasporto riavviato. La FIMA resta il DG0 ottenuto dalla storia FE101 10×10, dal medesimo snapshot a 3500 h. Nessuna nuova depletion è stata avviata.

Per FE103 il nuovo modello parte dall’XML della produzione 2013 verificato contro l’hash del manifest. Usa la stessa libreria, lo stesso seed e le stesse condizioni di trasporto. Il filtro del tally fine limita la misura al fuel B1. FE101 usa un filtro sui 100 materiali di depletion B1 oltre alla mesh. Per ciascun bin fine si verifica che il contributo appartenga soltanto al materiale del bin padre. FE103 usa il singolo materiale associato al fuel B1.

Il riferimento per Z3ST è la **stessa mesh della Fase 1 in tutte le solve di ciascun elemento**, FE101 intermedia da 1426 celle e FE103 coarse da 1188 celle, verificata con SHA-256. Si usa il medesimo overlap di volumi cilindrici del coupling precedente, con sorgente DG0 limitata al fuel. I watt OpenMC si ottengono come prodotto di 250 kW per il rapporto heating locale/globale. Il bilancio di mapping usa questi watt, senza riscalare la sorgente sulla potenza archiviata. La potenza del tally fine e quella del tally grossolano **dello stesso pilot** devono coincidere, anche bin padre per bin padre.

## Metodo statistico

Gli errori relativi sono errori standard della media del tally locale, prima del rapporto col normalizzatore globale. La media degli errori è aritmetica sui bin locali. Gli intervalli di posizione del massimo (q''') si riferiscono al bin. Per i profili il valore mostrato è la potenza integrata nelle altre direzioni, divisa per la larghezza dell’intervallo in figura. I file JSON conservano anche i watt integrati per intervallo.

Per confrontare le due metà assiali del medesimo bin si usa σ²_diff = 2(σ²₁ + σ²₂) − σ²_padre, ricavata dall’identità tally padre = somma delle due metà nello stesso pilot. Gli scarti in unità di errore standard sono descrittivi e non sono una correzione per confronti multipli. Per le histories si usa N_target ≈ N_pilot × (R_pilot/R_target)² come stima iniziale, separatamente per l’errore medio e quello massimo osservati. L’incertezza del rapporto con il normalizzatore globale e quella delle metriche FEM non sono state propagate.

## Risultati

Ogni confronto FEM riporta il valore per la mappa archiviata, la grossolana riottenuta durante il pilot e la fine dello stesso pilot. La differenza appaiata **fine − pilot originale** isola la suddivisione assiale e il suo rumore residuo. **Fine − archivio** include anche la differenza tra realizzazioni del trasporto quando presente. Per gli stress si riporta il massimo interno per materiale nelle stesse bande fisiche della Fase 1, con mesh fissa.

### FE101 · opzione A

| Sorgente | Bin | Potenza (W) | q‴ min/media vol./max (MW/m³) | Errore min/media/max (%) | Bin massimo r (mm) | Bin massimo z (mm) | Tre bin più rumorosi |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Archivio meeting | 100 | 5265.814464 | 9.220 / 14.695 / 21.929 | 1.730 / 3.542 / 6.315 | 16.991 / 17.910 | 142.240 / 177.800 | z2/r1: 6.31%, z1/r1: 6.19%, z10/r1: 6.18% |
| Pilot, tally originale | 100 | 5253.228580 | 9.332 / 14.660 / 21.899 | 2.013 / 3.594 / 6.149 | 16.991 / 17.910 | 177.800 / 213.360 | z1/r1: 6.15%, z9/r1: 5.84%, z10/r1: 5.57% |
| Pilot, tally assiale 2× | 200 | 5253.228580 | 9.059 / 14.660 / 22.336 | 2.593 / 4.704 / 8.581 | 16.991 / 17.910 | 195.580 / 213.360 | z20/r1: 8.58%, z2/r1: 8.58%, z1/r1: 8.27% |

| Sorgente | Tmax (K) | r Tmax (mm) | z Tmax (mm) | Gap min (µm) | z gap (mm) | ΔL fuel (µm) | ΔL assieme (µm) | Max ur ass. (µm) | h gap (W/m² K) | Contatto (Pa) | P (W) | P FEM − P (W) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Archivio meeting | 481.1366 | 0.0000 | 192.6167 | 105.2423 | 177.8000 | 340.1234 | 383.3793 | 23.0512 | 1440.8964 | 0.0000 | 5265.8145 | 1.27e-11 |
| Pilot, tally originale | 482.4125 | 0.0000 | 192.6167 | 105.1375 | 192.6167 | 339.0039 | 382.3283 | 23.1726 | 1439.3497 | 0.0000 | 5253.2286 | 1.27e-11 |
| Pilot, tally assiale 2× | 483.3190 | 0.0000 | 192.6167 | 105.0357 | 192.6167 | 339.0486 | 382.3578 | 23.2749 | 1439.4083 | 0.0000 | 5253.2286 | 1.36e-11 |
| Δ fine − archivio | 2.1824 | 0.0000 | 0.0000 | -0.2066 | 14.8167 | -1.0748 | -1.0215 | 0.2237 | -1.4881 | 0.0000 | -12.5859 | 9.09e-13 |
| Δ fine − pilot originale | 0.9066 | 0.0000 | 0.0000 | -0.1019 | 0.0000 | 0.0447 | 0.0295 | 0.1023 | 0.0585 | 0.0000 | -0.0000 | 9.09e-13 |

| Von Mises interiore (MPa) | fuel | aluminum |
| --- | --- | --- |
| Archivio meeting | 23.5107 | 55.5789 |
| Pilot, tally originale | 23.6982 | 55.3957 |
| Pilot, tally assiale 2× | 23.9084 | 55.3962 |
| Δ fine − pilot originale | +0.2102 | +0.0004 |

### FE103 · opzione A

| Sorgente | Bin | Potenza (W) | q‴ min/media vol./max (MW/m³) | Errore min/media/max (%) | Bin massimo r (mm) | Bin massimo z (mm) | Tre bin più rumorosi |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Archivio meeting | 30 | 4471.924346 | 6.738 / 11.563 / 16.640 | 1.328 / 1.849 / 2.731 | 14.951 / 18.200 | 152.400 / 190.500 | z10/r1: 2.73%, z1/r1: 2.60%, z2/r1: 2.40% |
| Pilot, tally originale | 30 | 4471.924346 | 6.738 / 11.563 / 16.640 | 1.328 / 1.849 / 2.731 | 14.951 / 18.200 | 152.400 / 190.500 | z10/r1: 2.73%, z1/r1: 2.60%, z2/r1: 2.40% |
| Pilot, tally assiale 2× | 60 | 4471.924346 | 6.616 / 11.563 / 16.957 | 1.698 / 2.396 / 3.663 | 14.951 / 18.200 | 171.450 / 190.500 | z19/r1: 3.66%, z1/r1: 3.52%, z20/r1: 3.47% |

| Sorgente | Tmax (K) | r Tmax (mm) | z Tmax (mm) | Gap min (µm) | z gap (mm) | ΔL fuel (µm) | ΔL assieme (µm) | Max ur ass. (µm) | h gap (W/m² K) | Contatto (Pa) | P (W) | P FEM − P (W) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Archivio meeting | 442.3926 | 2.8500 | 190.5000 | 56.6435 | 190.5000 | 583.8535 | 88.7554 | 35.9548 | 1589.7922 | — | 4471.9243 | 8.19e-12 |
| Pilot, tally originale | 442.3926 | 2.8500 | 190.5000 | 56.6435 | 190.5000 | 583.8535 | 88.7554 | 35.9548 | 1589.7922 | — | 4471.9243 | 7.28e-12 |
| Pilot, tally assiale 2× | 443.2130 | 2.8500 | 190.5000 | 56.4287 | 190.5000 | 584.1681 | 88.7560 | 36.1733 | 1589.7922 | — | 4471.9243 | 4.55e-12 |
| Δ fine − archivio | 0.8204 | 0.0000 | 0.0000 | -0.2149 | 0.0000 | 0.3145 | 0.0006 | 0.2185 | 0.0000 | — | 0.0000 | -3.64e-12 |
| Δ fine − pilot originale | 0.8204 | 0.0000 | 0.0000 | -0.2149 | 0.0000 | 0.3145 | 0.0006 | 0.2185 | 0.0000 | — | 0.0000 | -2.73e-12 |

| Von Mises interiore (MPa) | fuel | ss304 | zirconium |
| --- | --- | --- | --- |
| Archivio meeting | 228.8452 | 7.5257 | 73.5558 |
| Pilot, tally originale | 228.8452 | 7.5257 | 73.5558 |
| Pilot, tally assiale 2× | 229.7595 | 7.5633 | 73.8190 |
| Δ fine − pilot originale | +0.9143 | +0.0376 | +0.2632 |

### Profili spaziali ed errori per bin

[Profili integrati e mappa degli errori FE101](results/fe101_A_profiles.png) · [Profili integrati e mappa degli errori FE103](results/fe103_A_profiles.png) · [CSV FE101 per bin](results/fe101_A_bins.csv) · [CSV FE103 per bin](results/fe103_A_bins.csv)

| Risultato appaiato | FE101 10×20 | FE103 3×20 |
| --- | ---: | ---: |
| Massimo scarto di potenza per unità di lunghezza in un sottointervallo assiale | 8,25% | 8,37% |
| Scarto L1 del profilo assiale diviso per la potenza totale | 3,13% | 3,22% |
| Massimo scarto locale q‴ rispetto al bin padre | 16,41% | 9,55% |
| Variazione del massimo q‴ | +2,00% | +1,91% |
| Contrasti fra sotto-bin maggiori di 2 errori standard | 21 / 100 | 13 / 30 |
| Contrasti fra sotto-bin maggiori di 3 errori standard | 3 / 100 | 9 / 30 |
| Errore relativo nel bin con q‴ massimo, archivio → fine | 2,73 → 2,90% | 1,40 → 1,81% |
| Mediana / P90 / P95 del RSE fine | 4,55 / 6,33 / 7,13% | 2,41 / 3,10 / 3,41% |

Lo scarto assiale L1 si ottiene imponendo a ciascuna metà il valore di densità lineare del padre e integrando il valore assoluto della differenza con la mappa fine. Il profilo radiale integrato appaiato, su anelli invariati, coincide a precisione numerica. I bin più rumorosi sono nell’anello interno e vicini alle estremità di entrambi gli elementi. Tutti i bin selezionati hanno media e incertezza strettamente positive. In FE101 la piccola quota di score attribuita numericamente al materiale adiacente sul bordo del bin è 2,3 × 10⁻¹⁵ della somma locale. I log FE101 contengono avvisi sulle tabelle di probabilità di alcuni nuclidi della libreria. La run termina correttamente e i controlli di ricomposizione e conservazione passano.

Il tally 3×10 FE103 raccolto nel pilot riproduce potenza, profili e k-eff archiviati alla precisione numerica. In FE101 il k-eff passa da 1,014285 ± 0,001115 a 1,016745 ± 0,001157, con scarto pari a circa 1,53 volte l’errore standard combinato in quadratura. Il tally 10×10 riottenuto scarta dall’archivio di −0,239% nella potenza del pin, fino al 5,29% in un intervallo assiale e all’1,28% in un anello. Questi scarti motivano l’uso del confronto appaiato FE101 per attribuire una differenza al raffinamento. La ricomposizione fine → padre nello stesso pilot chiude per ogni bin e sulla potenza totale. Il mapping FEM chiude in tutte le solve entro 1,4 × 10⁻¹¹ W. Il digest della FIMA FE101 e il digest della rispettiva mesh sono identici fra le solve.

### Costo e histories

| Caso | Durata archiviata (s) | Durata pilota OpenMC nello statepoint (s) | Parete misurata per il processo (s) | Aumento errore medio / max rispetto all’archivio | Histories attive stimate per recuperare errore medio / max |
| --- | ---: | ---: | ---: | ---: | ---: |
| FE101 | 311,17 | 718,08 | 766,50 | +32,8% / +35,9% | 1,76 M / 1,85 M |
| FE103 | 363,89 | 793,89 | 796,87 | +29,5% / +34,1% | 5,87 M / 6,30 M |

Il confronto appaiato a histories costanti dà +30,9% e +29,5% sull’errore medio rispettivamente per FE101 e FE103. Le durate di parete dei pilot sono circa 766 s e 797 s, contro circa 311 s e 364 s archiviati. I tempi non sono direttamente equivalenti. I pilot accumulano simultaneamente il tally originale e quello fine, oltre agli altri tally del modello, e le due run hanno condiviso le risorse di calcolo per parte del tempo. FE101 ha inoltre caricato a freddo le sezioni d’urto, circa 109 s, mentre il passo archiviato n20 era interno alla sequenza di depletion. Differenze di inizializzazione, setup e condizioni di runtime contribuiscono al rapporto osservato di circa 2,46× e 2,19×. Il confronto non permette di attribuire l’aumento al solo raddoppio dei bin assiali. Per misurare quel costo servirebbe un benchmark dedicato, con la stessa inizializzazione, le stesse risorse e varianti eseguite separatamente.

L’opzione B, preparata e lasciata senza esecuzione, è sopra i budget stimati per media e massimo, ossia 2,0 M contro circa 1,8–1,9 M per FE101 e 7,0 M contro circa 5,9–6,3 M per FE103. Il rispetto effettivo della precisione andrebbe verificato con i tally della B. Il pilot A è stato usato per il confronto termo-meccanico esplorativo perché chiude il bilancio appaiato, mostra struttura assiale osservabile e i risultati globali sono vicini al tally originale sulla stessa mesh.

## Stress interni a mesh FEM fissata

La misura è il **von Mises del tensore di Cauchy 3D assialsimmetrico interpolato in DG0**, un valore per cella. Uso le bande assiali interne definite nella Fase 1, selezionando le celle dal centroide: 17,780–337,820 mm per FE101 e 15,875–365,125 mm per FE103. Le coordinate `(r, z)` dei massimi, quando presenti, sono i centroidi delle celle, con z misurata dal fondo del fuel attivo. I digest delle due mesh coincidono all’interno di ciascun confronto (1426 celle FE101, 1188 FE103). Le variazioni sono fine meno paired coarse, con la percentuale riferita al paired coarse.

| Caso / materiale | Massimo coarse (MPa) | Massimo fine (MPa) | Centroide coarse → fine (r, z in mm) | Δ (MPa) | Δ % |
| --- | ---: | ---: | --- | ---: | ---: |
| FE101 10×10 → 10×20, fuel | 23,698204 | 23,908435 | — | +0,210232 | +0,88712% |
| FE101 10×10 → 10×20, alluminio | 55,395710 | 55,396152 | — | +0,000442 | +0,00080% |
| FE103 3×10 → 3×20, fuel | 228,845160 | 229,759504 | (3,0333; 179,9167) → stessa cella | +0,914344 | +0,39955% |
| FE103 3×10 → 3×20, SS304 | 7,525712 | 7,563324 | (18,3325; 179,9167) → stessa cella | +0,037612 | +0,49978% |
| FE103 3×10 → 3×20, zirconio | 73,555797 | 73,819023 | (2,5650; 179,9167) → stessa cella | +0,263226 | +0,35786% |

Per FE103 il massimo per materiale salvato con le coordinate coincide con il massimo interno e ricade effettivamente nella banda. Per FE101 sono stati salvati i massimi scalari per banda, senza centroidi o campo per cella. La posizione del gap minimo e quella di Tmax non determinano la posizione dello stress massimo. Grafite e dischi Sm, ove presenti, sono fuori dalla banda interna.

**Verifica meno dipendente da una singola cella.** Per FE103 ho calcolato il P95 dei massimi di ciascuno dei 16 strati assiali interni. È un percentile per strato, senza pesi volumetrici. Nel fuel passa da **228,302522 a 229,304088 MPa** (+1,001566 MPa, +0,43870%). Nel clad SS304 passa da **7,510843 a 7,550354 MPa** (+0,039511 MPa, +0,52605%). Le variazioni hanno lo stesso ordine dei massimi. I profili di strato archiviati coprono solo fuel e SS304. Per FE101, e per lo zirconio FE103, gli output non contengono una distribuzione da cui ricavare un percentile.

**FE101, interfaccia del gap.** La pressione del modello di contatto è **0 Pa** in entrambe le solve. Il gap minimo passa da **105,138 a 105,036 µm**, in entrambi i casi a z = 192,617 mm. Il gap è aperto e la trazione di contatto è nulla. Gli stress nella fascia di solido adiacente al gap non sono disponibili separatamente negli output. Il massimo interno nel clad resta una metrica del solido e non rappresenta una pressione di contatto.

Le variazioni riportate misurano la sensibilità al solo raffinamento assiale di q‴ sul FEM fissato. I confronti di mesh della Fase 1 hanno mostrato una sensibilità maggiore dei massimi interni nel fuel e nel clad FE103. Questi risultati non dimostrano convergenza assoluta dello stress. [Dati e riferimenti alle solve già archiviate](results/paired_stress.json)

## Interpretazione

1. **FE101 e FE103 mostrano struttura assiale risolta dal tally 2×.** In entrambi il massimo locale sale di circa il 2% rispetto al tally appaiato, ma il segnale di struttura è più leggibile dal profilo complessivo e dai contrasti fra sotto-bin. FE103 mostra evidenza più netta di contrasto locale, con 9 coppie su 30 sopra tre errori standard, contro 3 su 100 in FE101. Il massimo FE101 va interpretato insieme al rumore e allo scarto del replay grossolano rispetto all’archivio.
2. **Effetti FEM a parità di potenza.** FE101 cambia di +0,907 K in Tmax, −0,102 µm in gap minimo, +0,045 µm in elongazione fuel e +0,030 µm in elongazione assieme. FE103 cambia di +0,820 K, −0,215 µm, +0,315 µm e +0,001 µm rispettivamente. Il gap resta aperto. Il massimo radiale aumenta di 0,102 e 0,219 µm. In FE101 la pressione resta nulla e h gap aumenta di 0,059 W/(m² K). Gli stress interni del fuel aumentano di 0,210 e 0,914 MPa, con sensibilità locale alla mesh già osservata nella Fase 1. Nessuna incertezza MC è stata propagata fino alle metriche FEM, quindi questi sono scarti osservati e non intervalli di confidenza.
3. **Posizione e ampiezza dei massimi.** I bin che contengono il massimo neutronico sono più stretti, nel medesimo anello esterno. Il picco locale ha un suo errore statistico e l’intervallo più stretto non dimostra uno spostamento del massimo fisico. Sulle mesh FEM fissate, Tmax e gap minimo rimangono negli stessi nodi del confronto appaiato per entrambi gli elementi. Lo spostamento della quota di gap minimo FE101 di 14,817 mm rispetto all’archivio si vede già fra le due mappe 10×10, prima del raffinamento.
4. **Risoluzione raccomandata.** I tally attuali sono adeguati per screening delle elongazioni e del gap minimo al livello qui misurato. Se l’obiettivo è descrivere più precisamente la forma assiale o valutare differenze di Tmax dell’ordine di 1 K, userei 10×20 e 3×20, con la statistica dimensionata sui bin più rumorosi. L’assenza di uno spostamento nodale sulle mesh fissate non qualifica la posizione del massimo a scala più fine.
5. **Risoluzione radiale.** La risoluzione radiale è rimasta identica e il profilo radiale appaiato si conserva. Lo studio non fornisce evidenza per richiedere 20×20 o 6×20. Se una futura metrica radiale richiede una verifica, il primo budget esplorativo per raddoppiare ancora i bin allo stesso RSE è circa 3,5–3,7 M histories attive in FE101 e 11,7–12,6 M in FE103, da verificare con un pilot perché le statistiche variano fra anelli. Nessuna run con raffinamento radiale e nessuna nuova FIMA sono state eseguite.

## Riproducibilità e integrità del repository

Le directory A e B contengono le configurazioni compatte. I prodotti rigenerabili del pilot A (modello esportato, statepoint, summary, tallies.out e log) sono mantenuti solo nell’area locale di lavoro. I sottodirettori z3st dei risultati contengono preflight, input effettivo e metriche. I JSON dei pilot conservano medie, errori, profili integrati e contrasti per sotto-bin. [Riproduzione e prerequisiti](README.md) · [Confronti numerici](results/comparisons.json) · [Verifiche dei deck](results/deck_checks.json)

La verifica SHA-256 prima/dopo su z3st/cases e mesh_convergence_study coincide. Al termine delle run, lo status fuori dalla directory dello studio e il digest di git diff --binary coincidevano con l’inizio. Reference OpenMC, reference Z3ST, regression, coupling stabile e Fase 1 sono rimasti invariati. [Esito dei controlli](results/integrity.txt)
