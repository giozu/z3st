# FE103 — verifica della capacità di swelling e sensitivity uniforme

## A. VERIFIED MODEL CAPABILITY

Il runner collega al solo materiale U–ZrH₁.₆ un campo DG0 di FIMA esplicita e riusa la funzione tensoriale FE101. La barra Zr, il tubo e la grafite non ricevono il campo. La stessa weak form usa l’eigenstrain isotropa con:

- **ΔV/V = 3 FIMA** nell’approssimazione a piccola deformazione.
- **εrr = εθθ = εzz = FIMA**.
- Componenti fuori diagonale nulle.

Il controllo valuta l’espressione effettivamente legata al materiale e verifica il tensore cella per cella con tolleranza relativa **10⁻¹⁴**, come nel binding FE101. L’assegnazione non modifica q‴. Il controllo cambia temporaneamente il burnup interno durante la valutazione del tensore, ne verifica l’indipendenza e ripristina lo stato prima del solve. [Implementazione locale](swelling_input.py) · [Legge condivisa FE101](../../../../materials/fuel_swelling.py#L68)

**C0** riproduce B. Sugli array nodali, le massime differenze assolute sono **1,14 × 10⁻¹³ K** sulla temperatura e **9,76 × 10⁻¹⁹ m** sullo spostamento. Passano anche le verifiche di gap, ΔL e von Mises con tolleranze assolute rispettivamente di **1 nm**, **1 nm** e **0,01 Pa**. [B archiviato](../../../regression/fe103/fe103_full_2D_static/results.json) · [Risultati dei confronti](results.json)

**CU** usa FIMA prescritta di **1,5 × 10⁻⁴**. Una prova indipendente con il solo anello di fuel, termica disattivata, facce libere da trazioni e riferimento assiale al fondo verifica l’espansione libera analitica. Attesi **ΔL = 57,150 µm**, **u_r esterno = 2,730 µm** e **ΔV/V = 4,5 × 10⁻⁴**. La massima differenza di spostamento sulla mesh è **1,04 × 10⁻¹⁶ m**, entro il gate di **1 nm**. Il massimo valore assoluto delle componenti di stress costitutivo è **5,10 × 10⁻⁵ Pa**. Per questa prova puramente meccanica si valuta direttamente lo stress costitutivo, sommando stress di spostamento ed eigenstress. Il campo di output generico del core in modalità solo meccanica omette l’eigenstress. Nel full-FE con termica attiva si usa il diagnostico standard.

La futura tabella entra tramite `--history` e `--time-s`. Il lettore valida schema, completezza 3×10, corrispondenza dei bin al dominio anulare e intervallo temporale. Il trasferimento usa la stessa sovrapposizione conservativa FE101 e conserva separatamente inventario iniziale e fissioni cumulative, prima di formare il loro rapporto per cella. Un test numerico 3×10 non uniforme in memoria ha verificato la copertura con errore massimo **6,7 × 10⁻¹⁵** e la conservazione entro **10⁻¹¹** relativa. Il campo del test sintetico viene sostituito da FIMA zero prima del solve C0. Non è stato prodotto un archivio di depletion fittizio. [Istruzioni e schema](README.md) · [Lettore delle storie](../../../../coupling/openmc/depletion_fields.py#L12)

## B. CURRENT PHYSICAL DATA

Il dato OpenMC effettivamente disponibile è **q‴ statica 3×10**, heating-local archiviato per FE103 B1, seriale **10901**, con **4471,924 W** nel fuel. Tutti i solve usano gli stessi coefficienti DG0 di B, la geometria Chiesa, il gap nominale **90 µm** e la conduttanza radiale fissa **1589,792 W/(m² K)**. Lo screening è una configurazione statica di riferimento. [Caso B e sorgente](../../../regression/fe103/fe103_full_2D_static/STATIC_COUPLING_REPORT.md)

## C. CURRENT MISSING DATA

Manca la FIMA locale **FIMA(r,z,t)** del FE103 nei 30 domini anulari. Per attivare il caso C servono fissioni cumulative locali e inventari iniziali per i bin corrispondenti. La mappa termica esistente non viene usata per ricostruire la FIMA. Il burnup aggregato non viene ripartito secondo la power shape.

## D. SENSITIVITY ONLY

Le FIMA uniformi qui sotto sono parametri esplorativi. Non rappresentano l’esposizione del FE103 reale di Pavia e la legge non è validata su dati sperimentali specifici FE103. I risultati sono per la mesh nominale con interfaccia fuel–Zr solidale.

| FIMA prescritta | Tmax (K) | Gap min / medio / max (µm) | ΔL fuel / tubo / assieme (µm) | ur max (µm) | Von Mises interno fuel / clad (MPa) | Contatto geometrico |
|---:|---:|---:|---:|---:|---:|---|
| 0, C0 | 442,317 | 56,657 / 64,624 / 85,093 | 585,078 / 71,020 / 88,759 | 35,940 | 229,204 / 7,542 | Aperto |
| 5 × 10⁻⁵ | 442,317 | 55,771 / 63,739 / 84,288 | 603,797 / 71,020 / 88,759 | 36,827 | 236,293 / 7,542 | Aperto |
| 1 × 10⁻⁴ | 442,317 | 54,884 / 62,854 / 83,482 | 622,516 / 71,020 / 88,759 | 37,713 | 243,388 / 7,542 | Aperto |
| 1,5 × 10⁻⁴, CU | 442,317 | 53,997 / 61,969 / 82,677 | 641,235 / 71,020 / 88,759 | 38,600 | 250,489 / 7,542 | Aperto |
| 2 × 10⁻⁴ | 442,317 | 53,111 / 61,083 / 81,872 | 659,954 / 71,020 / 88,759 | 39,487 | 257,596 / 7,542 | Aperto |
| 3 × 10⁻⁴ | 442,317 | 51,337 / 59,313 / 80,261 | 697,392 / 71,020 / 88,759 | 41,260 | 271,824 / 7,542 | Aperto |

Il Tmax è invariato. La massima differenza di temperatura su **tutti i nodi** rispetto a C0 è **2,27 × 10⁻¹³ K**. Il termine radiale Robin è costante, quindi il gap deformato non modifica il campo termico. A FIMA **3 × 10⁻⁴**, il gap minimo cala di **5,320 µm** e ΔL fuel aumenta di **112,314 µm**. Il vano libero superiore resta aperto con separazione minima **2,360 mm**. Il modello di contatto resta disabilitato come in B. I due giochi positivi indicano assenza di chiusura geometrica.

Il contributo quasi nullo a ΔL tubo e assieme è coerente con le superfici radiali separate e il vano superiore aperto. L’aumento del massimo von Mises nel fuel è una risposta elastica al vincolo della barra Zr e delle regioni solidali. I massimi escludono le bande terminali di 10,583 mm per lato. [Mappa FIMA e tensoriale CU](postprocessing/fima_eigenstrain_rz.pdf) · [Gap e spostamento assiali](postprocessing/gap_uz_sensitivity.pdf) · [Dati in unità SI](results.json)
