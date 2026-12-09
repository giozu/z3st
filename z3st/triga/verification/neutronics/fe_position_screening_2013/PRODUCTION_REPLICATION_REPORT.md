# Replica high-stat dello screening TRIGA Mark II 2013

**Screening position-based chiuso.** I tre gruppi sono stati replicati entro l’incertezza.

Questo è uno screening delle condizioni istantanee associate alle posizioni del core 2013, non un ranking dell'ageing storico dei fuel elements reali.

Il confronto usa soltanto i due statepoint di produzione indipendenti. Ciascun run ha 10.000 particelle per batch, 400 batch, 50 inattivi e otto thread. L’XML differisce solo per il seed. La geometria, i tally, la normalizzazione a 250 kW e i cutoff 0–0,625 eV e 1–20 MeV coincidono.

| Run | Seed | k-eff ± 1σ | Copertura integrati | Copertura locale | Spread entropia [bit] | Fuori griglia |
|---|---:|---:|---:|---:|---:|---:|
| Prima produzione | 2014 | 1.045948 ± 0.000534 | 80/80, 80/80, 80/80, 80/80 | 2400/2400 | 0.01891 | 0 |
| Replica | 2015 | 1.045889 ± 0.000505 | 80/80, 80/80, 80/80, 80/80 | 2400/2400 | 0.00192 | 0 |

## Verifica dei tre gruppi

Un gruppo è l’unione dei candidati dei suoi criteri. La conferma richiede gli stessi membri nei due run e intervalli sovrapposti tra run per i valori di quei membri sui criteri del gruppo. I run restano separati e le stime non vengono aggregate.

| Gruppo | Prima produzione | Replica | Usciti | Entrati | Esito |
|---|---|---|---|---|---|
| FE101 · carico termico, flusso termico e fissione | D11, D9 | D11, D9 | — | — | confermato |
| FE103 · carico termico e fissione | B2 | B2 | — | — | confermato |
| FE103 · flusso veloce | B3, B4, B5, B6 | B3, B4, B5, B6 | — | — | confermato |


## Stabilità dei ranking e dei candidati

I candidati includono il leader puntuale e tutte le posizioni con intervalli sovrapposti a quello del leader. Si applicano gli stessi intervalli della prima produzione. La correlazione di Spearman riguarda l’intero ordinamento puntuale per famiglia.

| Famiglia | Criterio | Leader 1 → 2 | Spearman ρ | Top 5 comuni | Candidati run 1 | Candidati run 2 | Solo run 1 | Solo run 2 |
|---|---|---|---:|---:|---|---|---|---|
| FE101 | Potenza depositata [W] | D9 → D9 | 0.9959 | 5/5 | D9, D11 | D9, D11 | — | — |
| FE101 | q''' medio [W/m³] | D9 → D9 | 0.9959 | 5/5 | D9, D11 | D9, D11 | — | — |
| FE101 | q''' massimo locale [W/m³] | D9 → D9 | 0.9903 | 4/5 | D9, D11, D16, D4 | D9, D11, D8, D16 | D4 | D8 |
| FE101 | Fissioni [s⁻¹] | D9 → D9 | 0.9958 | 5/5 | D9, D11 | D9, D11 | — | — |
| FE101 | Flusso termico [n/(m²·s)] | D9 → D9 | 0.9968 | 5/5 | D9, D11 | D9, D11 | — | — |
| FE101 | Flusso veloce [n/(m²·s)] | D8 → D8 | 0.9970 | 4/5 | D8, D9, D12 | D8, D9, D12, D13, D11 | — | D11, D13 |
| FE101 | Peaking assiale | D6 → D8 | 0.4223 | 0/5 | tutte (50) | tutte (50) | — | — |
| FE101 | Peaking radiale | E13 → D4 | 0.6450 | 4/5 | tutte (50) | tutte (50) | — | — |
| FE103 | Potenza depositata [W] | B2 → B2 | 0.9960 | 5/5 | B2 | B2 | — | — |
| FE103 | q''' medio [W/m³] | B2 → B2 | 0.9960 | 5/5 | B2 | B2 | — | — |
| FE103 | q''' massimo locale [W/m³] | B2 → B2 | 0.9924 | 5/5 | B2, C7, B4, B3, C4 | B2, C7, B3, B4, C4, B5 | — | B5 |
| FE103 | Fissioni [s⁻¹] | B2 → B2 | 0.9951 | 4/5 | B2 | B2 | — | — |
| FE103 | Flusso termico [n/(m²·s)] | B2 → B2 | 0.9938 | 5/5 | B2 | B2 | — | — |
| FE103 | Flusso veloce [n/(m²·s)] | B4 → B4 | 0.9947 | 5/5 | B4, B5, B3, B6 | B4, B5, B3, B6 | — | — |
| FE103 | Peaking assiale | B3 → C11 | 0.6694 | 2/5 | tutte (30) | tutte (30) | — | — |
| FE103 | Peaking radiale | F26 → B2 | 0.8487 | 5/5 | tutte (30) | tutte (30) | — | — |

I casi separati di peaking o asimmetria supportati dagli intervalli, con la regola già adottata, sono riportati qui.

| Famiglia | Metrica | Prima produzione | Replica |
|---|---|---|---|
| FE101 | axial_peak | — | — |
| FE101 | radial_peak | — | — |
| FE101 | axial_imbalance | — | — |
| FE103 | axial_peak | — | — |
| FE103 | radial_peak | — | — |
| FE103 | axial_imbalance | — | — |

## Variazione dei valori dei boundary candidates

Variazione percentuale rispetto alla prima produzione. La tabella include l’unione dei membri dei tre gruppi nei due run. † indica intervalli disgiunti tra run. Il JSON riporta anche valori assoluti, RSE o limiti e intervalli.

| Posizione | Famiglia | Seriale | Potenza | q''' medio | q''' max | Fissioni | Flusso termico | Flusso veloce | Peaking assiale | Peaking radiale |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| B2 | FE103 | 10002 | +0.050% | +0.050% | -0.492% | +0.049% | -0.200% | -0.678% | -0.918% | +0.214% |
| B3 | FE103 | 10085 | -0.394% | -0.394% | +0.343% | -0.398% | +0.115% | -0.481% | -2.148% | +0.322% |
| B4 | FE103 | 10899 | -0.796% | -0.796% | -2.446% | -0.804% | -1.135% | -0.887% | -0.588% | -0.331% |
| B5 | FE103 | 10902 | +0.330% | +0.330% | +0.522% | +0.313% | +0.479% | -0.232% | +0.920% | -0.139% |
| B6 | FE103 | 7876 | -0.848% | -0.848% | +0.240% | -0.859% | -0.244% | -0.897% | +2.125% | -0.003% |
| D11 | FE101 | 3549 | +0.240% | +0.240% | -1.131% | +0.231% | +0.338% | -0.175% | -0.941% | -0.114% |
| D9 | FE101 | 3546 | +0.443% | +0.443% | +0.360% | +0.441% | +0.573% | +0.255% | -0.196% | +0.053% |
