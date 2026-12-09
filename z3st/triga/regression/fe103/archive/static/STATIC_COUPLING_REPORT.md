# FE103 B1, seriale 10901 — potenza uniforme e potenza OpenMC

**Questo è un coupling termico statico OpenMC→Z3ST.
La FIMA locale e lo swelling irradiation-driven non sono ancora disponibili
per FE103 e non vengono approssimati.**

## Sorgente e verifiche

Lo statepoint di produzione dello screening 2013 contiene il tally heating-local nelle celle **215–244** del FE103 B1, seriale **10901**. Il manifest associa i 30 punteggi a **3 anelli × 10 strati assiali**, con r = **2,85–18,20 mm**, origine OpenMC **8,81 cm** e z = **0–381 mm** in Z3ST. Il rapporto tra heating locale e heating di sistema moltiplicato per **250 kW** fornisce i watt per bin. Il totale **4471,924345827 W** coincide con il tally integrato di B1. È uno snapshot statico della composizione di riferimento dello screening. [Statepoint](../../../../verification/neutronics/fe_position_screening_2013/production_run/statepoint.400.h5) · [Manifest](../../../../verification/neutronics/fe_position_screening_2013/production_run/manifest.json)

A assegna la stessa densità di potenza a tutte le celle fuel. B conserva i watt dei bin con pesi di sovrapposizione cilindrica, senza estensione alla barra Zr. Il coefficiente DG0 è esattamente nullo fuori dal fuel. La copertura relativa massima dei volumi sorgente è entro **1,4 × 10⁻¹⁴** e la differenza di potenza integrata tra A e B è inferiore a **3 × 10⁻¹⁰ W**. Tutti e quattro i solve convergono in **19 iterazioni**, con sbilancio energetico assoluto inferiore a **1,18 × 10⁻⁵ W** su 4471,924 W. I campi termici presentano un sottoshoot nodale di al più **0,020 K** rispetto alla parete a 300 K. I valori sono esportati senza ritaglio. [Dati, profili e impronte sorgente](results.json)

## Confronto sulla mesh nominale

Stessa geometria Chiesa da 720,6 mm, stessi materiali e BC, gap iniziale **90 µm** e Robin radiale costante da **1589,792 W/(m² K)**. Lo spazio superiore resta aperto con circa **2,471 mm** di separazione minima in entrambi i casi. Gli allungamenti sono differenze delle medie di sezione pesate con 2πr. La posizione z è locale dal fondo del fuel attivo.

| Grandezza | A uniforme | B OpenMC 3×10 | B−A |
|---|---:|---:|---:|
| Potenza integrata (W) | 4471,924 | 4471,924 | 0 |
| q‴ minimo nel fuel (MW/m³) | 11,563 | 6,738 | −4,825 |
| q‴ medio nel fuel (MW/m³) | 11,563 | 11,563 | 0 |
| q‴ massimo nel fuel (MW/m³) | 11,563 | 16,640 | +5,078 |
| Tmax (K) | 414,850 | 442,317 | **+27,467** |
| Posizione Tmax (r, z) (mm) | (2,850; 190,500) | (2,850; 179,917) | (0; −10,583) |
| Gap minimo (µm) | 63,448 | 56,657 | **−6,791** |
| z del gap minimo (mm) | 190,500 | 179,917 | −10,583 |
| Gap medio (µm) | 64,746 | 64,624 | −0,121 |
| Gap massimo (µm) | 82,181 | 85,093 | +2,912 |
| z del gap massimo (mm) | 0 | 0 | 0 |
| ΔL fuel (µm) | 582,488 | 585,078 | +2,590 |
| ΔL tubo (µm) | 71,014 | 71,020 | +0,006 |
| ΔL assieme (µm) | 88,731 | 88,759 | +0,028 |
| Massimo spostamento radiale assoluto (µm) | 29,022 | 35,940 | +6,918 |
| Von Mises massimo fuel, interno attivo (MPa) | 187,312 | 229,204 | +41,892 |
| Von Mises massimo clad, interno attivo (MPa) | 5,929 | 7,542 | +1,614 |

La mappa nativa accentua il picco di temperatura e riduce il gap localmente. Il gap medio e gli allungamenti cambiano meno, a parità di potenza totale. Il Tmax è sulla faccia fuel–Zr. Per B, raffinando la mesh si sposta assialmente da 179,917 a **185,208 mm**. Anche il minimo del gap si sposta alla stessa quota. Il raffinato conferma **B−A = +27,505 K** per Tmax, **−6,799 µm** per il gap minimo e **+2,402 µm** per ΔL fuel.

## Stress terminali e raffinamento

Le bande terminali comprendono, per il materiale interessato, la regione fuori dall’attivo e i primi **10,583 mm** di attivo da ciascuna faccia. Questa distanza è fissata in unità fisiche anche nel raffinato. I valori sono massimi per cella.

| Banda (MPa) | A nominale | B nominale | B−A nominale | A raffinato | B raffinato |
|---|---:|---:|---:|---:|---:|
| Fuel inferiore | 93,657 | 63,243 | −30,414 | 118,879 | 79,546 |
| Fuel superiore | 93,711 | 64,987 | −28,723 | 118,912 | 81,809 |
| Clad inferiore | 3,101 | 2,024 | −1,077 | 4,140 | 2,712 |
| Clad superiore | 3,103 | 2,077 | −1,026 | 4,141 | 2,781 |

I picchi terminali crescono di circa **26–27% nel fuel** e di **33–34% nel clad** passando da 2370 a 9480 quadrilateri. Sono mesh-sensitive. Anche nell’interno attivo i massimi salgono col raffinamento. Nel fuel passano da **187,312 a 198,422 MPa** per A e da **229,204 a 242,951 MPa** per B. Nel clad passano da **5,929 a 6,537 MPa** per A e da **7,542 a 8,321 MPa** per B. I valori descrivono il modello lineare con l’interfaccia fuel–Zr solidale.

## Figure

Le mappe r–z nominali usano la stessa scala colore per A e B. q‴ e von Mises sono per cella. T e u_z sono campi nodali. La scala radiale è amplificata.

- [Profili assiali T(z) e g(z)](postprocessing/axial_comparison.pdf)
- [Mappa q‴](postprocessing/q_W_m3_rz.pdf)
- [Mappa T](postprocessing/T_K_rz.pdf)
- [Mappa u_z](postprocessing/uz_m_rz.pdf)
- [Mappa von Mises](postprocessing/von_mises_Pa_rz.pdf)
