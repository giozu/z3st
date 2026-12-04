# Fase 1 · Convergenza della mesh FEM a sorgente OpenMC fissa

Sono state eseguite quattro soluzioni stazionarie Z3ST, una coarse e una intermediate per elemento. I nominali e i raffinati provengono dagli archivi del meeting. Nessuna simulazione OpenMC è stata avviata. In tutte le nuove mesh la differenza di potenza integrata tra sorgente e FEM è inferiore a 1,5 × 10⁻¹¹ W.

## Riferimenti e variabile dello studio

| Parametro | FE101 full reference | FE103 statico B |
| --- | --- | --- |
| Risultato archiviato | `reference.full` e `reference.refined_full` | `runs.nominal.B` e `runs.refined.B` |
| Stato neutronico | FE101 B1, configurazione 1965, 3500 h (12 600 000 s), mappa 10 × 10 | Screening statico 2013, B1 seriale 10901, heating-local 3 × 10, core a 250 kW |
| Potenza fuel sorgente (W) | 5265.814463925341 | 4471.924345826773 |
| Fuel attivo | Raggio 17.910 mm, lunghezza 355.6 mm | Raggi 2.850–18.200 mm, lunghezza 381.0 mm |
| Clad e stack | Al1100, raggi 18.040–18.800 mm, grafite e due dischi Sm | SS304, raggi 18.290–18.800 mm, barra Zr e grafite, vano superiore da 3 mm |
| Leggi e condizioni termiche | Fuel k(T) = 18 + 0.0085(T − 273.15) W/(m K), T = 300 K su `wet` e `pin_top`, Robin gap fuel–clad, asse naturale e facce libere non prescritte adiabatiche | Fuel k = 18 W/(m K), T = 300 K su `wet` e `pin_top`, Robin gap stack–clad, asse naturale e vano superiore adiabatico |
| Gap e contatto | Legge Gas con coefficiente 15.8, rilassamento 0.5, gap freddo 130 µm, penalità globale 5 × 10¹³ Pa/m, contributo additivo da contatto termico spento | h = 1589.792 W/(m² K), gap freddo 90 µm, contatto spento |
| Meccanica | uᵣ = 0 su `axis`, u_z = 0 al fondo del perno, giunzioni solide conformi | uᵣ = 0 su `axis`, u_z = 0 al piano della griglia, fuel–Zr e altre giunzioni solide conformi |
| FIMA e swelling | FIMA 10 × 10 dal CSV di depletion, trasferita da fissioni cumulative e inventario U+Zr. Swelling attivo con eigenstrain isotropa pari a FIMA | Swelling spento, senza FIMA locale |
| Risoluzione numerica | Assialsimmetria r–z, quad rettangolari a quattro nodi, Q1 continuo T e u, DG0 q‴, termica stazionaria e meccanica lineare, MUMPS | Stessa formulazione |

Il caso FE101 richiama il runner del reference e verifica l’uguaglianza dell’input effettivo e delle BC con l’archivio nominale. FE103 usa lo stesso input, YAML dei materiali, condizioni al contorno e configurazione del caso B, con le funzioni originali per leggere e proiettare la sorgente. La provenienza FE103 estratta dallo statepoint coincide con il record archiviato. Il SHA-256 del CSV FE101 coincide con quello dichiarato nel riferimento. I run nuovi usano i medesimi parametri del risolutore del rispettivo reference. FE101 converge in 20 iterazioni staggered e FE103 in 19 su entrambe le griglie nuove. [Runner FE101](../z3st/cases/verification/fuel_element/fe101_full_2D_reference/run_reference.py) · [Runner FE103](../z3st/cases/verification/fuel_element/fe103_full_2D_static/run_verification.py)

Le nuove mesh conservano sei celle attraverso la parete del clad, le divisioni assiali terminali e tutti i piani e raggi di interfaccia. In FE101 la banda radiale interna conserva cinque celle per mantenere anche la suddivisione del perno e la banda esterna del fuel usa 7 o 13 celle. In FE103 la banda radiale interna del fuel conserva tre celle, l’esterna ne usa 9 o 15 e la barra conserva cinque celle. La riduzione radiale si propaga ai blocchi terminali che condividono quelle bande, come richiesto dalla conformità della griglia a blocchi. In particolare i dischi Sm conservano le due celle assiali per disco, ma condividono la riduzione radiale. Il vano superiore FE103 conserva tre celle assiali nel tratto di tubo che lo circonda. Le mesh raffinate già archiviate raddoppiano le divisioni nominali anche nelle regioni terminali e nel clad, quindi fungono da riferimento numerico di tutto l’assemblaggio. Le quattro nuove griglie mantengono le divisioni terminali selezionate ai valori nominali.

| Caso | Fuel nominale | Celle nominali totali / fuel / clad attivo | Fuel raffinato | Celle raffinate totali / fuel / clad attivo |
| --- | --- | --- | --- | --- |
| FE101 | 24 × 30 | 1942 / 720 / 180 | 48 × 60 | 7768 / 2880 / 720 |
| FE103 | 24 × 36 | 2370 / 864 / 216 | 48 × 72 | 9480 / 3456 / 864 |

Per ogni run, il preflight confronta tag, estensione e lunghezza delle faccette con la mesh nominale. Verifica inoltre la topologia, la geometria rettangolare, il grado degli spazi, il Jacobiano positivo, le suddivisioni, la copertura del mapping, la potenza e l’assenza di sorgente nei materiali passivi. Per FE101 controlla anche inventario iniziale e fissioni cumulative mappati. `Clad attivo` conta le celle della parete lungo il fuel. `Metallo totale` include anche il tubo fuori dall’attivo, le chiusure e i perni dello stesso materiale.

## Definizioni di confronto

- ΔX (%) = 100 × (X_mesh − X_refined) / X_refined. Il raffinato archiviato è un termine di confronto numerico a risoluzione finita.
- Le coordinate sono in mm dal fondo del fuel attivo. Gli scarti delle coordinate sono assoluti. Il gap è valutato sulla traccia nodale corrispondente; la media è integrata lungo l’attivo. Le elongazioni sono differenze delle medie di u_z sulle stesse facce del reference, pesate con 2πr.
- Per gli stress si usa il von Mises del tensore DG0 per cella, senza media fra materiali. Il centro della cella determina la regione. L’interno è compreso fra b e L − b, con b = 17.780 mm per FE101 e b = 15.875 mm per FE103. Le zone terminali comprendono le due bande vicine alle estremità attive e tutte le celle esterne all’attivo sul rispettivo lato. Il trattino indica materiale assente in quella regione o pressione non modellata.
- Queste bande restano fisicamente fisse anche quando cambia il passo assiale. I massimi dei rapporti del meeting, che possono usare una fila di celle o un’altra larghezza, non sono il denominatore delle nuove tabelle di stress. Il post-processing originale di FE103 coarse si era fermato dopo la convergenza perché la sua banda stretta non selezionava centri di cella. Il driver isolato usa le nuove bande per tutti e otto i set di campi. I nominali e i raffinati sono stati rielaborati in sola lettura.

## FE101

### Preflight delle nuove mesh

| Mesh | Fuel (r × z) | Totale | Fuel | Clad attivo | Metallo totale | Δr fuel (mm) | Δz fuel (mm) | Tag | Potenza FEM (W) | FEM − sorgente (W) | Errore copertura |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| coarse | 12 × 15 | 928 | 180 | 90 | 460 | 0.790, 1.994 | 23.707 | 11 | 5265.814463925347 | +6.37e-12 | 1.22e-14 |
| intermediate | 18 × 24 | 1426 | 432 | 144 | 562 | 0.790, 1.074 | 14.817 | 11 | 5265.814463925353 | +1.27e-11 | 1.42e-14 |

### Temperatura e gap minimo

| Mesh | Celle | Tmax (K) | ΔT % | r,z Tmax (mm) | Δr assoluto, Δz assoluto Tmax (mm) | Gap min (µm) | Δg % | z gap min (mm) | Δz assoluto gap (mm) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| coarse | 928 | 481.967 | +0.244 | 0.000, 189.653 | 0.000, 5.927 | 105.145 | -0.136 | 189.653 | 5.927 |
| intermediate | 1426 | 481.137 | +0.071 | 0.000, 192.617 | 0.000, 8.890 | 105.242 | -0.043 | 177.800 | 5.927 |
| nominal | 1942 | 481.174 | +0.079 | 0.000, 189.653 | 0.000, 5.927 | 105.244 | -0.041 | 189.653 | 5.927 |
| refined | 7768 | 480.795 | +0.000 | 0.000, 183.727 | 0.000, 0.000 | 105.287 | +0.000 | 183.727 | 0.000 |

### Temperatura minima e stato del gap

| Mesh | Tmin (K) | h gap (W/m² K) | Gap medio (µm) | Pressione (Pa) | Stato |
| --- | --- | --- | --- | --- | --- |
| coarse | 300.000 | 1436.382 | 110.251 | 0 | aperto |
| intermediate | 300.000 | 1440.896 | 110.170 | 0 | aperto |
| nominal | 300.000 | 1442.356 | 110.148 | 0 | aperto |
| refined | 300.000 | 1445.150 | 110.113 | 0 | aperto |

### Spostamenti

| Mesh | ΔL fuel (µm / mm) | Δ % | ΔL assieme (µm / mm) | Δ % | max valore assoluto uᵣ (µm) | Δ % |
| --- | --- | --- | --- | --- | --- | --- |
| coarse | 339.552 / 0.339552 | -0.259 | 382.994 / 0.382994 | -0.092 | 23.148 | +0.552 |
| intermediate | 340.123 / 0.340123 | -0.091 | 383.379 / 0.383379 | +0.008 | 23.051 | +0.131 |
| nominal | 340.266 / 0.340266 | -0.049 | 383.425 / 0.383425 | +0.020 | 23.052 | +0.134 |
| refined | 340.434 / 0.340434 | +0.000 | 383.347 / 0.383347 | +0.000 | 23.021 | +0.000 |

### Von Mises massimo per materiale

| Mesh | Materiale | Interno (MPa) | Terminale inf. (MPa) | Terminale sup. (MPa) | Δ interno % |
| --- | --- | --- | --- | --- | --- |
| coarse | fuel | 22.049 | 11.610 | 11.590 | -12.03 |
| coarse | aluminum | 55.569 | 91.521 | 91.650 | +0.28 |
| coarse | graphite | — | 0.660 | 0.666 | — |
| coarse | sm_disk | — | 40.865 | 40.522 | — |
| intermediate | fuel | 23.511 | 12.489 | 12.374 | -6.19 |
| intermediate | aluminum | 55.579 | 88.815 | 88.870 | +0.30 |
| intermediate | graphite | — | 0.702 | 0.704 | — |
| intermediate | sm_disk | — | 54.331 | 54.039 | — |
| nominal | fuel | 24.140 | 13.303 | 13.191 | -3.68 |
| nominal | aluminum | 55.655 | 87.026 | 87.063 | +0.44 |
| nominal | graphite | — | 0.911 | 0.916 | — |
| nominal | sm_disk | — | 61.673 | 61.373 | — |
| refined | fuel | 25.063 | 16.321 | 16.230 | +0.00 |
| refined | aluminum | 55.412 | 107.707 | 107.784 | +0.00 |
| refined | graphite | — | 2.192 | 2.198 | — |
| refined | sm_disk | — | 84.619 | 84.318 | — |

## FE103

### Preflight delle nuove mesh

| Mesh | Fuel (r × z) | Totale | Fuel | Clad attivo | Metallo totale | Δr fuel (mm) | Δz fuel (mm) | Tag | Potenza FEM (W) | FEM − sorgente (W) | Errore copertura |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| coarse | 12 × 18 | 1188 | 216 | 108 | 542 | 0.367, 1.583 | 21.167 | 14 | 4471.924345826780 | +7.28e-12 | 5.11e-15 |
| intermediate | 18 × 28 | 1754 | 504 | 168 | 650 | 0.367, 0.950 | 13.607 | 14 | 4471.924345826787 | +1.46e-11 | 7.33e-15 |

### Temperatura e gap minimo

| Mesh | Celle | Tmax (K) | ΔT % | r,z Tmax (mm) | Δr assoluto, Δz assoluto Tmax (mm) | Gap min (µm) | Δg % | z gap min (mm) | Δz assoluto gap (mm) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| coarse | 1188 | 442.393 | +0.013 | 2.850, 190.500 | 0.000, 5.292 | 56.644 | -0.007 | 190.500 | 5.292 |
| intermediate | 1754 | 442.255 | -0.018 | 2.850, 190.500 | 0.000, 5.292 | 56.659 | +0.021 | 190.500 | 5.292 |
| nominal | 2370 | 442.317 | -0.005 | 2.850, 179.917 | 0.000, 5.292 | 56.657 | +0.018 | 179.917 | 5.292 |
| refined | 9480 | 442.337 | +0.000 | 2.850, 185.208 | 0.000, 0.000 | 56.647 | +0.000 | 185.208 | 0.000 |

### Temperatura minima e stato del gap

| Mesh | Tmin (K) | h gap (W/m² K) | Gap medio (µm) | Pressione (Pa) | Stato |
| --- | --- | --- | --- | --- | --- |
| coarse | 299.996 | 1589.792 | 64.678 | — | aperto |
| intermediate | 299.996 | 1589.792 | 64.635 | — | aperto |
| nominal | 299.996 | 1589.792 | 64.624 | — | aperto |
| refined | 299.988 | 1589.792 | 64.609 | — | aperto |

### Spostamenti

| Mesh | ΔL fuel (µm / mm) | Δ % | ΔL assieme (µm / mm) | Δ % | max valore assoluto uᵣ (µm) | Δ % |
| --- | --- | --- | --- | --- | --- | --- |
| coarse | 583.854 / 0.583854 | -0.270 | 88.755 / 0.088755 | +0.008 | 35.955 | +0.014 |
| intermediate | 584.818 / 0.584818 | -0.105 | 88.758 / 0.088758 | +0.011 | 35.938 | -0.032 |
| nominal | 585.078 / 0.585078 | -0.060 | 88.759 / 0.088759 | +0.012 | 35.940 | -0.027 |
| refined | 585.432 / 0.585432 | +0.000 | 88.748 / 0.088748 | +0.000 | 35.950 | +0.000 |

### Von Mises massimo per materiale

| Mesh | Materiale | Interno (MPa) | Terminale inf. (MPa) | Terminale sup. (MPa) | Δ interno % |
| --- | --- | --- | --- | --- | --- |
| coarse | fuel | 228.845 | 77.011 | 79.068 | -5.81 |
| coarse | ss304 | 7.526 | 2.488 | 2.550 | -9.56 |
| coarse | graphite | — | 1.797 | 1.837 | — |
| coarse | zirconium | 73.556 | 26.914 | 27.455 | -1.74 |
| intermediate | fuel | 229.228 | 67.556 | 69.422 | -5.65 |
| intermediate | ss304 | 7.541 | 2.172 | 2.229 | -9.38 |
| intermediate | graphite | — | 2.000 | 2.044 | — |
| intermediate | zirconium | 74.346 | 23.271 | 23.735 | -0.68 |
| nominal | fuel | 229.204 | 98.829 | 64.987 | -5.66 |
| nominal | ss304 | 7.542 | 3.192 | 2.077 | -9.36 |
| nominal | graphite | — | 2.051 | 2.096 | — |
| nominal | zirconium | 74.558 | 33.824 | 22.232 | -0.40 |
| refined | fuel | 242.951 | 98.522 | 101.341 | +0.00 |
| refined | ss304 | 8.321 | 3.294 | 3.378 | +0.00 |
| refined | graphite | — | 3.401 | 3.534 | — |
| refined | zirconium | 74.857 | 33.841 | 34.688 | +0.00 |

## Interpretazione e raccomandazione

1. **Tmax nominale.** Sì, è stabile rispetto a questo raffinamento per il valore del massimo. Nominale meno raffinato vale +0.378 K (+0.079%) per FE101 e −0.020 K (−0.005%) per FE103. La localizzazione assiale resta più sensibile, con scarti rispettivamente di 5.927 e 5.292 mm.
2. **Gap minimo nominale.** Sì, il valore è stabile nello stesso confronto. Lo scarto è −0.044 µm per FE101 e +0.010 µm per FE103. La quota cambia di 5.927 e 5.292 mm. Tutte le soluzioni hanno gap aperto. La pressione FE101 è zero in tutte le mesh.
3. **Elongazioni nominali.** Sì, per le metriche di sezione condivise. Gli scarti assoluti relativi nominale–raffinato per fuel/assieme sono 0.049%/0.020% in FE101 e 0.060%/0.012% in FE103.
4. **Quanto rilassare.** Per le sole grandezze globali, le coarse sono il livello più grossolano verificato. FE101 passa da 1942 a 928 celle (−52.2%), con +1.172 K su Tmax, −0.143 µm sul gap minimo, −0.882 µm sull’elongazione fuel e +0.552% sul massimo spostamento radiale rispetto al raffinato. FE103 passa da 2370 a 1188 celle (−49.9%), con +0.056 K, −0.004 µm, −1.578 µm e +0.014% rispettivamente. Le posizioni assiali dei due estremi restano da circa 5 a 9 mm dal raffinato sulle mesh non raffinate. I risultati quantificano questi scarti e non stabiliscono una soglia di accettazione fisica o regolatoria. Mesh più grossolane non sono state valutate.
5. **Stress interni.** FE101 mostra una tendenza coerente verso il raffinato nel fuel, con −12.03% coarse, −6.19% intermediate e −3.68% nominale. L’Al interno varia entro 0.44% rispetto al raffinato nelle tre griglie. FE103 presenta un gruppo coarse–intermediate–nominale vicino a 229 MPa nel fuel e 7.54 MPa nell’SS304, seguito da 242.95 e 8.32 MPa nel raffinato. Gli scarti nominali di −5.66% e −9.36% mostrano che la stabilità apparente sulle griglie più larghe non basta a stabilire la convergenza dei picchi. La barra Zr nominale è a −0.40%.
6. **Terminali.** I picchi restano mesh-sensitive e alcune sequenze non sono monotone. Per esempio il massimo superiore in Al FE101 sale da 87.063 MPa nominale a 107.784 MPa raffinato. In FE103, con le bande fisse dello studio, il massimo superiore del fuel passa da 64.987 a 101.341 MPa e quello SS304 da 2.077 a 3.378 MPa. La posizione del centro della cella che contiene il picco può cambiare fra griglie. Per un seguito orientato allo stress servono profili o medie su regioni fisse oltre ai massimi.
7. **Mesh consigliata per il coupling.** Per FE101 **intermediate 18 × 24** come compromesso per i calcoli termo-meccanici di routine, con il 26.6% di celle totali in meno rispetto al nominale e +0.341 K su Tmax rispetto al raffinato. Usare **coarse 12 × 15** per screening di grandezze globali quando gli scarti misurati sono compatibili con l’uso. Per FE103 **coarse 12 × 18** è la scelta iniziale per quelle grandezze globali: l’intermediate non riduce sistematicamente gli scarti e non recupera i picchi di stress del raffinato. Per entrambi, mantenere il raffinato come termine di confronto quando l’obiettivo è valutare stress locali o localizzare gli estremi in (z). Per la fase successiva conviene fissare la mesh FEM in funzione della metrica d’interesse prima di variare la risoluzione della sorgente OpenMC.

## Riproducibilità e integrità

I file `preflight.json`, `effective_input.yaml`, `metrics.json`, `mesh.msh` e `run.log` sono nelle directory dei quattro casi. [Dati e delta numerici](results/convergence.json) · [Driver](run_study.py) · [Generatore delle tabelle](make_tables.py)

I dati di confronto nominali e raffinati sono conservati come JSON compatti in `results/`. I campi originali usati per ricalcolare le bande erano già disponibili in `/tmp/fe101-reference.cXevIO/final` e `/tmp/fe103-static.yBm3oV/final`. I campi nominali corrispondono byte per byte ai campi del meeting nel repository. Il JSON FE101 archiviato coincide integralmente con quello del repository. Nel JSON FE103 le voci nominale e raffinata B coincidono e le sole differenze riguardano due coordinate aggiunte successivamente alla sezione derivata B−A. Lo studio non copia gli HDF5 o gli NPZ di campo. I JSON normalizzati e le tabelle restano leggibili anche se la cache in `/tmp` viene rimossa.

Il confronto SHA-256 prima/dopo su tutti i 3098 file in `z3st/cases` coincide. Anche lo status fuori dallo studio coincide con quello iniziale. Le modifiche e i file non tracciati già presenti sono conservati. [Esito dei controlli](results/integrity.txt) · [Output finale di git status --short](results/status.after.txt)
