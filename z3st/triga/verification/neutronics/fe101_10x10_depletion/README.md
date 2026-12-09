# FE101 B1 — preparazione depletion 10×10, NON eseguita

Caso separato costruito in memoria dalla preparazione validata `../fe101_5x5_depletion/prepare_geometry.py`. Il caso 5×5 e ZEST non sono modificati. Nessun commit, trasporto, inizializzazione CoupledOperator o depletion.

Notebook: `triga_single_FE101_B1_1965_10x10_CLEAN.ipynb`. Tutti i flag sono False: RUN_DEPLETION, RUN_POSTPROCESS, RUN_BENCHMARKS, EXPORT_PREPARED_INPUTS. I validatori abilitano solo l'esportazione XML della preparazione, senza operatori o run. Gli XML verificati sono in `preparation/prepared_inputs/`.

## A–E: domini, geometria e conservazione

100 materiali Fuel101_B1_r01_z01 … Fuel101_B1_r10_z10; ordine radiale esterno, assiale interno. ID distinti, una cella e una sola istanza fisica ciascuno. Tutti depletable=True; tutte le altre FE non depletabili. Composizione e S(a,b) clonate dal 5×5, rho=6.3 g/cm³, T=294 K, H/Zr=0.994903480489389.

Raggi (cm, solo rappresentazione arrotondata; codice usa 1.791*sqrt(i/10)):

`0, 0.566363928936157, 0.800959549540425, 0.980971100491752, 1.13272785787231, 1.26642824510511, 1.3873026346115, 1.49845810752253, 1.60191909908085, 1.69909178680847, 1.791`

Quote (cm), generate con aritmetica Decimal a partire da 10.20 e passo (45.76−10.20)/10:

`10.200, 13.756, 17.312, 20.868, 24.424, 27.980, 31.536, 35.092, 38.648, 42.204, 45.760`

La generazione Decimal mantiene i confini comuni identici, anche in rappresentazione floating point, al 5×5. Non si arrotondano i raggi. Il volume fisico è π·1.791²·35.56 = 358.346194419294 cm³, coerente col valore 358.346194419 cm³ fornito. Volume nominale per dominio: 3.58346194419294 cm³; massa fuel per dominio: 22.575810248416 g; massa U per dominio: 0.00180642610509426 kg. Minime variazioni numeriche dei volumi geometrici sono controllate con tolleranza relativa 1e−14.

Gap He 1.791–1.804 cm; clad Al 1.804–1.880 cm. Si riusano cilindro fuel esterno e piani estremi originali. Snapshot delle celle/materiali non target e verifiche di localizzazione coprono fuel, gap, clad e 60 FE101 ordinarie.

Conservazione: fuel totale 2257.58102484155 g; U iniziale totale 0.180642610509426 kg. Confronto di ogni inventario isotopico contro il 5×5; risultati misurati in `validation_summary.json` e `preparation_report.json`. `domains_10x10.csv` elenca tutti i 100 domini con geometria, ID, volumi, masse e denominatori iniziali; il rapporto JSON contiene anche gli inventari per isotopo.

Mapping (r,z) → ((r+1)//2,(z+1)//2). Coppie (1,2), (3,4), (5,6), (7,8), (9,10) per entrambi gli assi. Confini condivisi identici con assert di uguaglianza esatta; 25 blocchi da quattro domini. Ogni blocco ricostruisce volume, massa fuel, massa U, atomi U+Zr e inventario di ciascun isotopo del dominio 5×5 a precisione macchina. Verificate anche le somme delle coppie radiali e assiali.

## Configurazione della futura run

Whole-reactor power 250000 W; Predictor, 20×175 h = 3500 h; 5000 particles, 30 batches, 10 inactive. normalization_mode='energy-deposition', diff_burnable_mats=False, write_rates=True, final_step=True. Richiesta directory nuova `preparation/run_3500h_ED/`. Nessun operatore viene costruito con RUN_DEPLETION=False.

Per una futura esecuzione autorizzata esportare prima gli input e l'audit. Il notebook usa OPENMC_CROSS_SECTIONS e OPENMC_CHAIN_FILE; in questa workspace dati disponibili in `/home/simone/openmc_data/`. Il Python con OpenMC è `/home/simone/miniconda3/envs/openmc/bin/python`. In questo sandbox l'import MPI richiede `MPI4PY_RC_INITIALIZE=0` per i controlli Python; questo non verifica la futura capacità di eseguire un trasporto MPI.

## Postprocessing: 100×21=2100 record

`postprocess_2d(run_directory, preparation_audit)` richiede risultati reali H5 e 21 statepoint, incluso n20 finale. Scrive domain_history.csv/json e zest_FIMA_2D_10x10.csv completi: tempo, indici, geometria/volume, U235/U238/Pu239/Cs137 [atomi], fissioni/s (somma di tutti i nuclidi fissionabili in chain), fissioni cumulative, heating-local [eV/source], potenza locale [W], energia locale cumulativa [J], FIMA, %FIMA e BU [MWd/kgU]. `fission_rates_by_nuclide.csv` contiene le rate per nuclide, dominio e tempo.

FIMA = cumulative_fissions / atomi iniziali(U+Zr), H escluso. BU = energia depositata / (8.64e10 × massa U iniziale in kg). Integrazione BOS a endpoint sinistro coerente con Predictor; non è un conteggio esatto integrato Bateman. Il trasporto finale non aggiunge un intervallo. Nessuna conversione BU→FIMA.

Il CSV presente alla radice è un template di sole intestazioni, privo di risultati inventati. La futura funzione scrive i 2100 record in `run_3500h_ED/postprocessing/zest_FIMA_2D_10x10.csv`. Nessun accoppiamento ZEST è eseguito.

## F: convergence study

`aggregate_10x10_to_5x5(history)` somma quantità estensive nei blocchi 2×2 e ricalcola FIMA/BU dai denominatori sommati. Non somma le FIMA. Produce 25×21=525 record.

`compare_convergence(run_directory, preparation_audit, five_by_five_history=None)` produce:

1. `aggregated_10x10_to_5x5.csv`: confronto sulla stessa geometria con la futura depletion 5×5, fornita esplicitamente come domain_history.csv.
2. `axial_10_history.csv` e `axial_10_initial_normalized.csv`: profilo a 10 sezioni. `axial_pairs_vs_static_5.csv` confronta le coppie al tempo iniziale con lo statico a 5 zone tramite densità di fissione/potenza normalizzate; FIMA(0)=0, si usa anche dFIMA/dt.
3. `radial_10_history.csv`: profilo a 10 anelli. `radial_pairs_vs_previous_5rings.csv`: confronto a tutti i 21 tempi con la precedente depletion radiale, dopo aggregazione in coppie.
4. `local_5x5_resolution_differences.csv`: differenze locali su geometria comune; `fine_local_vs_coarse_cell.csv`: variazione dei 100 domini rispetto al corrispondente dominio coarse, assunto costante al suo interno.
5. `convergence_summary.json`: massimo valore assoluto e RMS delle differenze relative locali, per tempo e per FIMA/BU; differenza dei massimi FIMA nativi e aggregati; posizioni geometriche di tutti i massimi a pari valore; differenze assolute/relative di FIMA media FE e BU medio FE. Medie pesate rispettivamente con atomi U+Zr iniziali e massa U iniziale.
6. `FE_mean_resolution_differences.csv`: confronto delle medie FE nei 21 tempi.

Differenza relativa = (fine−reference)/reference. Riferimenti nulli danno NaN nei CSV; metriche JSON null se nessun dominio è definito (es. t=0). RMS non pesato sulle celle uguali, escludendo riferimenti zero. Confronto di tempi/indici/volumi/confini/denominatori prima del confronto fisico. Senza futura depletion 5×5 il rapporto segnala confronto pendente; restano disponibili i benchmark precedenti. Errori Monte Carlo, covarianza e integrazione temporale non propagati: metriche diagnostiche, non test di significatività.

## G: controlli e limiti prima della run

Validazione geometria/conservazione passata; test sintetico passata su 2100 record, rate di U235/U238/Pu239, integrali FIMA/BU e ricostruzione coarse. I dati sintetici restano in directory temporanee eliminate. Eseguire dalla directory del caso:

```
python build_notebook.py
MPI4PY_RC_INITIALIZE=0 python validate_preparation.py
MPI4PY_RC_INITIALIZE=0 python validate_postprocessing_synthetic.py
```

Per i due controlli impostare le variabili OPENMC_CROSS_SECTIONS/OPENMC_CHAIN_FILE e usare Python con OpenMC. Nessun problema geometrico/materiale rilevato. La depletion 5×5 futura non è disponibile; le prestazioni e l'incertezza statistica del trasporto 10×10 non sono ancora valutate.
