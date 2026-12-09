# TRIGA Pavia — indice di simulazioni e risultati

Le due basi complete sono in [`z3st/triga/regression/fe101`](z3st/triga/regression/fe101/) e [`z3st/triga/regression/fe103`](z3st/triga/regression/fe103/). La [guida alle basi](z3st/triga/regression/README.md) indica quali file modificare e quali run usa la convergenza.

In VS Code, aprire [`z3st/triga/`](z3st/triga/) per trovare insieme i casi TRIGA. `regression/` contiene le due basi complete, `verification/` contiene le prove mirate e gli archivi neutronici, e `studies/` contiene gli studi parametrici. Per leggere i risultati della tesi, partire dal riferimento del singolo elemento.

## Ristrutturazione del 9 dicembre 2026

- **Una base per elemento.** Ciascuna cartella FE101 e FE103 contiene gli input da leggere in VS Code, le condizioni al contorno, le schede materiali, una mesh Gmsh consultabile e `Allrun`, che chiama il comando standard `python3 -m z3st`. Prima di rilanciare dopo una modifica geometrica, rigenerare la mesh. La [guida alle basi](z3st/triga/regression/README.md) distingue input, output e verifiche.
- **Un solo percorso per i casi attivi.** Le simulazioni TRIGA sono state spostate sotto `z3st/triga/`. Le cartelle preesistenti e gli studi alla radice sono stati rimossi, senza collegamenti di compatibilità. Gli studi leggono le basi esistenti e salvano gli input effettivi e i risultati delle proprie varianti. L'identità di due YAML non prova l'identità delle simulazioni, perché mesh o sorgente possono variare.
- **Gli archivi documentano le esecuzioni precedenti.** I prototipi e i report sono sotto `archive/` nelle due basi. Il vecchio test del tratto attivo FE101 è stato rimosso, con i file versionati recuperabili dal commit `24ab358` e un archivio locale fuori repo per le modifiche e gli output non versionati. Il controllo FIMA sul tratto attivo usa i propri input.
- **Basi attive e risultati di tesi sono identificati separatamente.** Il riferimento archiviato FE101 è a 3500 h, mentre l'input FE101 del working tree durante il riordino è a 0 s. FE103 usa il deposito statico 3×10 da B1, seriale 10901, ricavato dallo screening 2013. Il nuovo avvio standard legge i watt dal [JSON già archiviato](z3st/triga/regression/fe103/archive/static/results.json). Non serve un nuovo trasporto OpenMC. I due `plot.py` sono script lineari per leggere i VTU già prodotti.
- **Uso nel percorso di tesi.** Prima di chiedere un nuovo run, individuare quale YAML definisce il caso, quale mesh viene caricata e da dove proviene la sorgente. Per spiegare un risultato, partire dai campi del VTU e dal piccolo script di estrazione, poi risalire al modello o al metodo di trasferimento.

| Domanda | Caso o archivio | Risultati da aprire |
|---|---|---|
| Qual è il riferimento FE101 a 3500 h? | [FE101 completo di riferimento](z3st/triga/regression/fe101/archive/reference/REFERENCE_REPORT.md) | [JSON con full nominale, segmento e full raffinato](z3st/triga/regression/fe101/archive/reference/reference_results.json) |
| Qual è il riferimento FE103 con sorgente OpenMC statica? | [FE103 completo, accoppiamento statico](z3st/triga/regression/fe103/archive/static/STATIC_COUPLING_REPORT.md), caso B | [JSON con varianti nominali e raffinate](z3st/triga/regression/fe103/archive/static/results.json) |
| Quanto contano mesh FEM e discretizzazione dei tally? | [Fase 1, mesh FEM](z3st/triga/studies/mesh_convergence_study/REPORT.md) e [Fase 2, risoluzione OpenMC](z3st/triga/studies/openmc_resolution_study/REPORT.md) | [Tabelle FEM](z3st/triga/studies/mesh_convergence_study/results/tables.md) e [risultati della Fase 2](z3st/triga/studies/openmc_resolution_study/results/) |
| Quali risultati sono stati preparati per la riunione? | [Sintesi FE101 e FE103](z3st/triga/verification/fuel_element/meeting_package/FE101_FE103_TECHNICAL_SYNTHESIS.md) | [Audit e provenienza](z3st/triga/verification/fuel_element/meeting_package/FINAL_MEETING_AUDIT.md) |

## Modelli Z3ST e verifiche

| Cartella | Ruolo |
|---|---|
| [studies/triga_pin](z3st/triga/studies/triga_pin/) | Studio di pin TRIGA 103/104 con profilo assiale di potenza, distinto dal modello completo FE103. |
| [fe101_full_2D](z3st/triga/regression/fe101/archive/uniform) | Prototipo completo con terminali e conduttanza del gap fissa. |
| [fe101_full_2D_native](z3st/triga/verification/fuel_element/fe101_full_2D_native/) | Varianti A/B/C del prototipo con potenza e FIMA native secondo la variante. |
| [fe101_full_2D_thermal_controls](z3st/triga/verification/fuel_element/fe101_full_2D_thermal_controls/) | Controlli su terminali, conducibilità del fuel e legge del gap. |
| [fe101_axial_elongation](z3st/triga/verification/fuel_element/fe101_axial_elongation/) | Estrazione degli allungamenti dal caso a tratto attivo già archiviato. |
| [fe103_full_2D](z3st/triga/regression/fe103/archive/uniform) | Baseline geometrica e verifiche termoelastiche a potenza prescritta, incluso il controllo freddo. |
| [fe103_full_2D_swelling](z3st/triga/verification/fuel_element/fe103_full_2D_swelling/) | Sensibilità allo swelling con FIMA prescritta e verifica separata di espansione libera. |

Le verifiche FE101 in `verification/coupling/` documentano passaggi distinti. [FIMA nativa](z3st/triga/verification/coupling/fe101_native_fima/) verifica il trasferimento della FIMA, [potenza nativa](z3st/triga/verification/coupling/fe101_native_power/) verifica anche la sorgente termica, [ablazione](z3st/triga/verification/coupling/fe101_swelling_ablation/) e [sensibilità](z3st/triga/verification/coupling/fe101_swelling_sensitivity/) isolano lo swelling, e lo [stress test di potenza](z3st/triga/verification/coupling/fe101_power_stress_test/) esplora la risposta al carico. Il modello completo legge gap, contatto e riferimenti alle sorgenti dal proprio [input FE101](z3st/triga/regression/fe101/input.yaml).

## Sorgenti e archivi OpenMC

| Cartella | Ruolo |
|---|---|
| [fe101_geometry_static](z3st/triga/verification/neutronics/fe101_geometry_static/) | Geometria e sorgenti statiche. |
| [fe101_axial_static](z3st/triga/verification/neutronics/fe101_axial_static/) | Verifica della discretizzazione assiale in condizioni statiche. |
| [fe101_radial_depletion](z3st/triga/verification/neutronics/fe101_radial_depletion/), [fe101_5x5_depletion](z3st/triga/verification/neutronics/fe101_5x5_depletion/), [fe101_10x10_depletion](z3st/triga/verification/neutronics/fe101_10x10_depletion/) | Studi di depletion con discretizzazioni diverse. Il 10×10 è la sorgente archiviata usata dal riferimento FE101 a 3500 h. |
| [fe_position_screening_2013](z3st/triga/verification/neutronics/fe_position_screening_2013/) | Screening statico 2013. Sorgente FE103 B1, seriale 10901, per il caso statico e la Fase 2. |

## Riusi e copie verificate

- **Fase 1.** Quattro solve nuovi, coarse e intermediate per ciascun elemento. I JSON nominali e raffinati in [`results/`](z3st/triga/studies/mesh_convergence_study/results/) derivano dal post-processing dei campi archiviati dei riferimenti full. Il [report](z3st/triga/studies/mesh_convergence_study/REPORT.md) indica le varianti di origine.
- **Fase 2.** I tre solve per elemento riusano una sola mesh FEM della Fase 1, `fe101_intermediate` e `fe103_coarse`. Le sorgenti sono rispettivamente la mappa archiviata, la mappa grossolana del pilot A e quella fine dello stesso pilot A. Le directory dei pilot B contengono configurazioni predisposte. Il [report](z3st/triga/studies/openmc_resolution_study/REPORT.md) e il [README di riproduzione](z3st/triga/studies/openmc_resolution_study/README.md) indicano quali run sono stati eseguiti.
- **Copie identiche per SHA-256.** FE101 coarse e intermediate hanno gli stessi `effective_input.yaml` e `boundary_conditions.yaml` nella Fase 1. I tre `effective_input.yaml` FE101 della Fase 2 coincidono fra loro. Per FE103 coincidono i due `effective_input.yaml` della Fase 1 e tutti e tre quelli della Fase 2. Il confronto riguarda i file indicati. Mesh e sorgente possono essere fornite dal runner separatamente dall'input YAML.

I runner, la suite di regressione e gli input riutilizzabili puntano alle directory reali sotto `z3st/triga/`. I JSON di metriche e preflight conservano i percorsi originali come provenienza delle esecuzioni. Alcuni archivi e run sono locali o ignorati da Git e vanno recuperati separatamente in un altro checkout.
