# FE101 e FE103 full-2D assialsimmetrici

Le metriche nominali si riferiscono al full-FE101 reference con swelling e al full-FE103 statico, caso B, con swelling disattivato. Gli ingressi neutronici provengono da due configurazioni distinte. Le differenze nella tabella **non misurano l'effetto del tipo di elemento a parità di stato neutronico**.

| Categoria | FE101 full reference | FE103 full static, caso B |
|---|---|---|
| Geometria radiale | Fuel pieno di raggio 17.910 mm. Tubo Al con raggi interno/esterno 18.040/18.800 mm e parete 0.760 mm. Gap iniziale 130 µm. | Fuel anulare 2.850–18.200 mm con barra centrale di Zr. Tubo SS304 con raggi interno/esterno 18.290/18.800 mm e parete nominale di 0.510 mm documentata nella Fig. 2.6 di Chiesa. Gap nominale derivato di 90 µm. Nel CSG neutronico la parete efficace è 0.60 mm e il gap non è risolto. |
| Geometria assiale | Fuel 355.6 mm. Grafite inferiore/superiore 100.7/99.4 mm, due dischi Sm da 1.3 mm, chiusure da 12.7 mm. Estensione modellata 693.1 mm dal piano superiore della griglia alla punta superiore. | Fuel 381.0 mm. Grafite inferiore/superiore 88.1/87.4 mm, nessun disco Sm. Spazio superiore 3.0 mm, chiusure 13.9/13.6 mm, perni 62.0/71.6 mm, lunghezza punta–punta derivata 720.6 mm. Nel CSG la lunghezza griglia–punta è 695.2 mm. |
| Materiali | U–ZrH con H/Zr ≈ 1, cladding Al1100, grafite e regioni Sm con proprietà surrogate. | U–ZrH con H/Zr ≈ 1.6, cladding SS304 generico, Zr-702 e grafite AXF-5Q come surrogati. |
| Ingresso neutronico | q''' nativo 10×10, min/media/max volumetrica 9.220/14.695/21.929 MW/m³ nel fuel e 5265.814 W integrati. FIMA nativa 10×10, intervallo 9.317×10⁻⁵–2.240×10⁻⁴, media pesata sull'inventario iniziale 1.531×10⁻⁴. | q''' heating-local 3×10, min/media/max volumetrica 6.738/11.563/16.640 MW/m³, 4471.924 W integrati. FIMA locale assente. |
| Stato irraggiamento | Snapshot archiviato a 3500 h del caso FE101 B1, relativo alla configurazione 1965. | Risultato statico dello screening 2013, FE103 B1 seriale 10901, normalizzato a 250 kW di core. Tempo di irraggiamento e burnup locale assenti. |
| Risultati termici | Tmax **481.174 K** nel fuel a r = 0, z = 189.653 mm. | Tmax **442.317 K** nel fuel a r = 2.850 mm, z = 179.917 mm. A potenza uguale, passare da sorgente uniforme alla mappa nativa aumenta Tmax di 27.467 K sulla mesh nominale e 27.505 K sulla raffinata. |
| Gap deformato | Min/media/max 105.244/110.148/129.916 µm. Min a z = 189.653 mm. Pressione di contatto nulla nel calcolo. | Min/media/max 56.657/64.624/85.093 µm. Min a z = 179.917 mm. Gap aperto nel calcolo con conduttanza fissa. |
| Risultati meccanici | ΔL fuel/tubo/assieme 0.340266/0.361230/0.383425 mm. Max \|ur\| 23.052 µm. VM max nell'interno attivo fuel/clad 24.140/55.655 MPa. | ΔL fuel/tubo/assieme 0.585078/0.071020/0.088759 mm. Max \|ur\| 35.940 µm. VM max nell'interno attivo fuel/clad 229.204/7.542 MPa. |
| Swelling | Attivo nel fuel con eigenstrain isotropa ε = FIMA e ΔV/V = 3 FIMA. | Disattivato in B. Caso separato con sensibilità uniforme e test di espansione libera, applicati al solo fuel anulare. |
| Limiti | Proprietà surrogate e interfacce terminali solidali. Conduttanza del gap aggiornata con grandezze medie globali. Picchi terminali sensibili alla mesh. | Proprietà surrogate, conduttanza del gap fissa, accoppiamento meccanico fuel–barra semplificato, cavità superiore adiabatica. Picchi terminali sensibili alla mesh. |

Le coordinate z sono riferite alla base del fuel attivo. Gli allungamenti sono differenze delle medie di sezione di uz tra le due facce, pesate con 2πr. I profili mostrano valori su linee rappresentative. Per FE101 il tubo è misurato tra le chiusure, mentre l’allungamento dell’assieme è misurato tra le facce dei perni. Il criterio di 3.2 mm resta da qualificare per geometria, appoggi e condizioni di esercizio prima di poterlo usare per una valutazione di sicurezza.

I massimi di von Mises nell'interno attivo si riferiscono alla mesh nominale e alle regioni di estrazione definite nei report originari. Per FE101 il picco terminale nel tubo sale da 87.063 a 107.784 MPa con il raffinamento. Per FE103 i picchi terminali inferiore/superiore del fuel passano da 63.243/64.987 a 79.546/81.809 MPa e quelli del clad da 2.024/2.077 a 2.712/2.781 MPa. Nell'interno attivo FE103 il massimo passa a 242.951/8.321 MPa per fuel/clad. I picchi puntuali restano inadatti a un giudizio di integrità.

## FE103, sensibilità uniforme

FIMA uniforme prescritta a fini numerici. Il riferimento B è riprodotto dal controllo a FIMA zero. Tra i due estremi della sensitivity gap minimo e ΔL fuel passano rispettivamente da 56.657 a 51.337 µm e da 0.585078 a 0.697392 mm. Tmax resta a 442.317 K in tutti e sei i punti, coerentemente con la conduttanza fissa e l'assenza di feedback termo-meccanico locale del gap. Tutti i gap verificati rimangono aperti. Il test indipendente di espansione libera a FIMA = 1.5×10⁻⁴ riproduce 57.150 µm di allungamento e 2.730 µm di espansione radiale al bordo esterno del fuel. [Valori per ciascun punto e test](../fe103_full_2D_swelling/SWELLING_VERIFICATION_REPORT.md)

## Assunzioni e limiti

Quando le evidenze differiscono, lo Status segue l'ordine FE101 / FE103.

| Quantity | FE101 | FE103 | Status | Action needed |
|---|---|---|---|---|
| Geometry source | Quote del CSG OpenMC Pavia | Quote nominali Chiesa Fig. 2.6 | DERIVED / DOCUMENTED | Recuperare disegni di fabbricazione, quote interne e tolleranze. |
| Initial gap | 130 µm da raggi del modello | 90 µm da OD nominali e spessore di 0.51 mm | DERIVED | Recuperare ID clad, OD fuel, tolleranze e metrologia del singolo elemento. |
| Terminal interfaces | Strati solidali e materiali terminali semplificati | Contatti inferiori e barra solidali, cavità superiore adiabatica | ASSUMED | Verificare appoggi, giochi, finiture e contatti termici assiali. |
| Gap conductance | Legge Gas da temperatura e gap deformato medi, al nominale ≈1442 W/(m² K) | Valore fisso ≈1590 W/(m² K) | VERIFIED / ASSUMED | Documentare gas e pressione e valutare sensibilità al feedback termo-meccanico per FE103. |
| Fuel thermal properties | k(T) = 18 + 0.0085(T − 273.15) W/(m K), T in K, verificata nel coupling | k = 18 W/(m K), prototipo | VERIFIED / ASSUMED | Recuperare o qualificare proprietà per composizione e temperatura. |
| Swelling correlation | ΔV/V = 3 FIMA attiva | Stessa correlazione verificata con espansione libera e sensitivity | VERIFIED | Validare la correlazione su dati sperimentali pertinenti ai due rapporti H/Zr. |
| FIMA availability | Locale 10×10, snapshot a 3500 h | Manca la storia FIMA locale 3×10 | VERIFIED / MISSING | Recuperare fissioni cumulative e inventari iniziali U+Zr FE103 per dominio e storia. |
| Hydrogen redistribution | Assente | Assente | MISSING | Stabilire se rilevante e quali dati servono per qualificarla. |
| Irradiation-dependent material properties | Assenti | Assenti | MISSING | Cercare proprietà di fuel e clad con dipendenza dall'irraggiamento. |
| Terminal stress peaks | Dipendenza dalla mesh misurata | Dipendenza dalla mesh misurata | VERIFIED | Qualificare geometria e contatti locali prima di usare i picchi puntuali. |

## Risultati e riproducibilità

- [Reference FE101, verifica termica e meccanica](../../../regression/fe101/fe101_full_2D_reference/REFERENCE_REPORT.md)
- [Baseline geometrico FE103](../../../regression/fe103/fe103_full_2D/FE103_AUDIT_AND_VERIFICATION.md)
- [Confronto FE103 a potenza uguale, mesh nominale e raffinata](../../../regression/fe103/fe103_full_2D_static/STATIC_COUPLING_REPORT.md)
- [Verifica e sensibilità dello swelling FE103](../fe103_full_2D_swelling/SWELLING_VERIFICATION_REPORT.md)

Le figure in `figures/` sono disponibili in PNG e PDF. `make_figures.py` le rigenera da risultati salvati con Python, NumPy, h5py e Matplotlib. `data/fe103_B_maps.npz` è una copia del file mappe nominale B salvato dal post-processing precedente. L'interpolazione nelle mappe di temperatura riguarda la visualizzazione del campo nodale.
