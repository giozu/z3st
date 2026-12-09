# Audit finale del meeting package FE101 + FE103

**Esito complessivo: PASS. Meeting package ready: YES.**

## Controlli e correzioni

Ho ricontrollato la sintesi, la scaletta, le tabelle e le cinque tavole contro i risultati nominali e raffinati archiviati. I valori già riportati concordano con le sorgenti agli arrotondamenti esposti. Il controllo indipendente delle mappe ha reintegrato i coefficienti per cella con il volume anulare π(rₒ² − rᵢ²)Δz. Si ottengono 5265.814463925 W per FE101 e 4471.924345827 W per FE103. Le coordinate dei massimi nodali coincidono con quelle riportate nei JSON. La copia NPZ FE103 coincide byte per byte con l'archivio nominale B.

Ho corretto alcune omissioni e ambiguità nel solo pacchetto della riunione:

- Aggiunta la media volumetrica di q‴ per FE101. Specificata la differenza tra parete nominale Chiesa FE103 da 0.51 mm e parete efficace CSG da 0.60 mm. Esplicitati i riferimenti delle lunghezze.
- Precisato che il criterio di 3.2 mm richiede una verifica di applicabilità e che per ricavare FIMA servono sia le fissioni cumulative sia gli inventari iniziali per dominio.
- Chiariti i titoli sullo stato dello swelling e sulla sensitivity numerica. Distinte le due tracce dell'asse FE103 ai lati del vano libero e annotata la quota del gap minimo. Rigenerati solo i grafici dai campi salvati.

Le mappe riportano r e z in mm, con scala radiale amplificata. q‴ è in MW/m³, T in K e FIMA è adimensionale, espressa in 10⁻⁶. I profili usano z dal fondo del fuel attivo e gap e uz in µm. La sensitivity usa gap in µm e ΔL in mm. Gli allungamenti tabulati sono differenze delle medie di sezione, pesate con 2πr. La distanza verticale tra estremi di una traccia a r singolo non sostituisce questa metrica.

## Valori definitivi

I valori si riferiscono alle mesh nominali, salvo indicazione esplicita. Le posizioni sono espresse come (r, z) dal fondo del fuel.

| Grandezza | FE101 full reference | FE103 full static, B |
|---|---:|---:|
| Origine dei dati | Depletion archiviata FE101 B1, configurazione 1965, 3500 h, swelling ON | Screening statico 2013, B1 seriale 10901, swelling OFF |
| Potenza integrata fuel (W) | 5265.814464 | 4471.924346 |
| q‴ min/media volumetrica/max nel fuel (MW/m³) | 9.220 / 14.695 / 21.929, 10×10 | 6.738 / 11.563 / 16.640, 3×10 |
| FIMA nativa min/media pesata per inventario/max | 9.316717×10⁻⁵ / 1.530609×10⁻⁴ / 2.239971×10⁻⁴ | Mancante |
| Tmax nel fuel (K) | 481.174 | 442.317 |
| Posizione Tmax (mm) | (0, 189.653) | (2.850, 179.917) |
| Gap iniziale (µm) | 130 | 90 nominale, derivato |
| Gap deformato min/media/max (µm) | 105.244 / 110.148 / 129.916 | 56.657 / 64.624 / 85.093 |
| z gap minimo/massimo (mm) | 189.653 / 355.600 | 179.917 / 0 |
| Conduttanza gap, W/(m² K) | 1442.356 al punto operativo con legge Gas. Active-only 1407.244. | 1589.792, fissa |
| ΔL fuel/tubo/assieme (mm) | 0.340266 / 0.361230 / 0.383425 | 0.585078 / 0.071020 / 0.088759 |
| Max assoluto ur (µm) | 23.052 | 35.940 |
| Max von Mises interno attivo fuel/clad (MPa) | 24.140 / 55.655 | 229.204 / 7.542 |
| Controllo bilancio energetico nominale, valore assoluto (W) | 8.52×10⁻⁶ | 1.17×10⁻⁵ |

**FE101.** Fuel pieno di raggio 17.910 mm e lunghezza 355.6 mm. Tubo Al1100 con raggi 18.040/18.800 mm e parete 0.760 mm. Grafite inferiore/superiore 100.7/99.4 mm, due dischi Sm da 1.3 mm, chiusure da 12.7 mm, 693.1 mm dal piano superiore della griglia alla punta. La lunghezza di misura del tubo è tra le chiusure. Sul solo tratto attivo ΔL tubo = 0.341167 mm. Pressione di contatto nulla nel riferimento. Il picco terminale in Al varia da 87.063 a 107.784 MPa dal nominale al raffinato. [Reference](../../../regression/fe101/fe101_full_2D_reference/REFERENCE_REPORT.md) · [Dati JSON](../../../regression/fe101/fe101_full_2D_reference/reference_results.json) · [Geometria sorgente](../../../regression/fe101/fe101_full_2D/FULL_FE101_PROTOTYPE_REPORT.md) · [Coupling nativo, potenza e FIMA](../../coupling/fe101_native_power/PHASE2_REPORT.md) · [Coupling FIMA](../../coupling/fe101_native_fima/PHASE1_REPORT.md)

**FE103.** Fuel anulare di raggi 2.850–18.200 mm e lunghezza 381.0 mm. SS304 con OD 37.60 mm e parete 0.51 mm documentati nella Fig. 2.6. Da questi si derivano ID 36.58 mm e gap nominale 90 µm rispetto all'OD fuel di 36.40 mm. Grafite inferiore/superiore 88.1/87.4 mm, vano superiore 3.0 mm, chiusure 13.9/13.6 mm, perni 62.0/71.6 mm. Lunghezza nominale punta–punta 720.6 mm. Il CSG neutronico risolve 695.2 mm dal piano griglia alla punta con parete efficace da 0.60 mm e gap radialmente collassato. A potenza uguale B−A vale +27.467 K sulla mesh nominale e +27.505 K sulla raffinata. Nel raffinato B il Tmax e il gap minimo cadono a z = 185.208 mm. I picchi terminali inferiore/superiore nominali → raffinati sono 63.243/64.987 → 79.546/81.809 MPa nel fuel e 2.024/2.077 → 2.712/2.781 MPa nel clad. [Baseline Chiesa](../../../regression/fe103/fe103_full_2D/FE103_AUDIT_AND_VERIFICATION.md) · [Coupling statico](../../../regression/fe103/fe103_full_2D_static/STATIC_COUPLING_REPORT.md) · [Dati JSON](../../../regression/fe103/fe103_full_2D_static/results.json)

**FE103, sensitivity numerica.** FIMA uniforme prescritta a 0, 5×10⁻⁵, 10⁻⁴, 1.5×10⁻⁴, 2×10⁻⁴ e 3×10⁻⁴. Gap minimo in µm, rispettivamente 56.657, 55.771, 54.884, 53.997, 53.111 e 51.337. ΔL fuel in mm, rispettivamente 0.585078, 0.603797, 0.622516, 0.641235, 0.659954 e 0.697392. Tmax = 442.317 K per tutti i punti. C0 riproduce B e il test indipendente di espansione libera dà ΔL = 57.150 µm e ur esterno = 2.730 µm a FIMA = 1.5×10⁻⁴. [Report swelling](../fe103_full_2D_swelling/SWELLING_VERIFICATION_REPORT.md) · [Dati JSON](../fe103_full_2D_swelling/results.json)

## Otto caveat per venerdì

1. FE101 a 3500 h e FE103 statico 2013 rappresentano stati neutronici differenti. La tabella affianca risultati condizionati da ingressi e modelli diversi.
2. FE103 ha q‴ nativa e manca la FIMA locale. Le FIMA uniformi sono esclusivamente parametri di sensitivity.
3. Il gap FE103 da 90 µm è derivato da quote nominali. La parete efficace CSG da 0.60 mm è una semplificazione neutronica. Servono tolleranze e metrologia.
4. Le leggi del gap differiscono. FE101 usa gap deformato e temperatura medi, FE103 usa una conduttanza fissa, da cui l'invarianza termica nella sensitivity.
5. Le interfacce terminali, gli appoggi e il vincolo fuel–Zr di FE103 influenzano gli allungamenti e gli stress.
6. I picchi terminali sono mesh-sensitive. Anche i massimi interni FE103 cambiano col raffinamento. Questi stress descrivono il modello e richiedono ulteriore qualificazione per un giudizio di integrità.
7. Il criterio di 3.2 mm richiede una verifica di applicabilità e una base di validazione prima di ricavarne un margine di sicurezza.
8. I bilanci, la conservazione dei campi e il test di espansione libera sono verifiche numeriche. Restano da validare la risposta fisica, la correlazione di swelling e le proprietà dei materiali, incluse le dipendenze dall'irraggiamento.

Audit e rigenerazione grafica eseguiti su dati salvati, senza esecuzioni OpenMC o Z3ST.
