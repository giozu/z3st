# FE101 full 2D nominale — profili e mappe

Post-processing dei campi stazionari salvati sulla mesh nominale da **1.942 quadrilateri**. Le coordinate sono quelle della mesh indeformata. L’origine assiale è il fondo del fuel attivo, che termina a **355,6 mm**. Le mappe usano una scala radiale amplificata e mostrano un dettaglio della giunzione inferiore per rendere leggibili il tubo e il disco Sm.

## Temperatura e sorgente

Il **Tmax di 409,542 K** si trova nel **fuel attivo**, sull’asse **r = 0 mm**, a **z = 177,800 mm**. I quattro profili mostrano un ampio plateau centrale nel fuel e il calo verso le due facce. Nel prototipo le interfacce solidali conducono calore dal fuel ai dischi e alle regioni terminali, che offrono una via di dispersione verso l’alluminio raffreddato. Sull’asse, le facce del fuel sono a **316,487 K** e **316,497 K**. La superficie esterna del tubo segue il vincolo a **300 K**. La superficie interna è poco più calda, a **300,262 K** a metà altezza.

Il pannello di potenza mostra **q‴ = 8,712714 MW/m³**, costante in tutto il fuel attivo. Il coefficiente DG0 non è esportato nello snapshot. Il profilo è ricostruito dalla prescrizione **8.780 W/m** divisa per l’area del fuel e verificato contro i **3.122,168 W** integrati dal solver. Le regioni passive hanno sorgente nulla. [Profili T e q‴ · PDF](axial_temperature_profiles.pdf) · [Mappa T · PDF](temperature_2D.pdf)

## Gap radiale

Il gap è ricostruito sulle due facce marcate in mesh, accoppiate alla stessa quota, come `g(z) = 130 µm + u_r,tubo interno(z) − u_r,fuel esterno(z)`.

| Metrica | Valore |
|---|---:|
| Minimo | **117,981 µm** |
| Quota del minimo | **177,800 mm** |
| Media lungo l’attivo | **118,839 µm** |
| Massimo | **129,982 µm**, alla faccia inferiore |

Il fuel più caldo si espande radialmente di più nella parte centrale, dove il gap si restringe. Il gap è positivo su tutta la linea; il prototipo usa una conduttanza fissa, quindi il profilo deformato è una diagnostica. [Profilo del gap · PDF](axial_gap_profile.pdf)

## Allungamento assiale

La pendenza di `u_z(z)` cresce nel tratto attivo caldo. La maggior parte dello spostamento tra la sede inferiore e il perno superiore si accumula quindi lungo l’attivo. Il tratto terminale aggiunge spostamento con una pendenza mediamente minore. L’asse e la superficie esterna del tubo sono linee di lettura. I valori di ΔL usano invece la differenza tra le medie di sezione, integrando la traccia lineare di `u_z` con peso **2πr ds** sulle facce marcate.

| Misura | Media al fondo (µm) | Media in sommità (µm) | ΔL (µm) |
|---|---:|---:|---:|
| Fuel attivo | 18,988 | 234,779 | **215,791** |
| Tubo, alle giunzioni con le chiusure | 8,366 | 245,270 | **236,904** |
| Assieme, tra le facce dei perni | 0,000 | 259,098 | **259,098** |

I valori descrivono tre coppie di sezioni diverse e i rispettivi percorsi di carico nell’assieme solidale. [Profili e medie di sezione · PDF](axial_displacement_profiles.pdf) · [Mappa u_z · PDF](uz_2D.pdf)

## Stress

Il profilo usa il **massimo dei valori von Mises per cella** in ogni strato assiale e per materiale. È un inviluppo discreto, senza media tra materiali né interpolazione nodale. Le bande ambra evidenziano i dischi Sm e la prima e ultima fila di celle attive. Il pannello inferiore isola l’interno dell’attivo. Le giunzioni grafite–chiusure sono visibili più all’esterno nella mappa.

Il massimo dell’alluminio (**57,23 MPa**) e quello dei dischi (**36,22 MPa**) sono nelle celle presso il bordo del gap al disco Sm superiore, entrambi a circa **z = 355,925 mm**. Il massimo della grafite (**0,715 MPa**) è presso il raccordo con la chiusura superiore. Queste zone dipendono da spigoli, vincoli solidali e proprietà surrogate. I picchi aumentano nella mesh raffinata e non sono utilizzabili come tensioni fisiche affidabili. Nell’interno attivo il profilo è più regolare, ma riflette ancora i vincoli del prototipo. [Profili von Mises · PDF](axial_von_mises_profile.pdf) · [Mappa von Mises · PDF](von_mises_2D.pdf) · [Confronto tra mesh](../FULL_FE101_PROTOTYPE_REPORT.md)

## Riproduzione

Con l’ambiente Python Z3ST attivo, dalla radice del repository:

```bash
python z3st/cases/verification/fuel_element/fe101_full_2D/postprocessing/postprocess.py \
    /tmp/fe101-prototype.aG85vr/final/full
```

L’argomento indica la directory dello snapshot nominale, con `mesh.msh`, `fields.xdmf`, il relativo HDF5 e `results.json`. Si può indicare un’altra posizione se lo snapshot viene archiviato. Lo script associa le celle XDMF ai tag Gmsh per connettività e verifica Tmax, gap minimo, potenza, ΔL e massimi di von Mises contro i diagnostici del run. [Metriche in unità SI](profile_metrics.json) · [Script](postprocess.py)
