# Verifica dell’allungamento assiale FE101

Il caso legge lo snapshot VTU esistente di [`full_native`](../../coupling/fe101_native_power/runs/full_native/) a **3.500 h**, step 20. Il dominio rappresenta i **355,6 mm del tratto attivo**, con il corrispondente tratto di guaina. La pila terminale, le chiusure, i perni e l’appoggio alla griglia restano fuori dal dominio.

## Metrica e riproduzione

Per ciascun materiale si calcola la differenza tra le medie di spostamento assiale delle due facce sulla mesh indeformata.

```text
ΔL = media_top(u_z) − media_bottom(u_z)
media_Γ(u_z) = ∫_Γ u_z 2πr ds / ∫_Γ 2πr ds
```

Lo script seleziona il materiale tramite `MaterialID` e identifica le facce nelle coordinate di riferimento usando le quote di `geometry.yaml`. Integra esattamente il prodotto tra il peso radiale e la traccia lineare di `Displacement[:, 1]` su ogni segmento. I minimi e massimi sulla faccia superiore sono gli estremi della stessa traccia. Per il gap usa le tracce di `Displacement[:, 0]` alle due superfici, interpolate sulla griglia unione delle quote assiali, e integra il gap lungo l’attivo. La pressione di contatto è il valore del modello medio preesistente, verificato anche nel campo VTU. I massimi di von Mises sono sui valori per cella.

Dalla radice del repository, con l’ambiente Python Z3ST attivo:

```bash
python z3st/cases/verification/fuel_element/fe101_axial_elongation/diagnostics.py
```

Lo script restituisce JSON su stdout e termina con errore se le tre metriche di milestone si discostano di oltre 1 µm da 377, 59 e 110 µm. Controlla inoltre temperatura, von Mises, gap, pressione e massimo radiale del fuel rispetto ai diagnostici già salvati. [`results.json`](results.json) contiene il risultato in unità SI e gli hash SHA-256 dei tre input.

## Risultati a 3.500 h

| Metrica | Fuel | Clad |
|---|---:|---:|
| Media di `u_z` al fondo (µm) | 0 | 0 |
| Media di `u_z` in sommità (µm) | 377,347 | 59,316 |
| **ΔL (µm)** | **+377,347** | **+59,316** |
| Intervallo di `u_z` in sommità (µm) | 376,361–378,906 | 59,31555–59,31648 |
| Von Mises massimo per cella (MPa) | 26,0544 | 0,55444 |
| Spostamento radiale massimo verso l’esterno (µm) | 23,119 | 3,158 |

- **Tmax** pari a **483,863 K**.
- **Gap minimo, medio e massimo** pari a **109,912 µm**, **114,004 µm** e **119,171 µm**. Il minimo è a **189,65 mm** dal fondo dell’attivo.
- **Pressione di contatto** pari a **0 MPa**. Il gap ricostruito è positivo lungo tutto il tratto attivo.

## Interpretazione e criterio di 3,2 mm

Entrambi i corpi si allungano rispetto alla mesh di riferimento. Il fondo di ciascun corpo è vincolato assialmente. Nel risultato del fuel sono inclusi gli effetti di dilatazione termica e swelling del caso verificato. Il gap resta aperto e la pressione radiale di contatto è nulla. I 318 µm circa di differenza tra gli allungamenti descrivono il moto relativo delle due sommità, riferite ai rispettivi fondi vincolati.

Per confronto numerico, **0,377 mm** per il fuel e **0,059 mm** per il clad equivalgono rispettivamente a circa **11,8%** e **1,85%** del criterio di **3,2 mm** indicato per l’elongazione. Queste percentuali riguardano il solo tratto attivo. Una verifica del criterio sull’intero elemento richiede la variazione della distanza tra le estremità dell’assieme e le condizioni di appoggio e di contatto delle regioni terminali.

La stessa integrazione pesata è riutilizzabile nel futuro full-FE 2D. La selezione delle facce via coordinate serve al VTU di questo segmento. Nel full-FE conviene passare alla selezione per tag, distinguendo le facce del fuel attivo, le sezioni terminali del tubo e le superfici di riferimento dell’intero elemento. Per sezioni interne o non planari si deve definire la superficie di misura prima di applicare il criterio.
