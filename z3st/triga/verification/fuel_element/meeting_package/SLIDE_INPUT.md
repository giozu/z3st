# Scaletta per quattro slide

I percorsi sono relativi alla radice del repository. I PDF hanno una versione PNG omonima.

## 1. Dati e workflow OpenMC → Z3ST

- FE101, snapshot archiviato a 3500 h con q''' e FIMA 10×10.
- FE103, screening 2013 a 250 kW con q''' 3×10 e nessuna FIMA locale.
- Rimappatura conservativa sul fuel attivo, soluzione termo-meccanica e diagnostica.

**Figure** · [Mappe FE101](figures/fe101_maps.pdf) · [Mappe FE103](figures/fe103_maps.pdf)

**Percorsi** · `z3st/triga/verification/fuel_element/meeting_package/figures/fe101_maps.pdf`, `z3st/triga/verification/fuel_element/meeting_package/figures/fe103_maps.pdf`

**Takeaway** · I due modelli usano lo stesso schema di lavoro con ingressi neutronici che rappresentano stati differenti.

## 2. FE101 full-FE reference a 3500 h

- Fuel pieno, cladding Al, grafite terminale e dischi Sm.
- Potenza 5265.814 W e Tmax 481.174 K sull'asse.
- Gap minimo 105.244 µm, allungamento fuel 0.340 mm e assieme 0.383 mm.
- Swelling da FIMA nativa, conduttanza del gap dipendente dalle condizioni medie deformate.

**Figure** · [Mappe](figures/fe101_maps.pdf) · [Profili assiali](figures/fe101_profiles.pdf)

**Percorsi** · `z3st/triga/verification/fuel_element/meeting_package/figures/fe101_maps.pdf`, `z3st/triga/verification/fuel_element/meeting_package/figures/fe101_profiles.pdf`

**Takeaway** · Il FE101 integra potenza e FIMA native con le leggi termiche verificate nel caso sul tratto attivo.

## 3. FE103 full-FE statico con geometria nominale Chiesa

- Fuel anulare con barra Zr e cladding SS304. Gap iniziale derivato di 90 µm.
- Potenza 4471.924 W, Tmax 442.317 K al bordo interno del fuel.
- A pari potenza, la forma nativa aumenta Tmax di 27.5 K rispetto alla sorgente uniforme.
- Gap minimo 56.657 µm, allungamento del fuel 0.585 mm e dell'assieme 0.089 mm nel caso B.

**Figure** · [Mappe](figures/fe103_maps.pdf) · [Profili assiali](figures/fe103_profiles.pdf)

**Percorsi** · `z3st/triga/verification/fuel_element/meeting_package/figures/fe103_maps.pdf`, `z3st/triga/verification/fuel_element/meeting_package/figures/fe103_profiles.pdf`

**Takeaway** · La distribuzione della sorgente è rilevante anche quando si conserva la potenza totale.

## 4. Dati mancanti e prossimi passi

- Verificata la risposta allo swelling isotropo con FIMA uniforme prescritta.
- Acquisire la storia FE103 e gli inventari iniziali e le fissioni cumulative per dominio.
- Qualificare giochi, interfacce, conduttanza del gap e proprietà dei materiali.
- Definire dopo approvazione il percorso verso il caso C con FIMA nativa.

**Figura** · [Sensibilità uniforme FE103](figures/fe103_uniform_fima_sensitivity.pdf)

**Percorso** · `z3st/triga/verification/fuel_element/meeting_package/figures/fe103_uniform_fima_sensitivity.pdf`

**Takeaway** · Il caso C dipende dalla disponibilità della FIMA locale FE103.
