# FE101 e FE103 — sintesi per la riunione

**Completato.** FE101 dispone di un riferimento full-2D con potenza e FIMA native a 3500 h. FE103 dispone della geometria nominale Chiesa, del coupling termico statico 3×10 da screening 2013 e di un caso separato per verificare lo swelling con FIMA prescritta.

**Verificato numericamente.** Il trasferimento dei campi conserva la potenza e, per FE101, gli inventari e le fissioni usati per FIMA. I bilanci termici chiudono nei run archiviati. Per FE103 la sorgente nativa aumenta Tmax di 27.5 K rispetto a quella uniforme alla stessa potenza. FIMA zero riproduce B e la prova a FIMA uniforme riproduce l'espansione libera analitica. I risultati dei due elementi si riferiscono a stati neutronici differenti.

**Da validare.** Restano da qualificare la geometria di contatto delle estremità, la conduttanza del gap, i vincoli effettivi e le proprietà dei materiali. I picchi terminali cambiano con la mesh. La sensitivity FE103 verifica la risposta del modello a un parametro prescritto, senza assegnare uno stato di irraggiamento al seriale 10901.

**Dati Pavia necessari.** Servono storia di potenza e identificazione delle posizioni di core per FE103, fissioni cumulative e inventari iniziali U+Zr sui 30 domini, quote e tolleranze del gap e delle chiusure, gas di riempimento, pressione e dettagli degli appoggi. Servono inoltre proprietà termomeccaniche qualificabili per i combustibili e i clad effettivi.

## Cinque domande per venerdì

1. Quale storia di potenza e di posizione nel core è attribuibile con evidenza al FE103 B1 seriale 10901?
2. Esistono archivi di fissioni cumulative e inventari iniziali U+Zr utilizzabili per ricostruire FIMA sui 30 domini?
3. Quali disegni o misure del fuel e del tubo permettono di qualificare il gap nominale FE103 e le tolleranze terminali?
4. Quali dati di gas di riempimento, pressione, contatto e appoggio sono disponibili per scegliere la legge termica e i vincoli meccanici?
5. Quali correlazioni e misure Pavia si possono usare per qualificare proprietà del fuel, swelling e risposta assiale dell'elemento?

**Dopo approvazione.** Consolidare geometrie e storia documentate. Verificare la disponibilità degli inventari per dominio e concordare l'eventuale piano di depletion. Applicare FIMA nativa al caso C quando disponibile e rivedere le incertezze su gap, materiali e interfacce prima di interpretare i picchi di stress.

[Confronto tecnico e registro delle assunzioni](FE101_FE103_TECHNICAL_SYNTHESIS.md) · [Scaletta delle quattro slide](SLIDE_INPUT.md)
