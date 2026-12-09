# FE101 full 2D di riferimento

Configurazione di riferimento per i prossimi studi FE101. Usa la geometria nominale full-FE con le leggi termiche del coupling active-only verificato. Il deposito di potenza e la FIMA nativi sono quelli archiviati a **3.500 h**, con swelling attivo. Lo snapshot serve al confronto metodologico e non ricostruisce la storia del FE critico del core 2013.

- [Report di riferimento](REFERENCE_REPORT.md)
- [Profilo termico in PDF](axial_temperature.pdf) e [tracce numeriche](reference_profiles.json)
- [Metriche e confronto](reference_results.json)
- [Campi nominali per ParaView](fields/fields.xdmf)

I risultati qui conservati coprono tre stati stazionari: il nominale `full`, il tratto attivo `matched_active` e il raffinato `refined_full`. Per lanciare il caso nominale con gli input correnti usa [`Allrun`](../../Allrun) nella cartella FE101. Le metriche nell'archivio documentano la configurazione della campagna originale.
