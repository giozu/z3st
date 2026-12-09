# FE103 full 2D

Prototipo termoelastico assialsimmetrico con quote nominali della Fig. 2.6 di Chiesa, dal perno inferiore alla punta superiore. La sorgente uniforme da 1 kW è prescritta nel solo fuel anulare. [Audit e risultati](FE103_AUDIT_AND_VERIFICATION.md) · [Confronto con il prototipo CSG](geometry_comparison.json) · [Profili assiali](axial_profiles.pdf) · [Metriche in unità SI](results.json) · [Campi nominali per ParaView](fields/fields.xdmf)

Dalla radice del repository, con l’ambiente Z3ST attivo:

```bash
case_dir=z3st/cases/verification/fuel_element/fe103_full_2D
run_dir=$(mktemp -d)
export XDG_CACHE_HOME="$run_dir/cache" MPLCONFIGDIR="$run_dir/matplotlib"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1
for variant in nominal refined cold; do
    python "$case_dir/run_verification.py" "$variant" "$run_dir/$variant" || break
done
```

Ogni run esegue un solo stato stazionario. Il nominale esporta mesh, campi XDMF/HDF5 e profili in PNG e PDF. Il raffinamento dimezza la dimensione degli elementi in entrambe le direzioni. Il controllo freddo usa potenza nulla e temperatura uniforme di riferimento a 293,15 K.
