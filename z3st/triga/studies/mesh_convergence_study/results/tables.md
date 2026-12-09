## FE101

### Preflight delle nuove mesh

| Mesh | Fuel (r × z) | Totale | Fuel | Clad attivo | Metallo totale | Δr fuel (mm) | Δz fuel (mm) | Tag | Potenza FEM (W) | FEM − sorgente (W) | Errore copertura |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| coarse | 12 × 15 | 928 | 180 | 90 | 460 | 0.790, 1.994 | 23.707 | 11 | 5265.814463925347 | +6.37e-12 | 1.22e-14 |
| intermediate | 18 × 24 | 1426 | 432 | 144 | 562 | 0.790, 1.074 | 14.817 | 11 | 5265.814463925353 | +1.27e-11 | 1.42e-14 |

### Temperatura e gap minimo

| Mesh | Celle | Tmax (K) | ΔT % | r,z Tmax (mm) | Δr assoluto, Δz assoluto Tmax (mm) | Gap min (µm) | Δg % | z gap min (mm) | Δz assoluto gap (mm) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| coarse | 928 | 481.967 | +0.244 | 0.000, 189.653 | 0.000, 5.927 | 105.145 | -0.136 | 189.653 | 5.927 |
| intermediate | 1426 | 481.137 | +0.071 | 0.000, 192.617 | 0.000, 8.890 | 105.242 | -0.043 | 177.800 | 5.927 |
| nominal | 1942 | 481.174 | +0.079 | 0.000, 189.653 | 0.000, 5.927 | 105.244 | -0.041 | 189.653 | 5.927 |
| refined | 7768 | 480.795 | +0.000 | 0.000, 183.727 | 0.000, 0.000 | 105.287 | +0.000 | 183.727 | 0.000 |

### Temperatura minima e stato del gap

| Mesh | Tmin (K) | h gap (W/m² K) | Gap medio (µm) | Pressione (Pa) | Stato |
| --- | --- | --- | --- | --- | --- |
| coarse | 300.000 | 1436.382 | 110.251 | 0 | aperto |
| intermediate | 300.000 | 1440.896 | 110.170 | 0 | aperto |
| nominal | 300.000 | 1442.356 | 110.148 | 0 | aperto |
| refined | 300.000 | 1445.150 | 110.113 | 0 | aperto |

### Spostamenti

| Mesh | ΔL fuel (µm / mm) | Δ % | ΔL assieme (µm / mm) | Δ % | max valore assoluto uᵣ (µm) | Δ % |
| --- | --- | --- | --- | --- | --- | --- |
| coarse | 339.552 / 0.339552 | -0.259 | 382.994 / 0.382994 | -0.092 | 23.148 | +0.552 |
| intermediate | 340.123 / 0.340123 | -0.091 | 383.379 / 0.383379 | +0.008 | 23.051 | +0.131 |
| nominal | 340.266 / 0.340266 | -0.049 | 383.425 / 0.383425 | +0.020 | 23.052 | +0.134 |
| refined | 340.434 / 0.340434 | +0.000 | 383.347 / 0.383347 | +0.000 | 23.021 | +0.000 |

### Von Mises massimo per materiale

| Mesh | Materiale | Interno (MPa) | Terminale inf. (MPa) | Terminale sup. (MPa) | Δ interno % |
| --- | --- | --- | --- | --- | --- |
| coarse | fuel | 22.049 | 11.610 | 11.590 | -12.03 |
| coarse | aluminum | 55.569 | 91.521 | 91.650 | +0.28 |
| coarse | graphite | — | 0.660 | 0.666 | — |
| coarse | sm_disk | — | 40.865 | 40.522 | — |
| intermediate | fuel | 23.511 | 12.489 | 12.374 | -6.19 |
| intermediate | aluminum | 55.579 | 88.815 | 88.870 | +0.30 |
| intermediate | graphite | — | 0.702 | 0.704 | — |
| intermediate | sm_disk | — | 54.331 | 54.039 | — |
| nominal | fuel | 24.140 | 13.303 | 13.191 | -3.68 |
| nominal | aluminum | 55.655 | 87.026 | 87.063 | +0.44 |
| nominal | graphite | — | 0.911 | 0.916 | — |
| nominal | sm_disk | — | 61.673 | 61.373 | — |
| refined | fuel | 25.063 | 16.321 | 16.230 | +0.00 |
| refined | aluminum | 55.412 | 107.707 | 107.784 | +0.00 |
| refined | graphite | — | 2.192 | 2.198 | — |
| refined | sm_disk | — | 84.619 | 84.318 | — |

## FE103

### Preflight delle nuove mesh

| Mesh | Fuel (r × z) | Totale | Fuel | Clad attivo | Metallo totale | Δr fuel (mm) | Δz fuel (mm) | Tag | Potenza FEM (W) | FEM − sorgente (W) | Errore copertura |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| coarse | 12 × 18 | 1188 | 216 | 108 | 542 | 0.367, 1.583 | 21.167 | 14 | 4471.924345826780 | +7.28e-12 | 5.11e-15 |
| intermediate | 18 × 28 | 1754 | 504 | 168 | 650 | 0.367, 0.950 | 13.607 | 14 | 4471.924345826787 | +1.46e-11 | 7.33e-15 |

### Temperatura e gap minimo

| Mesh | Celle | Tmax (K) | ΔT % | r,z Tmax (mm) | Δr assoluto, Δz assoluto Tmax (mm) | Gap min (µm) | Δg % | z gap min (mm) | Δz assoluto gap (mm) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| coarse | 1188 | 442.393 | +0.013 | 2.850, 190.500 | 0.000, 5.292 | 56.644 | -0.007 | 190.500 | 5.292 |
| intermediate | 1754 | 442.255 | -0.018 | 2.850, 190.500 | 0.000, 5.292 | 56.659 | +0.021 | 190.500 | 5.292 |
| nominal | 2370 | 442.317 | -0.005 | 2.850, 179.917 | 0.000, 5.292 | 56.657 | +0.018 | 179.917 | 5.292 |
| refined | 9480 | 442.337 | +0.000 | 2.850, 185.208 | 0.000, 0.000 | 56.647 | +0.000 | 185.208 | 0.000 |

### Temperatura minima e stato del gap

| Mesh | Tmin (K) | h gap (W/m² K) | Gap medio (µm) | Pressione (Pa) | Stato |
| --- | --- | --- | --- | --- | --- |
| coarse | 299.996 | 1589.792 | 64.678 | — | aperto |
| intermediate | 299.996 | 1589.792 | 64.635 | — | aperto |
| nominal | 299.996 | 1589.792 | 64.624 | — | aperto |
| refined | 299.988 | 1589.792 | 64.609 | — | aperto |

### Spostamenti

| Mesh | ΔL fuel (µm / mm) | Δ % | ΔL assieme (µm / mm) | Δ % | max valore assoluto uᵣ (µm) | Δ % |
| --- | --- | --- | --- | --- | --- | --- |
| coarse | 583.854 / 0.583854 | -0.270 | 88.755 / 0.088755 | +0.008 | 35.955 | +0.014 |
| intermediate | 584.818 / 0.584818 | -0.105 | 88.758 / 0.088758 | +0.011 | 35.938 | -0.032 |
| nominal | 585.078 / 0.585078 | -0.060 | 88.759 / 0.088759 | +0.012 | 35.940 | -0.027 |
| refined | 585.432 / 0.585432 | +0.000 | 88.748 / 0.088748 | +0.000 | 35.950 | +0.000 |

### Von Mises massimo per materiale

| Mesh | Materiale | Interno (MPa) | Terminale inf. (MPa) | Terminale sup. (MPa) | Δ interno % |
| --- | --- | --- | --- | --- | --- |
| coarse | fuel | 228.845 | 77.011 | 79.068 | -5.81 |
| coarse | ss304 | 7.526 | 2.488 | 2.550 | -9.56 |
| coarse | graphite | — | 1.797 | 1.837 | — |
| coarse | zirconium | 73.556 | 26.914 | 27.455 | -1.74 |
| intermediate | fuel | 229.228 | 67.556 | 69.422 | -5.65 |
| intermediate | ss304 | 7.541 | 2.172 | 2.229 | -9.38 |
| intermediate | graphite | — | 2.000 | 2.044 | — |
| intermediate | zirconium | 74.346 | 23.271 | 23.735 | -0.68 |
| nominal | fuel | 229.204 | 98.829 | 64.987 | -5.66 |
| nominal | ss304 | 7.542 | 3.192 | 2.077 | -9.36 |
| nominal | graphite | — | 2.051 | 2.096 | — |
| nominal | zirconium | 74.558 | 33.824 | 22.232 | -0.40 |
| refined | fuel | 242.951 | 98.522 | 101.341 | +0.00 |
| refined | ss304 | 8.321 | 3.294 | 3.378 | +0.00 |
| refined | graphite | — | 3.401 | 3.534 | — |
| refined | zirconium | 74.857 | 33.841 | 34.688 | +0.00 |
