# Scripts de exploración de astra (A₈³)

Se ejecutan desde la raíz del repositorio con el entorno cargado (`source scripts/env.sh`).
`a8_planegroups.py` escribe `local/scratch/a8_groups.pkl` (crear antes `local/scratch/`), que usan los demás.

- `a8_scan.py <clases>`: censo de cosets, quiralidad y grupo gauge por grupo de planos.
- `a8_orders.py`: orden de h mod I* frente a quiralidad (regla del orden).
- `a8_repair_net_g.py <clase> <grupo>`: anomalías por transformaciones modulares de un coset quiral por tipo.
- `a8_sf2.py <clase> <grupo> <rep> <coset>`: marco de desplazamiento (búsqueda de V, recuentos, pesos SU(3)/SU(2)).
- `a8_colour_all.py <clase> <grupo>`: pesos SU(3) de todos los cosets quirales en el marco de desplazamiento.
- `a8_colour_gap.py <clase> <grupo> [cota]`: norma del momento coloreado más ligero del sector g.
- `a8_shift_charges.py <clase> <grupo> [n]`: marco de desplazamiento (también con varios desplazamientos libres), recuento y etiquetas A1/A2.
