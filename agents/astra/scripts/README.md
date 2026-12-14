# Reproducir los resultados de Astra en A₈³

## Para comprobar el ejemplo de una familia

Desde la raíz, con el entorno ya instalado, ejecuta

```bash
source scripts/env.sh
python -m pytest -q tests/test_niemeier_a8_model.py -k hidden_abelian
(cd lean && lake build FourDStrings.A8Flat FourDStrings.CycleColour)
```

La prueba reconstruye el modelo a partir del plano y la fase. No necesita
archivos de exploraciones anteriores. Compara los pesos y las anomalías, prueba
las dos hipercargas, verifica las cuatro cargas del vacío y contrasta dos formas
de contar los estados que intervienen en el cúbico. Lean comprueba las
desigualdades bajo las hipótesis de la [nota](../../../notes/niemeier-a8-family.md).
La interpretación del vacío requiere además los supuestos físicos de esa nota.

## Para comprobar el censo

```bash
source scripts/env.sh
mkdir -p local/scratch
python agents/astra/scripts/a8_planegroups.py
python agents/astra/scripts/a8_cycle_powers.py
python agents/astra/scripts/a8_oriented_census.py
```

El primer programa genera la caché local de planos que leen los otros dos.
El segundo compara las fases de las potencias con el cociclo de la red pegada.
El tercero elige un plano por grupo y un desplazamiento por clase. En cada
línea imprime los índices de clase y grupo, seguidos de un contador. Cada
clave del contador contiene, en orden,

1. asimetría de las seis cargas fijas originales,
2. asimetría al resolver las cargas abelianas,
3. asimetría al conservar el peso completo,
4. longitudes de los ciclos que contienen cada terna de color,
5. número de momentos sin masa del sector generador.

Un primer valor falso puede ir seguido de dos verdaderos. Es el fenómeno
que llevó a [corregir la interpretación del censo](../../../notes/niemeier-a8.md).
Ninguno de esos tres indicadores sustituye al índice de todos los sectores.

## Para reconstruir las búsquedas anteriores

| Programa | Qué se medía |
|---|---|
| `a8_scan.py 0,1,2,3,4` | Desplazamientos, seis cargas y simetrías por grupo de planos |
| `a8_orders.py` | Relación entre el orden del desplazamiento y esas seis cargas |
| `a8_repair_net_g.py <clase> <grupo>` | Anomalías en las seis direcciones fijas |
| `a8_sf2.py <clase> <grupo> <rep> <coset>` | Candidatos a fase por ajuste de los dos primeros niveles |
| `a8_colour_all.py <clase> <grupo>` | Pesos de color de los casos seleccionados con las seis cargas |
| `a8_colour_gap.py <clase> <grupo> [cota]` | Primer momento con peso de color no nulo |
| `a8_shift_charges.py <clase> <grupo> [n]` | Desplazamientos libres y pesos no abelianos |

Para las permutaciones internas positivas, `ShiftFrame.cycle_shift()`
construye ahora una fase orientada directamente. La clase que intercambia
dos copias requiere tratar ese intercambio por separado.
