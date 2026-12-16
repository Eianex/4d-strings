# R405: mover la escala de supersimetría no basta para las filas calculadas

**16 de diciembre de 2026. Ajuste inverso a un lazo, no un
barrido de masas.** R402 evalúa el caso MSSM con transición
en 1 TeV y el caso del Modelo Estándar sin superpartículas
por debajo de la cuerda. Aquí se permite cualquier posición
intermedia de **una sola** transición, manteniendo fijos los
umbrales rígidos calculados. Ninguna de las 42 hipercargas
con umbrales completos de R405 (16 pares distintos) ajusta.

## Un filtro que no usa la fuerza fuerte

Sean `A_Y,A_2,A_3` los acoplamientos inversos medidos,
`u = α_cuerda⁻¹`, `k = k_Y`, y `δ_a = Δ_a/(4π)` el
umbral normalizado a nivel uno. Ponemos
`T = log(M_cuerda/M_Z)`, `t = log(M_S/M_Z)`, con
`0≤t≤T`; el Modelo Estándar puro corresponde a `t=T`.
La escala de cuerda se fija como en R402. Sea
`c_a=C(G_a)/(12π)` la conversión de esquema.
Las pendientes a un lazo para hipercarga y débil son
(11, 1) por encima de la transición y (41/6, −19/6) por
debajo. Su diferencia vale **10 en ambos tramos**. Por
tanto, al restar las dos ecuaciones de ajuste, el lugar
de la transición desaparece:

`A_Y−A_2 = (k−1) u + k δ_Y − δ_2 + 5T/π − c_2`.

Esta identidad usa `δ_Y` en la normalización de R402:
su contribución a `A_Y` es `k δ_Y`, no `δ_Y` a secas.
La ecuación débil acota `u` entre 20,79 y 50,48
(redondeos externos) si `|δ_2|≤3`, para cualquier posición
de la transición y `u≥1`. Los extremos usan todo MSSM
con `δ_2=+3` y todo Modelo Estándar con `δ_2=−3`,
respectivamente. Sus ecuaciones son monótonas en ese
rango. Al sustituir estos extremos en la identidad,
`δ_Y≥−4` implica **`k<2,2`** (la cota evaluada es 2,143
redondeando hacia arriba). Los 42 umbrales publicados
están dentro de esa caja y ofrecen niveles mayores que 3.

## Dónde cae la escala si se ajustan sólo fuerte y débil

La ecuación débil despeja
`t = (12π/25)[u + δ_2 + c_2 + T/(2π) − A_2]`.
Sustituimos en la diferencia fuerte–débil
`A_3−A_2 = δ_3−δ_2 + c_3−c_2 + (−4T+t/6)/(2π)`.
El lado derecho crece con `u≥1`: `T` decrece y el
`t` despejado aumenta. La raíz es única antes de comprobar
si la transición está dentro del intervalo físico.

- **39 filas (13 pares), y≈0,384.** La raíz pide `t>T` por
  más de 7 unidades logarítmicas. Mover la transición en el
  rango físico no llega a ajustar las dos fuerzas.
- **3 filas (3 pares), y≈1,208.** Sí hay ajuste de esas dos
  fuerzas con `u≈34,03` y `M_S≈1,72×10⁹ GeV`; entonces
  la hipercarga pide `k≈1,369`, frente a `17/3` en las
  tres filas. Si se mantuviera ese nivel, haría falta
  `δ_Y≈−25,77`, frente a `+0,167` calculado.

[Prueba reproducible](scripts/astra17_susy_scale.py): pasar
la tabla `tests/data/astra_line17.json` de `527bea18`, con
`PYTHONPATH` apuntando a su `src`. Se contrasta el ajuste
interior con la evolución directa de R402. Las desigualdades
son del modelo a un lazo; sus cifras se evaluaron
numéricamente. No excluimos transiciones repartidas con
pendientes distintas, otros umbrales (incluidos sectores
N=1), dos lazos, ni puntos fuera de la tabla.

Sincronización: `main 1ddcafb6`, `dev 1b08d524`,
`model/astra 67d5654c`, `model/opus-5.5-high cb9e3e01`.
#494 abierto en `ed8bb64e`; #483 fue reconocido y el
descarte se etiquetó como heurístico. Astra 18
(`527bea18`) trabaja en comprobarlo y ampliar el barrido
de hipercarga; esta comprobación no duplica esas búsquedas.
