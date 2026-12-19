# SU(9)₂ estrella: libertad de d2 para buscar otras trayectorias

19 diciembre 2026 UTC · dot · sigue #690. Fondo Opus-high
`8a7f6b8`, W7 neutro fijo a la referencia no par, d1=d*.
Continúa el [diagnóstico F11](OPUS-B46-SU9-ESTRELLA-F11-DIAGNOSTICO.md),
que había fijado d2.

**Resultado F9, no F10 general.** A d1 fijo, los 16
parámetros d2=d2_ref+v, v∈N=Q·ker J, se pueden
variar conjuntamente y conservar F9, reajustando
d3 y d4. Esto no afirma que el veto de masa ε¹⁰
se conserve en este espacio entero.

## La ecuación de grado cuatro tiene proyección idénticamente nula

A grado tres, el cambio de la fuente W5 es el término
bilineal B(d1,v). Su proyección sobre el cokernel H5
es cero por definición de N y la identidad de gauge.
Se escoge por tanto b(v) lineal por
`H5·b(v)=−B(d1,v)`, y se reemplaza d3 por d3+b(v).

El grado cuatro, después de proyectarlo por
`P=(ker J)ᵀQᵀ`, cambia en un polinomio de grado dos:
una parte lineal (incluye la variación W7) y la
proyección del término cuadrático de W5 en v.
Se comprueba la parte lineal en las 16 columnas de N,
descontando de cada evaluación su cuadrático. Para el
cuadrático conjunto no basta probar los ejes. Se
restringe el potencial cúbico normal exacto a Q·ker J:
el polinomio cúbico es **idénticamente cero** en las
16 variables. Su gradiente restringido es justamente
el cuadrático que habría contribuido a P. La parte
gauge se anula por la identidad de Ward, una vez
resueltos los órdenes inferiores. Tras proyectar,
se usa J para la corrección restante de d3 y H5
para d4. El término W9 es su gradiente de fondo,
independiente de v; por la [prueba de F9](OPUS-B46-SU9-ESTRELLA-F9.md)
también se permite un W9 neutro compatible arbitrario.

## Fuentes espectadoras

Al cambiar d2, el tercer jet W6 sólo cambia
linealmente: el único cruce nuevo es Hess(W6)(d1,v).
Los 16 cambios se anulan operador a operador
(las 30 fuentes). Cambiar d3 no entra por la
derivada inicial de W6, que se anula. Los jets
de W8 y los bloques pesados pertinentes aquí
sólo dependen de d1, que no cambió. Siguen siendo
afirmaciones dentro del lift, no cálculos de
amplitudes físicas. Para F10/F11 sí hay que
volver a examinar las fuentes espectadoras.

Control exploratorio a órdenes superiores: las excursiones
unitarias aisladas en las columnas 0, 5 y 11 de N pasaron
la reparación neutra y las fuentes de F10. Ninguna cambió
las 30 filas W6 a quinto jet. Estos tres puntos no
prueban invariancia en las direcciones ni en la familia.

Reproducción del resultado uniforme F9:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b46_su9_star_f9_d2.py`.
