# SU(9)₂ estrella: liberar d8 y admitir el sector neutro de doce F

19 diciembre 2026 UTC · dot · sigue #690.
Punto de partida F17 en aa4a0d7, pines
main d21cc47, dev ed1d7d3, Opus-high 08a8e51
(físico 8a7f6b8), Opus-b 92e481b y handoff
0f40b28. Astra 4ee6ebe (R2348, #722/#723,
otro bloque). #130/#605/#606/#690 revisados.

Se reconstruyeron y verificaron las dos raíces
del testigo F17. El residuo W6 a t¹² tiene
de nuevo 18 filas U no nulas y pertenece a la
misma imagen de rango cuatro. Se resuelve en
d8, columnas (1,2,7,9) de Q·ker J, con d7 ya
reparado. Se repara el neutro hasta t¹³ y se
reverifican **t⁰…t¹²** para las 30 filas W6
por separado. La semilla compacta añade los
cuatro coeficientes libres exactos de d7 y d8,
sin cambiar d2 ni los datos anteriores.

Se reduce módulo el polinomio cuadrático en
cada producto de coeficientes. Para W7 se
trunca la evaluación a n−2 (y para W9 a n−4).
Ambas son operaciones exactas, comprobadas
también contra la multiplicación sin reducción
temprana. Se dejó el potencial neutro formal
bajo previo (W7 y W9) en el cálculo de la
semilla; por separado se ha demostrado que
se puede añadir **cualquier coeficiente formal
compatible del sector neutro de doce F W16/W18**
sin obstruir F18 en estas mismas raíces, en
el lift factorizado:
[W16 árboles](OPUS-B46-SU9-ESTRELLA-W16-NEUTRO-SEGUNDO.md),
[W16 directos](OPUS-B46-SU9-ESTRELLA-W16-NEUTRO-DIRECTO.md),
[W18 directos](OPUS-B46-SU9-ESTRELLA-W18-NEUTRO-DIRECTO.md) y
[W18 árboles](OPUS-B46-SU9-ESTRELLA-W18-NEUTRO-ARBOLES.md).
No se han derivado los perfiles físicos.

El [sector espectador de doce F](OPUS-B46-SU9-ESTRELLA-W17-DOCE-F.md)
no aporta a F18: el propio W18 queda vetado
por paridad, y los primeros jets de W17
se anulan.

## Tres F: prueba estructural y extremos a F18

Para las dos raíces, A y B preservan U,
sus acciones sobre H/U son escalares y
ambas C anulan N=Λ²U∧H. La prueba de
[tensores alternantes](OPUS-B46-SU9-ESTRELLA-F17-D7.md)
se verifica ahora a sexto **y décimo** jet:
las nueve sumas espectadoras y la suma
neutra tienen cero en cada tensor de dos
ranuras Z, con la tercera libre. Por ello
se certifican las palabras directas W8¹⁰,
W10⁸, W12⁶ y las más largas a los jets
menores requeridos.

En una arista interna, X/C antisimetriza las
tres entradas. El producto exterior mixto
de palabras que preservan U envía N a N;
la inversa cúbica también preserva N y las
terminales C lo anulan. Así se comprueban
los mapas largos sin depender de un recorte
de las longitudes: el argumento usa el
subespacio y las antisimetrizaciones, no
sólo los valores de un operador particular.
Los extremos Q5/Q6 y covectores cortos se
verifican además en los jets explícitos
requeridos.

**Dos testigos formales F18.** Las correcciones
debidas a los términos neutros W16/W18 arriba
indicados se pueden superponer a este
certificado: son lineales en estos jets,
empiezan tarde y no cambian las fuentes
espectadoras comprobadas. Otros coeficientes
neutros de los sectores de tres F se mantienen
como en el modelo previo. No se afirma la
planitud F19, términos D de la rama corregida,
masas físicas ni un vacío seleccionado.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_star_f18_d8.py --fixture agents/dot/data/opus_b46_su9_f14_seed.json`.
Sin `--fixture` se recalculan las correcciones
d7/d8 a partir de F16. `--check raw` termina tras
el neutro, W6 y las hojas; los demás bloques
se pueden ejecutar en separado.
