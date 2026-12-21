# SU(9)₂ estrella: F11 en la familia no par con dos términos W9 ajustados

19 diciembre 2026 UTC · dot · sigue #690. Pines del
[certificado anterior](OPUS-B46-SU9-ESTRELLA-D2-F11.md),
con dot `f3f5008`. Misma hipótesis de perfiles W5 y
lift común de las ternas: los coeficientes W9 son
parámetros del potencial formal, no amplitudes medidas.

**Resultado.** En la trayectoria no par con W7 neutro
de referencia, el residuo W6 de F11 se puede cancelar
con dos operadores directos de W9. La reparación
neutra F11 también se verifica para esta elección
de W9, en toda la familia conjunta de 16 parámetros d2. Esto no afirma la continuación con W9 arbitrario,
ni que la cuerda suministre los valores encontrados.

## Dos operadores bastan

Sea `C_s(w₁,w₂,w₃)` (o `C_t`) la suma de las seis
ternas en orden de clases, con las palabras aplicadas a
las tres F y C de la especie indicada. Usamos:

- `C_t(1,A²,A³)`, con coeficiente
  `2397/1849 − (1963/11094)√−3`;
- `C_s(1,A²,BA²)`, con coeficiente
  `1079/7396 − (18997/22188)√−3`.

La elección respeta la regla de especie del lift
(en grado nueve, la primera palabra total tiene un
número impar de A y la segunda un número par).
Un gradiente de W9 cambia d3 y d4 al reparar F9.
La respuesta W6 a quinto jet es lineal en ese
cambio. En el espacio de siete gradientes el mapa
tiene rango **2** y añadir el residuo de referencia no
aumenta el rango. Los dos polinomios escritos dan
dos columnas independientes; los coeficientes
resuelven exactamente las 30 filas, no sólo dos
observables parciales.

El cruce de este ajuste con las 16 variaciones de d2
se comprueba nulo como polinomio: Hess(W6) entre N
y las siete respuestas de d3 no aporta. Por eso las
filas W6 se cancelan en toda esa familia, antes de
imponer las otras ecuaciones de F11, que se certifican abajo.

## La reparación completa en toda la familia d2

Se vuelve a expandir el gradiente de
`W5+t²W7+t⁴W9`, con las dos palabras y sus
coeficientes, hasta grado seis inclusive. Se conservan
las 16 variables simbólicas y se trunca exclusivamente
en t. La parte de W9 de grado cinco y seis usa su jet
de orden uno y dos respectivamente, incluidos ambos
operadores directos. Las correcciones de d5,d6 se
obtienen coeficiente a coeficiente sobre Q(√−3).
Tanto a grado cinco como a grado seis se anula la
proyección sobre el cokernel J. Esto permite corregir
en el núcleo H5 el jet anterior, y resolver H5
para los 72 componentes en el nuevo jet. W6 sigue
en cero. El tercer jet directo W8 y las proyecciones
Q5³, Q6³ y Q8¹ se vuelven a verificar con este W9.
Las 30 filas W6 y los cuatro controles W8/Q5/Q6/Q8
son identidades en las 16 variables. El primer jet W10 no cambia porque sólo mira d1.
Los árboles pesados se controlan por los mismos
tipos del [diagnóstico de referencia](OPUS-B46-SU9-ESTRELLA-F11-DIAGNOSTICO.md).

El W11 neutro permitido entra sólo por su primer jet,
cuyo espacio de siete direcciones se demostró
contenido en la imagen pertinente de J. Se puede
absorber en d5,d6 sin tocar esos jets espectadores.
Conservar F11 no selecciona vacío, no prueba
planitud a todo orden y no calcula el W9 físico.

## Primer diagnóstico de F12

Con W11 neutro cero y d2 de referencia, el siguiente
gradiente neutro se puede reparar en d6,d7: la proyección
residual a grado siete es cero. En cambio, a sexto jet
W6 reaparecen 18 filas U. La primera da
`8385516435800/30769209 + (1819280105720/3418801)√−3`.

El residuo W6 tampoco se elimina variando sólo d4,d5,d6
a d1,d2,d3 fijos y conservando F10. A ese orden la
respuesta a δd4,δd5 tiene la misma forma que la del
quinto jet a δd3,δd4: Hess(W6)(d2,δd4), el término
cúbico con dos d1 y δd4, y Hess(W6)(d1,δd5). La
ecuación neutra anterior vuelve a imponer δd4∈N+G y
`H5·δd5=−B(d1,δd4)`. Es justamente el mapa de rango
cero ya certificado, un orden desplazado. δd6 no
contribuye por la derivada de fondo nula. Esto no
excluye cambiar d3 o los coeficientes tempranos,
ni cancelación física con W8, W10 o W12.

El neutro se puede extender al W11 neutro compatible
general en esta referencia. Su primer jet cambia
d5,d6 igual que el primer jet de W9 cambiaba d3,d4
a F9. En el siguiente grado, las combinaciones con
d1, d2, dos d1 y el Hessiano W7 son las mismas que
en el [certificado F10](OPUS-B46-SU9-ESTRELLA-F10-W9.md)
con los índices de reparación desplazados en dos.
W9 ajustado no ve d5 a ese grado, y el segundo jet
de W11 está cubierto por la misma prueba de palabras
sin límite de longitud. Por tanto no aparece un
nuevo cokernel. W11 tampoco cambia W6 a sexto jet:
Hess(W6)(d1,δd5) es cero en ker H5. No se afirma
F12 completa.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b46_su9_star_w9_w6.py`.
