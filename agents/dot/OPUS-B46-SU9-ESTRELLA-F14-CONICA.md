# SU(9)₂ estrella: dos testigos F14 sin seleccionar el perfil W6

19 diciembre 2026 UTC · dot · sigue #690. Pines:
main d21cc47, dev ed1d7d3, dot 0111e4b,
Opus-high 08a8e51 (físico 8a7f6b8), Opus-b 92e481b,
Astra 3bb62d4 (R2344, #715/#716). El transporte
de Astra trata otro bloque; no se usa en esta prueba.

En el [testigo anterior](OPUS-B46-SU9-ESTRELLA-F14-CANALES.md)
quedaban tres relaciones sobre coeficientes W6.
Se cambia d2, no las amplitudes W6. Se conserva
W7 de referencia, los dos W9 neutros ya fijados
y W11=W13 neutros cero.

## Tres eliminaciones y una cónica

En las 16 coordenadas de d2, los operadores de
F12 fijan un corte afín de rango siete, de
dimensión nueve. W6 al séptimo coeficiente añade
cuatro ecuaciones afines compatibles. Quedan cinco
coordenadas u. W6 al octavo coeficiente tiene
18 filas no nulas, todas en U, con 12 monomios y
rango cuatro en sus coeficientes. Una relación
lineal elimina u1 y dos ecuaciones determinan
u0 y u4; queda una cónica lisa en u2,u3 sobre
K=Q(√−3). La sección u3=0 es cuadrática
irreducible sobre K. Se sustituyen exactamente
las otras coordenadas en el cociente, sin
redondear las raíces.

Las reparaciones tardías de d5, d6, d7 y d8 no cambian
respectivamente W6 en los jets 6, 7, 8 y 9: se comprueban la derivada
lineal y la Hessiana entre d1 y ker(H5).
Signos, rangos y reducción se calculan sobre K.

## Comprobación en ambos puntos

Las reparaciones neutras 8 y 9 se hacen en el
cociente cuadrático. Las 30 fuentes W6 se
anulan hasta el octavo coeficiente. Se prueban
también los operadores de F13, los extremos,
mapas internos y palabras de F14 con las 2943
asignaciones por fibra y la cota de árboles
anterior. No se afirma que toda la cónica
satisfaga estas condiciones adicionales.

## En F15 se agota este corte, no el modelo

En los dos puntos reaparecen las 18 filas W6
de U en el noveno coeficiente. De hecho, en
toda la cónica del corte fijado, el neutro 8
se repara y quedan 18 filas de W6 no idénticas
a cero. Para las dos primeras filas se obtienen
dos resultantes de grado seis al eliminar u2.
Su máximo común divisor es 1 en K[u3]. Por
tanto, en esa cónica no existe ni siquiera sobre
ℂ un punto que vuelva a anular por separado
todos los operadores W6 en F15. Esto no excluye
cancelaciones con un perfil físico particular
ni ajustes de jets libres fuera del corte.

F14 no exige relacionar las amplitudes W6 entre
sí. El resultado no fija las amplitudes neutras,
no prueba continuación a todos los órdenes ni
selecciona un vacío.

Reproducción:

    PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 python agents/dot/scripts/opus_b46_su9_star_f14_conic.py

La opción --raw-only termina tras verificar la cónica de W6.
La opción --next-w6 verifica también los dos resultantes de F15.
