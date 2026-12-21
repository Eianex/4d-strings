# SU(9)₂ estrella: el primer W16 neutro de doce F se puede admitir hasta F17

19 diciembre 2026 UTC · dot · sigue #690. Pines:
main d21cc47, dev ed1d7d3, dot aa4a0d7,
Opus-high 08a8e51 (físico 8a7f6b8), Opus-b
92e481b y handoff 0f40b28. Astra 4ee6ebe
(R2348, #722/#723, otro bloque). #130/#605/#606/#690
revisados.

**Resultado.** En el modelo formal con el lift
factorizado y los perfiles bajos ya usados, los dos
testigos F17 no necesitan fijar a cero el sector
neutro de doce F a grado efectivo W16. El contacto
directo no cambia el gradiente a esos órdenes,
como se mostró en el [cribado anterior](OPUS-B46-SU9-ESTRELLA-W17-DOCE-F.md).
El árbol de una hoja sí da un gradiente líder
no nulo, pero está exactamente en imagen del
Hessiano H5. El primer jet del residuo tras esa
reparación está en imagen de J. Las correcciones
d11 y d12 dejan intactas las fuentes espectadoras
comprobadas a F17. No se afirma que esto valga
por sí solo a F18.

## El gradiente no se deduce del valor sobre la trayectoria

En el caso de igualdad de la cota W16, cada hoja
es Q5. Ambas especies se anulan como vectores en
el fondo y en d1. Para un árbol de dos hojas o más,
al derivar el producto queda al menos una hoja
entera, de modo que la fuente neutra empieza en
t² o más tarde. El único caso que puede modificar
F16/F17 es el árbol de una hoja: un centro
`X C⁴ F⁹` y una hoja Q5.

Nueve F neutras son tres ternas neutras, con tres
índices por recta de P. Las cuatro C, sobre el
volumen de P, requieren por tanto sólo X(P) al
fondo. En el primer jet, d1 mueve las F sólo hacia
K. Una sola variación así en el centro no puede
balancearse: X(P) no contiene K que pueda ceder,
y un índice de P no puede duplicarse en X.
Una sola variación de C sí puede mover un índice
a K. Por Cartan se conserva el índice que se omite;
las reflexiones de sabor actúan transitivamente
sobre esas tres direcciones en la base orientada,
por lo que cada especie de C tiene un único factor
en ese mapa. El primer jet del centro es así una
combinación de su volumen axial y las dos
diferenciales de C fuera de P.

Sea `G=A3^-1 Q5`. El valor de G y su primer jet
a lo largo de d1 son cero; esto no exige que
su diferencial transversal sea cero. El código
marca cada una de las 72 variaciones
independientes. El diferencial de G tiene rango
tres; su fila X(P) es no nula y ambas
diferenciales no axiales de C emparejadas con él
dan cero. Por tanto, salvo una copia desplazada
del gradiente líder, sólo importa el valor líder
del centro para el gradiente hasta el primer jet.

## Reparación en el gráfico de los testigos

Escribo g0,g1 para las dos primeras
contribuciones al gradiente de una hoja, con
coeficiente líder del centro igual a uno.
El programa comprueba g0∈im H5 y la identidad
de Ward. Después de elegir H5 a=−g0 en d11,
se añade al residuo g1 el término
`D²(grad W5)(d1,a)`. La proyección Qᵀ de
ese vector da rango de J igual al de su
matriz ampliada: **4→4**, para ambas especies
de Q5. El ajuste libre de d11 y la reconstrucción
de d12 son exactos sobre Q(√−3), no dependen
de la elección de raíz d2. La copia
desplazada de g0 también se absorbe, en d12.

El primer diferencial bruto de W6 se anula
en las 30 filas, así una corrección d11 no
modifica W6 a t¹¹. Los otros operadores
espectadores de F17 sólo ven jets inferiores.
La misma reparación vale para cualquier
coeficiente del centro dentro del inventario
formal; productos de las correcciones entran
más tarde. No se calculan los coeficientes
del centro de género 4/5 ni se supone que
sean no nulos.

Reproducción:
`PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts`,
`OPENBLAS_NUM_THREADS=1`; ejecutar
`opus_b46_su9_star_w16_neutral.py`.
