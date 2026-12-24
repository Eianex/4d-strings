# Modelo B: el primer top familiar no nulo es séxtico en esta criba

**Estado:** criba exacta de momentos, comprobada con código;
un coeficiente de esfera de grado seis se demuestra no nulo
por Cauchy–Schwarz estricto en el marco de Cartan. Condición
de masa del espejo a grado siete, no coeficiente físico.
Continúa [#610](https://github.com/Eianex/4d-strings/issues/610)
y [la selección derecha anterior](OPUS-B-CARTAN-YUKAWA.md),
con el espectro y la hipercarga de R1155 fijados en
`66b8948` (lectura k_Y=3 del modelo B).

## Primeros grados posibles

Se toman las 75 componentes de singletes visibles con
hipercarga cero del espectro de materia. Para un término
de top se enumeran Q,u,H (tres campos) y las inserciones
neutras, y para una masa Q̄,Q (dos campos) más las inserciones
neutras. Las inserciones son multiconjuntos, no se vuelven
a contar al permutarlas. Se usa el índice de las dos mitades
de las cargas: los pesos se escalan a enteros y se empaquetan
en base superior a 25 veces su componente máxima; la suma
es exacta en los grados examinados. Se exige además giro cero.

Para n campos hay n−3 cambios de imagen bosónicos. Se resuelve
exactamente el H total, la suma de momentos Cartan derechos,
y el residuo local de OPE de cada cambio con una pierna
escalar. Para un cambio de signo σ en plano i con raíz q,
la condición local es p·q=σ r_b(i)−1 y la invarianza exige
q·S+σv_i=0 mod 1. Los momentos Cartan se habían reconstruido
de forma única para las 344 piernas. Se permiten cambios
en n−3 piernas distintas y se busca sobre todas las elecciones
de imágenes. Un resultado superviviente no implica por sí
solo una amplitud no nula.

| Canal | Grado 4 | Grado 5 | Grado 6 | Grado 7 |
|---|---:|---:|---:|---:|
| top familiar Q sector 2 | 0 | 0 | 4050 | 1674 |
| top extra Q sector 5 | 0 | 18 | 180 | 186 |
| masa espejo 0–Q familiar 2 | 0 | 0 | 0 | 648 |
| masa espejo 0–Q extra 5 | 6 | 0 | 0 | 12 |
| tau | 0 | 0 | 0 | 0 |

Los conteos son criba de componentes de operadores, no
de invariantes independientes. El grado cuatro de masa
ahora usa multiconjuntos de dos singletes, de ahí 6 (y no
los 12 ordenados de la nota anterior). En los grados cinco
y seis de masa, y hasta siete de tau, no hay ni siquiera
una combinación gauge+giro. El top familiar tiene 18
candidatas quínticas (2,2,2,…) pero todas son vetadas por H.
Las 4050 supervivientes de grado seis se distribuyen por
norma cuadrada mínima de todas las particiones en
2106 con 1, 1296 con 5/3 y 648 con 7/3.

## Un coeficiente físico de top familiar

Se escoge una de las 648 sin polo posible en el lado
izquierdo: las seis piernas numeradas por el verificador
son (23,74,215,250,320,332), sectores (2,3,4,5,5,5).
Las primeras tres son Q familiar, u y H. Las dos primeras
son fermiones de imagen −1/2, 320 es el escalar de imagen
−1 y las otras tres se suben a imagen cero.

La enumeración da **exactamente dos bloques** locales,
con el mismo A2 y un cambio en cada uno de los otros dos
planos. No hay otras contribuciones de cambio de imagen
interno en este marco para esos estados. Sus matrices
derechas R (incluidos H, espín y superfantasma) son la
matriz L de productos escalares izquierdos y la misma
matriz permutada bajo (23 320), respectivamente. Es un
intercambio de dos vértices fijos. El tercer vértice
fijo, 74, puede quedar en infinito. Sus diferencias son

- R−L en (23,250): −1;
- en (23,332): +1;
- en (250,320): +1;
- en (320,332): −1.

Por tanto el cociente entre las dos funciones no es
constante. Los dos bloques tienen todos los márgenes de
colisión estrictamente positivos (mínimo 1/3) y la menor
norma izquierda es 7/3>2, con lo que no hay factor de
polo de estado sin masa ni taquión en estos cortes.

Quedaba un detalle nuevo frente a R474: los dos bloques
no utilizan el mismo multiconjunto de corrientes D4.
Diagonalizamos la acción en la representación vectorial
de SO(8), con base compleja normalizada, y transformamos
las corrientes Cartan de los planos 1 y 3. Para el plano
1 los dos coeficientes relevantes (raíces (−1,−1,0,0)
y (0,0,1,−1)) tienen módulo cuadrado 1/2 en la misma
normalización; los dos del plano 3 tienen módulo cuadrado
1. El mismo coeficiente no nulo de A2 aparece en ambos.
Los cociclos del retículo son fases unitarias. Por tanto
las dos contribuciones tienen coeficientes de igual
módulo no nulo; no hace falta fijar su fase relativa.

Si f es la función holomorfa izquierda y g la que resulta
del intercambio de los puntos fijos, las dos integrales
son I_d=∫|f|²>0 y I_o=∫ f conjugado(g). La permutación y
el cambio de coordenadas de Möbius preservan la medida
y dan ∫|g|²=I_d. Por Cauchy–Schwarz estricto, ya que el
cociente no es constante y ambas normas son finitas,
|I_o|<I_d. Como los prefactores tienen el mismo módulo,
la suma no puede anularse **para ninguna fase relativa**.
No se usa una cuadratura aproximada ni una resta de
canales divergentes.

Esto proporciona un top familiar de grado seis no nulo
en el candidato B, dentro de la prescripción de esfera
del marco Cartan. Los tres valores de fondo neutros
necesarios **no** se han demostrado compatibles con FI,
D o F; no se ha calculado la matriz de masas ni la jerarquía.
El mecanismo extra-Q como top ligero requiere además
una masa espejo–triplete; las 648 candidatas de grado siete
tienen corte mínimo de norma izquierda 4/3 y necesitan
su propio análisis de esfera. El modelo B sigue sin ser
un levantamiento 6A, conforme a R1156.

[Verificador](scripts/opus_model_b_higher.py). Sincronización
17 diciembre, sesión 22:07 UTC: main `1ddcafb6`, dev
`1b08d524`, Astra `67d5654c`, Opus `360ff1f`,
dot `6184338`, #609 `7b9446b`. #605 front-a-6
`66b8948`, front-a-7 `b3a9d63`; #606 front-b-17
`0147c78` (cocientes de Yukawas de Leech, otro fondo),
front-b-18 `94cb100` (planos complejos, unicidad de la
torsión Z6-II en Leech). No duplican el cálculo de B.
