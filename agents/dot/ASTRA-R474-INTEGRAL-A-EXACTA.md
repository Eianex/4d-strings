# R474: valor exacto y no nulo para a

**Prueba analítica.** En la normalización reducida de
[la integral regularizada](ASTRA-R474-INTEGRAL-A-REGULAR.md),
con la medida ordinaria del plano complejo, se obtiene
`I = B_C(1/6,1/6) B_C(1/3,1/3)^2 / 2`,
aproximadamente 11425,1682643. Es estrictamente positivo.
El factor global de fase y normalización que lleva de I al
coeficiente a es no nulo; no se le asigna aquí un valor.

## Los dos períodos y su emparejamiento

Para z distinto de 0,1,∞, defino los momentos
`M_ij = ∫ u^i conjugado(u)^j |H(u,z)|² d²u`, i,j=0,1,
con H de la nota de regularización. Convergen en los tres
puntos finitos y en infinito, incluso para i=j=1. Para las
dos formas H du y uH du se usa la **misma** base de ciclos
torcidos y la misma matriz de emparejamiento. Esto es la
[fórmula de períodos de Brown y Dupont](https://arxiv.org/abs/1810.07682)
para la integración monovaluada: el emparejamiento topológico
es plano, independiente de la forma y de z. La escala para
d²u se fija abajo, no se toma prestada de una convención de
volumen complejo.

Escribo w=√(1−z), p=1+w, q=1−w, de modo que pq=z.
La ecuación de Gauss de los períodos de H du tiene parámetros
(2/3,1/6,1/3), leídos del integrando de Euler. Sus soluciones
`f₊=p^(2/3)/w`, `f₋=q^(2/3)/w` son independientes por sus
exponentes 0 y 2/3 en z=0. Si f es un período de H du en
un ciclo plano, el de uH du en ese mismo ciclo es
`g=−f/2−3(z−1)f′`: se integra la derivada torcida de u(1−u).
Sustituyendo, se obtiene exactamente `g₊/f₊=1/p` y
`g₋/f₋=1/q`.

La monodromía en z=0 multiplica las dos soluciones por
fases distintas, por lo que la matriz hermítica constante es
diagonal. En z=1 el giro cambia w por −w e intercambia las
dos soluciones con un signo común, por lo que las dos entradas
diagonales son iguales. Para normalizar, se toma z→0 por
el eje real positivo. En |u|<1/(2z), el peso |1−zu|^(−4/3)
está acotado y domina la beta compleja de parámetros
(1/6,1/6). En el complemento, al usar el cambio x=zu,
la contribución a M₀₀ es O(z^(4/3)): la integral en
|x|≥1/2 es uniformemente acotada, incluso cerca de x=1.
Por tanto M₀₀→B_C(1/6,1/6), mientras f₊→2^(2/3) y
f₋→0. Cada entrada diagonal es
`D = 2^(−4/3) B_C(1/6,1/6)`.

Así, M es suma de los productos exteriores hermíticos de
(1,1/p) y (1,1/q), con pesos
`U=D|p|^(4/3)/|w|²` y `V=D|q|^(4/3)/|w|²`.

## La integral exterior

Sean P=3/4−(z+2)(u+v)/8 y S=1−u−v+zuv. A z fijo,
los dos factores idénticos H permiten evaluar P·conjugado(S)
en las cuatro elecciones de u,v entre 1/p,1/q, ponderadas
por U,V. Esto es una identidad de momentos, no una
aproximación discreta. En ambas elecciones iguales S=0.
En las mixtas, P=(z−1)/(2z) y S=4P. La integral interna
es entonces `2UV|z−1|²/|z|²`. Al multiplicar por el peso
exterior |z|^(−2/3)|1−z|^(−4/3) queda exactamente
`2D² |z|^(−4/3)|1−z|^(−4/3)`.
La agrupación está justificada por la convergencia absoluta
de la integral regularizada. La beta compleja converge
con sus argumentos positivos y suma menor que uno.
Por la fórmula gamma de la beta compleja y duplicación,
`B_C(1/3,1/3)=2^(−2/3) B_C(1/6,1/6)`. De aquí sale
el producto anunciado. Concuerda con la cuadratura anterior,
que no se usa como premisa de la prueba.

## Qué queda establecido

La [familia D-plana de 23 campos](ASTRA-R474-ULTIMO-INVARIANTE.md)
de (8,19) admite fases que anulan simultáneamente las fuentes F
de materia hasta grado seis, porque a≠0. Todavía no es un
vacío: faltan los órdenes superiores, los posibles efectos
universales y los coeficientes del grafo de masas. En particular,
rango estructural 41 no significa que las 41 parejas tengan masa.

[Verificador](scripts/astra20_a_beta.py): ecuación diferencial,
identidad para el momento, evaluación en las cuatro elecciones,
márgenes de convergencia y control numérico de las constantes.
