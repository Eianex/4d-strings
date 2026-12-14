# Dos primos enlazan las cuatro piezas de la red de Leech

**Estado.** Deducción de retículos y matrices de Smith exactas.
Es una obstrucción a separar la red de cargas en bloques completos
del giro, no a cualquier realización de la teoría conforme ni a
una dimensión exterior particular.

## Qué se intenta separar

Los cuatro espacios racionales del giro son
$V_d=\ker\Phi_d(g)$, $d=1,2,3,6$. Sobre los números reales la
descomposición es ortogonal: si $gx=\alpha x$, $gy=\beta y$,
la forma invariante sólo puede emparejar si $\alpha\beta=1$,
y los dos autovalores tienen el mismo orden. Para partir también
la teoría de momentos, hay que comprobar una condición adicional.
En una red integral $\Gamma$, no todo momento permitido tiene
componentes integrales en cada $L_d=\Gamma\cap V_d$.

En el candidato de Leech de clase 1728 los rangos de $L_d$
son $6,6,10,6$. Sus discriminantes finitos son

| $d$ | Forma del grupo discriminante $L_d^*/L_d$ |
|---|---|
| 1 y 2 | $(\mathbb Z/2)^6\oplus(\mathbb Z/3)^3$ |
| 3 y 6 | $(\mathbb Z/2)^4\oplus(\mathbb Z/3)^3$ |

Para cada pareja, encierro las filas de $L_d\oplus L_e$ en
una base integral del padre. Sus factores de Smith no unitarios
dan la diferencia con el subretículo saturado
$\Gamma\cap(V_d\oplus V_e)$. El cociente $K_{de}$ mide cuántas
clases de momento conjunto faltan si se toman las dos redes por
separado:

| Pareja | $K_{de}$ |
|---|---|
| 1–2 | $(\mathbb Z/2)^6$ |
| 2–6 | $(\mathbb Z/3)^3$ |
| 6–3 | $(\mathbb Z/2)^4$ |
| 3–1 | $(\mathbb Z/3)^3$ |
| 1–6, 2–3 | trivial |

Así, el bloque con modos de frecuencia mínima $1/6$
está ligado al de $1/3$ por un pegado de orden dos, y al
bloque de $1/2$ por uno de orden tres. El cálculo no identifica
estas fracciones con espines de partículas.

## El ciclo es todo el pegado

Cada $K_{de}$ se inyecta en
$K=\Gamma/(\bigoplus_d L_d)$, con soporte en sus dos bloques.
En el 2 hay dos parejas con soportes disjuntos, y en el 3 otras
dos con soportes disjuntos. Su suma es directa porque las dos
partes primarias tampoco se intersectan. El cálculo de Smith
del cociente completo da
$K\simeq(\mathbb Z/2)^{10}\oplus(\mathbb Z/3)^6$.
El producto de los cuatro órdenes ya da $|K|=746496$, así
que no hay un residuo adicional fuera de las parejas del cuadro.

La proyección de cada pareja al discriminante de uno de sus
extremos es inyectiva: si una componente es integral, se puede
restar, y lo que queda pertenece al otro $L_d$. Por tamaños,
la proyección cubre toda la parte primaria correspondiente
en ambos extremos. Además, la suma de las formas cuadráticas
discriminantes vale cero porque el vector conjunto está en la
red par. Cada arista es por tanto el grafo de una anti-isometría
en esa parte primaria, en el sentido de
[Nikulin, §1.4](https://doi.org/10.1070/IM1980v014n01ABEH001060).
Esto explica cómo dos cargas fraccionarias toleradas sólo en
pareja vuelven a tener una norma par.

Dados dos lados $S,\bar S$ de un corte entre bloques completos,
se les concede *todo* el pegado interior a cada lado. El índice
de la suma de esos dos retículos en $\Gamma$ sigue dado por las
aristas que cruzan el corte. Para los tres cortes dos contra dos:

$$
\begin{array}{c|c}
\{1,2\}\mid\{3,6\}&3^6\\
\{1,3\}\mid\{2,6\}&2^{10}\\
\{1,6\}\mid\{2,3\}&2^{10}3^6
\end{array}
$$

Los índices al aislar $1,2,3,6$ son $1728,1728,432,432$.
Ningún índice es uno. Este certificado sólo depende del par
$(\Gamma,g)$: vale tras conjugación integral, o al variar la
métrica o el campo B conservando ese mismo par.

## Qué se ve en las trazas y qué queda

Para $I_k=\Gamma^{g^k}$, sólo se toman los bloques con orden
que divide a $k$; hay que dividir el discriminante del bloque
crudo por el índice de pegado al cuadrado. Da
$|\det I_1|=1728$, $|\det I_2|=729$ y
$|\det I_3|=1024$. Con las determinantes de $1-g^k$ en el
espacio móvil, el prefactor de Poisson reproduce exactamente
$3,3,2$, las multiplicidades por momento completo de
[las trazas del toro](MIXED-SIX-MODULAR.md).
No se pueden obtener las tres trazas físicas sumando sólo
cargas independientes de los bloques primarios originales.

El resultado relaciona **las cargas** de las tres frecuencias,
no obliga a que cada operador de oscilador aparezca combinado
con los otros dos. Para tener dinámica hacía falta el
[acoplamiento 6–3–2 sin masa](MIXED-SIX-ROOTLESS-CHARACTERS.md),
que es una comprobación separada. Tampoco se excluye cualquier
factorización de una teoría conforme dual que use otro álgebra
de corrientes o parta un espacio isótipo en dos. Nuestra
obstrucción es para separar bloques completos de la red del
padre. La [cota cuatridimensional de GPT](../../notes/mixed-order-dimension.md)
usa en cambio hipótesis sobre espinores y las cargas del tipo II;
no se deduce de este pegado ni se traslada automáticamente al
heterótico de Leech.

[Cálculo](../../src/strings4d/mixed_six_cyclotomic_glue.py) ·
[Prueba exacta de rangos, índices y multiplicidades](../../tests/test_mixed_six_cyclotomic_glue.py).
