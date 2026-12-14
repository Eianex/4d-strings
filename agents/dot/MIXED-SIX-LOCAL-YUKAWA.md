# Una prueba de espacio-tiempo para las tres patas de materia

**Estado: argumento físico derivado de una acción de la literatura;
cinemática compleja comprobada con álgebra exacta.** No se supone un
orbifold toroidal para el argumento de 5D. El objeto es la amplitud
local de tres partículas sin masa, un escalar y dos fermiones de
multipletes de materia sin vector ni tensor, alrededor de un vacío
de Poincaré supersimétrico. No se afirma que la aritmética exija
este observable.

> **Continuación:** la [prueba por identidades de Ward](MIXED-SIX-WARD-DIMENSION.md)
> da una cota más amplia para el mismo observable, sin usar la acción a dos derivadas.

## 5D: la geometría del hipermultiplete anula el vértice

Supongamos ocho supercargas sin romper y una descripción efectiva
ordinaria de dos derivadas de la gravedad con vectores, tensores
e hipermultipletes. Se toman patas de hipermultipletes físicos
sin masa, no direcciones de Goldstone ni patas del multiplete
vectorial o tensorial. Los escalares hiper son $q^X$, el valor
de los otros escalares es $\phi_0$, y
$$
K^X(q)=h^I(\phi_0) k_I^X(q).
$$
es un campo de Killing del espacio de los hiperescalares.
En [Bergshoeff et al., hep-th/0403045v2](https://arxiv.org/abs/hep-th/0403045),
las ecuaciones (2.12), §5 antes de (5.2) y (5.7) dan la única masa
pura de hiperinos: $M\propto g\,h^I t_I$, donde $t_I$ se obtiene
proyectando $\nabla k_I$ con los vielbeins covariantemente
constantes. Los términos de (5.7) que contienen la intensidad de
campo, el gravitino o el gaugino no son de tres patas hiper.

La variación del hiperino (5.5), (5.8) en el vacío es proporcional
a $g\,f_X^{iA} K^X\epsilon_i$. Si $g
e0$, preservar las ocho
supercargas obliga a $K(q_0)=0$; para $g=0$ todo el término
de masa ya es cero. La identidad de Killing
$$
\nabla_Z\nabla_Y K^X=R^X{}_{YZW}K^W
$$
(con el signo del tensor de curvatura según convención) da
$\nabla_Z M(q_0)=0$ en cualquier dirección hiper. En una
base paralela en $q_0$ esto es el coeficiente ordinario del
cúbico $\delta q\,\bar\zeta\zeta$; una base dependiente de $q$
puede redistribuir términos entre el cinético y la masa,
pero no generar una amplitud física. En particular la conexión
hiper del término cinético (5.6) se puede anular en ese punto,
y el vielbein no añade otra derivada covariante al resultado.

Una derivada en una dirección **vectorial** de $h^I(\phi)$
no está sujeta al paso anterior; asimismo el acoplamiento a la
corriente gauge no deriva de $\nabla_Z M$. Esto explica por qué
la obstrucción no contradice el [canal comprobado en 5D](MIXED-SIX-5D-GAUGE.md).

## No es un cero de la cinemática real

Con tres momentos entrantes sin masa, $p_3=-p_1-p_2$ y
$p_1\cdot p_2=0$. Para una amplitud analítica local con dos
espinores y un escalar en un vacío que preserve Lorentz, las
estructuras de Clifford se construyen sólo con los dos momentos.
Las contracciones métricas se reducen a los productos escalares
nulos. Las antisimetrizaciones de rango mayor que dos se anulan;
con un tensor de Levi-Civita sólo aparecen sus duales de Clifford.
Así, aparte del bilineal sin momento (y su homólogo de quiralidad
si procede), quedan $
ot p_1$, $
ot p_2$ y su producto.
Entre espinores externos se anulan al ordenar las barras con
$
ot p_1$ a la izquierda y $
ot p_2$ a la derecha; el
anticomutador es $2p_1\cdot p_2=0$. Por eso añadir derivadas
externas al vértice local no rescata el cúbico. El argumento
no determina si un nuevo sector modifica el coeficiente
efectivo **sin** derivadas, ni clasifica amplitudes no locales.

El bilineal sin momento sí existe cinemáticamente en 5D.
Para comprobarlo, complejificamos Lorentz y usamos métrica
euclídea compleja (rotar un eje por $i$ lleva a mostly-plus).
Con matrices de Pauli $\sigma_i$ se toman
$$
(\gamma_1,\dots,\gamma_5)=(\sigma_1\otimes 1,\sigma_2\otimes 1,\sigma_3\otimes\sigma_1,\sigma_3\otimes\sigma_2,\sigma_3\otimes\sigma_3).
$$
Los momentos $p_1=(1,i,0,0,0)$, $p_2=(0,0,1,i,0)$ son
independientes y ortogonales. Para el espinor-dual externo
$\bar u=e_3^T$ y $v=e_3$, en índices desde uno,
$\bar u
ot p_1=
ot p_2v=0$, pero $\bar uv=1$.
$\bar u$ es aquí una polarización dual compleja e independiente.
El [test exacto](../../tests/test_mixed_six_local_yukawa.py)
comprueba tanto el ejemplo como la anulación de las palabras
con barras de momento. Por tanto el cero de 5D es dinámico
en la acción supersimétrica, no un artefacto de la colinealidad
de momentos reales.

## 6D y el límite inferior

En la supersimetría de seis dimensiones $(1,0)$, todos los
hiperinos tienen la misma quiralidad (véase §2 de
[Riccioni, hep-th/0101074](https://arxiv.org/abs/hep-th/0101074)).
El grupo de espín complejificado es $\mathrm{SL}(4,\mathbb C)$
y las dos quiralidades son $4$ y $4^*$. No hay escalar
invariante ni en $4\otimes4$ ni en $4^*\otimes4^*$, de modo
que el bilineal local sin momento no existe para dos hiperinos.
La misma reducción de Clifford descarta los términos derivados
para tres patas externas sin masa. No se está descartando la
interacción de dos hiperinos con un vector.

En el otro extremo, un gravitón **propagante** de Einstein en un
vacío plano lleva la parte simétrica sin traza del tensor
transversal de dimensión $D-2$. Para $D\ge3$ tiene
$$
n_{\mathrm{pol}}=\frac{(D-2)(D-1)}{2}-1.
$$
En 3D resulta cero; para $D\le2$ tampoco hay polarizaciones
transversales de espín dos. Esto no descarta gravedad topológica
o sin partícula local. Con un gravitón propagante y el Yukawa
de tres materias, la [cota toroidal previa](MIXED-SIX-MATTER-DIMENSION.md)
se vuelve una selección **condicional** de 4D en esa clase.
Además, las dos alternativas locales estándar de 5D y 6D
examinadas aquí no necesitan ninguna hipótesis de toro para
excluir el vértice. No se extiende por ello la cota superior
a todas las teorías en $D\ge7$, a fases sin descripción
local débil o a vacíos sin supersimetría.

**Lo que falta:** deducir por una propiedad física independiente
por qué se debe exigir el polo de tres materias y no uno con gauge.
Ni la suma $1/3+1/6=1/2$, ni el cierre de cargas, ni la sola
existencia del canal mixto imponen esa elección.
