# Amplitud de vectores RR de órdenes mixtos en tipo II

Estado: `formal` para el balance de cargas, la acción reticular y la
identidad del determinante. El cálculo de correladores se clasifica como
`heuristic` según la convención del repositorio. Se usa $B=0$ y un fondo
toral factorizable, sin torsión discreta adicional.
Convenciones de [CONVENTIONS.md](../docs/CONVENTIONS.md).

## Canales cargados en tipo IIA

**`heuristic` (modelo).** Se toma $T^6=A_2^3$ con acción supersimétrica
$g$ de vector $(1,1,-2)/6$. Se elige NS–NS en $g^2$ y RR en $g,g^3$.
Los tres sectores satisfacen $g g^2 g^3=1$ y tienen edades uno.
Para las tres inserciones las fracciones positivas por plano, en
sextos, forman las filas $(1,1,4),(2,2,2),(3,3,0)$.
Por tanto en cada plano la suma de las fracciones es uno.
Lean lo comprueba en `ages_and_cover_balance`.

**`literature` y `heuristic` (grado cero).** El tercer estado ocupa
la componente constante del toro fijo de $g^3$ que pasa por el origen.
El dato es un estado en ese toro fijo entero. Las tres inserciones al
origen forman un sector de tres puntos con isotropía $\mathbb Z_6$.
En cada plano la línea de obstrucción tiene grado grueso $-1$ y
$H^1=0$. El integral de Chen–Ruan sobre el sector es $1/6$ con la
normalización de la pila no rigidificada. Este valor es el
coeficiente del término de mapas constantes, antes de fijar la
normalización de los vértices físicos.
[Chen–Ruan](https://arxiv.org/abs/math/0004129) ·
[Fantechi–Göttsche, cocientes globales](https://arxiv.org/abs/math/0104207).

## Vértices físicos y espejo IIB

**`heuristic` (vértices).** En la convención $(c,a)$ de IIA,
la inserción NS tiene cargas $(1,-1)$ y pesos $(1/2,1/2)$.
El medio flujo con signos opuestos a izquierda y derecha transforma
los primarios de $g,g^3$ en RR de cargas internas $(-1/2,+1/2)$
y pesos $(3/8,3/8)$. Los campos internos tienen quiralidades
opuestas, de modo que la GSO IIA de quiralidad diez-dimensional
opuesta permite la misma quiralidad de Weyl a izquierda y derecha
en los espinores externos.
Los dos RR son intensidades de vector, con factor cinemático
$\langle13\rangle^2$. Las imágenes por lado son $-1,-1/2,-1/2$.
El levantamiento geométrico fija los medios flujos porque el giro
total del espinor interno es cero. Los primarios vienen de clases
invariantes del toro fijo o del punto fijo. En el canal interno, las
cargas por plano se anulan antes de sumar mapas clásicos.
[Medio flujo y correladores de vectores en Antoniadis et al.](https://arxiv.org/abs/hep-th/9307158).

**`formal` y `heuristic` (dualidad).** En la base hexagonal
$(1,\zeta)$, $\zeta=e^{\pi i/3}$,
$g$ actúa por $M=\left(\begin{smallmatrix}0&-1\\1&1\end{smallmatrix}\right)$
en los dos primeros planos, y por $-M=M^{-2}$ en el tercero.
La acción en $(w_1,w_2,n_1,n_2)$ es
$\operatorname{diag}(M,M^{-\mathsf T})$. La dualidad T en la primera
coordenada de cada plano intercambia $w_1,n_1$ y preserva el
emparejamiento de Narain. La matriz conjugada queda
$$
\begin{pmatrix}
1&0&0&-1\\0&1&1&0\\0&-1&0&0\\1&0&0&0
\end{pmatrix}
$$
en los dos primeros planos y su negativa en el tercero.
En los marcos quirales de Buscher esto actúa como $(R,R^{-1})$.
Las tres reflexiones de espín cambian IIA a IIB y
$Q_R\mapsto -Q_R$. Se transporta el levantamiento completo, incluidas
las fases de los estados retorcidos. El correlador conserva cargas,
niveles, rango y helicidades externas. En el espejo queda
$(c,c)$ con RR de cargas $(-1/2,-1/2)$, NS–NS de cargas $(1,1)$
y el mismo factor de helicidad. La aritmética discreta está en
`t_duality_pairing`, `conjugate_action` y `sphere_mirror_neutrality`.
[Hassan, dualidad T sobre espinores y campos RR](https://arxiv.org/abs/hep-th/9907152).

**`heuristic` (control geométrico).** En el orbifold simétrico, las
contribuciones $(h^{1,1},h^{2,1})$ son $(5,0)$ en el sector identidad,
$(3,0)$ en $g$, $(15,0)$ en $g^2$ y $(6,5)$ en $g^3$ para los grados
mostrados. Los dos últimos giros no listados tienen edad dos y
aportan a cohomología de grados superiores. Los giros $g,g^2$
tienen puntos aislados de edad uno, de modo que sus primarios aparecen
en $(1,1)$ y pasan al B-model tras la dualidad asimétrica.
[Lüst et al., §4.5.2](https://arxiv.org/abs/hep-th/0609014).

## Rango físico con mapas no constantes

**`heuristic` (sumas exactas en el fondo factorizado).** En cada
uno de los planos de orden seis, la correlación de tres giros tiene
un factor universal no nulo y una suma
$\Theta(\delta)=\sum_{\lambda\in\Lambda}e^{-t|\lambda+\delta|^2}$
con $t>0$. El sector $g$ está en el origen. Los fijos no triviales de
$g^2$ forman una órbita de longitud dos y los de $g^3$ una de longitud
tres. El giro actúa transitivamente sobre cada pareja de órbitas
porque los períodos son coprimos. Por eso el bloque fundamental
tiene dos etiquetas para cada pata, origen y no origen. Para
$f_2=(1+\zeta)/3$, $f_3=1/2$, las cuatro celdas corresponden a
$0$, $f_3$, $f_2$ y $f_2-f_3$, hasta signo o rotación.
[Casas–Gómez–Muñoz, ecs. (34)–(36)](https://arxiv.org/abs/hep-th/9110060).

**`formal` (determinante bajo la representación theta).** Descomponer
el retículo hexagonal en dos clases rectangulares da
$$\Theta(x+i\sqrt3 y)=P(x)Q(y)+P(x+1/2)Q(y+1/2),$$
con $P(x)=\sum_m e^{-t(m+x)^2}$ y
$Q(y)=\sum_n e^{-3t(n+y)^2}$. Las celdas anteriores están en
$(0,0)$, $(1/2,0)$, $(1/2,1/6)$ y $(0,1/6)$.
El determinante es
$$
(P(0)^2-P(1/2)^2)
\bigl[Q(0)Q(1/6)-Q(1/2)Q(1/3)\bigr]>0 .
$$
En efecto, Poisson y el producto Jacobi muestran que $P,Q$ son
positivas y estrictamente decrecientes en $[0,1/2]$. En la forma
de producto todos los factores que dependen de la posición
crecen con $\cos(2\pi x)$. Los teoremas `theta_determinant` y
`theta_block_rank` verifican la parte algebraica y la positividad
bajo esas desigualdades.

**`numerical` (verificación independiente).** `tests/test_mixed_order_type_ii.py`
compara las cuatro entradas y el determinante con la suma directa sobre
el retículo hexagonal. Usa 70 cifras de trabajo, corte simétrico de
18 por dirección y tolerancia absoluta $10^{-54}$.

**`heuristic` (rango del tensor).** En los dos primeros planos,
la órbita diagonal da cinco filas de $g^2$ y seis columnas de $g^3$.
La matriz de cinco por seis repite perfiles del producto de los
dos bloques de rango dos. Los factores de normalización de cada
órbita son no nulos, de modo que el rango es cuatro. En el tercer
plano, $g$ y $g^2$ tienen giros inversos y deben compartir
uno de los tres fijos. El primario constante de $g^3$ en ese plano
no aporta selección adicional. Quedan tres bloques de rango cuatro.
Así el aplanamiento en NS tiene rango **12** a todas las áreas
finitas positivas en el fondo factorizado con $B=0$. Si se toman
solo mapas constantes, cada bloque baja a rango uno y el conjunto
tiene rango **3**.

## Comparación con el residuo del issue #5

**`formal` (grados).** El homomorfismo $k\mapsto3k$ lleva
$(2,1,3)$ a $(0,3,3)$. Esta regraduación conserva la paridad y
deja activa la selección del $k$ original. Los dos espacios RR
se reúnen en $V_g\oplus V_{g^3}$. Con NS en $g^2$, se anulan
los bloques $V_g\otimes V_g$ y $V_{g^3}\otimes V_{g^3}$ y queda el
bloque cruzado simétrico. Bajo el cálculo físico anterior, el
aplanamiento en NS conserva rango 12 frente al rango 10 del residuo
cúbico ya verificado.
Gauging de la simetría cuántica daría un nuevo orbifold, con
un espectro distinto de este simple cambio de etiquetas.
[Amplitud original](rr-cubic-amplitude.md).

**`formal` (obstrucción a extraer cinco sabores).** En el bloque
regraduado, todo el acoplamiento es cruzado entre $V_g$ y $V_{g^3}$.
El primer espacio tiene dimensión tres. Cualquier subespacio de cinco
sabores RR en la suma tiene un núcleo de dimensión al menos dos al
proyectarlo en $V_g$. El autoacoplamiento se anula en ese núcleo entero,
aun si también se proyectan los NS. En el residuo del issue #5, cada
producto de dos sabores distintos acopla a un NS independiente. Por
ello un autoacoplamiento solo se anula en la unión de los cinco ejes de
sabores y ningún plano lineal está contenido en esa unión. El argumento
alcanza subespacios que mezclan los dos sectores RR después de la
regraduación. El paso algebraico está en `no_square_zero_plane`.

## Alcance dimensional del canal tipo II

**`heuristic` (selección física).** Para cuatro dimensiones el
ejemplo anterior da la interacción de los tres giros geométricos
de órdenes seis, tres y dos. Si se conservan supersimetría y
fidelidad del giro en un fondo toroidal factorizable con $D=5$ o
$D=6$, los dos planos activos tienen fracciones $(a,1-a)$ en cada
sector del triple. En 5D puede quedar un círculo espectador. Cada
RR de masa cero en esos sectores tiene cargas activas
$(a-1/2,1/2-a)$ por lado. El NS de masa cero, con la GSO vectorial,
tiene $(a,1-a)$ o $(a-1,-a)$. Sus sumas activas son cero en R y
$\pm1$ en NS. Las imágenes canónicas suman $-2$ a cada lado y la
identidad de Ward de la corriente activa exige suma de cargas
cero. La violación se da antes de sumar mapas clásicos.

El peso del RR activo es $1/4$. Los seis fermiones reales
invariantes de la descripción covariante aportan $3/8$ y agotan el
peso de materia R $5/8$. El bosón del círculo espectador tiene
momento y enrollamiento cero para estos estados. En la descripción
topológica la misma selección se reconoce por las tres edades uno
sobre dimensión compleja activa dos. Por encima de 6D queda a lo
sumo un plano geométrico y su giro no trivial no conserva un
espinor. Así, **cuatro es el máximo bajo este criterio de amplitud**
para la clase geométrica factorizable y sus espejos exactos.
La condición de exigir la interacción sigue siendo una hipótesis
del criterio.
[Dixon et al., álgebras superconformes y holonomía](https://doi.org/10.1016/0550-3213(87)90676-6) ·
[Nahm–Wendland, CFT de K3](https://arxiv.org/abs/hep-th/9912067).
