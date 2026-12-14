# Tres bloques en el canal toroidal de tipo II de órdenes mixtos

Convenciones del repositorio. Se estudia el canal $T_2$ NS–NS y
$T_1,T_3$ RR de [tipo IIA y su espejo IIB](mixed-order-type-ii.md).
Se mantienen el giro geométrico supersimétrico $g=(\zeta,\zeta,-\zeta)$,
$\zeta=e^{\pi i/3}$, los vacíos torcidos descritos allí y un campo B
plano ($H_{\rm NS}=0$).

**`heuristic` (resultado físico).** El rango completo en NS es siempre
múltiplo de tres. En particular, el rango diez del residuo del
[issue #5](https://github.com/Eianex/4d-strings/issues/5) queda excluido
para este canal en toda la familia geométrica y en sus duales exactos.
**`formal` (álgebra lineal).** `rank_multiple_of_three` y `rank_ne_ten`
en Lean prueban la implicación a partir de tres bloques de igual rango.

| Retículo y clase de campo B | Rango genérico | Dimensiones de $T_1,T_2,T_3$ |
|---|---:|---|
| Producto, clase discreta trivial | 15 | 3, 15, 6 |
| Producto, clase discreta no trivial | 6 | 3, 15, 2 |
| Retículo pegado | 6 | 3, 15, 2 |

El rango 12 del modelo factorizado con $B=0$ es una subfamilia de la
primera fila. El rango genérico se entiende en un abierto denso de
cada familia continua indicada, con el levantamiento geométrico y
la elección supersimétrica de espín.

## El grupo de traslaciones obliga a tres bloques

**`heuristic` (selección espacial).** Sea $T=V/\Lambda$, con
$V=U\oplus W$ para los planos de orden seis (dos) y orden tres (uno).
Sean $P_6,P_3$ las proyecciones en esos sumandos y
$E'=W/P_3\Lambda$. La proyección $T\to E'$ induce un isomorfismo
$T^g\to E'^g$. En efecto, ambos fijos tienen orden tres por el
determinante de $1-g$, y el núcleo sería un fijo en
$U/(\Lambda\cap U)$, donde dicho determinante es uno.
Además $T^g$ está contenido en el subtorus $W/(\Lambda\cap W)$,
cuyo grupo de fijos ya tiene orden tres.

El estado $T_3$ tiene enrollamiento nulo y $g^3$ actúa como identidad
en $W$. En $E'$, los giros de $T_1,T_2$ son inversos. Para centros
$x,y\in E'^g=E'^{g^2}$, el producto en el grupo espacial lleva
traslación $(1-g)(x-y)$ módulo $(1-g)P_3\Lambda$. Solo se permite
$x=y$. Por consiguiente, cada fila NS de $T_2$ acopla a una sola de
las tres fibras de $T_1$, con columnas $T_3$ dentro de cada fibra.
Las traslaciones por $T^g$ permutan las tres fibras transitivamente
y preservan el canal $T_3$. Toda realización invertible de esas
traslaciones da bloques de igual rango, incluso si al cambiar de
fibra los vértices ganan fases.
[Casas–Gómez–Muñoz, ecs. (17)–(20)](https://arxiv.org/abs/hep-th/9110060).

## Retículos y campos B compatibles

**`heuristic` (derivación reticular) y `literature` (clasificación).**
Los proyectores son
$$2P_6=g^{-1}\Phi_3(g),\qquad 2P_3=-g^{-1}\Phi_6(g).$$
Si $\Lambda_6=\Lambda\cap U$, $\Lambda_3=\Lambda\cap W$, el
cociente de pegado se inyecta en $\tfrac12\Lambda_3/\Lambda_3$.
Este es un módulo irreducible de dimensión dos sobre $\mathbb F_2$,
pues $\Phi_3$ es irreducible módulo dos. El índice es uno o cuatro.
Con $\mathcal O=\mathbb Z[\zeta]$ y $\mathcal O/2=\mathbb F_4$,
los retículos invariantes $\Lambda_6,\Lambda_3$ son módulos libres de
rangos dos y uno sobre el anillo principal $\mathcal O$. Si el índice
es cuatro, la proyección del pegado a $\Lambda_6/2$ es una recta
de $\mathbb F_4^2$. Las unidades y las transvecciones de
$GL_2(\mathcal O)$ levantan los cambios de base módulo dos. Podemos
tomar $\Lambda=\mathcal O^3+\{(x,0,x)/2:x\in\mathcal O\}$.
[Fischer et al., tabla 5.2 y apéndice C](https://arxiv.org/abs/1209.3906).

**`heuristic` (equivarianza).** Para el espacio asférico $T$, un
campo B plano equivarante se representa en $H^2(S,U(1))$, donde
$S=\Lambda\rtimes C_6$. La restricción a los campos B invariantes en
$\Lambda$ es un isomorfismo. Es inyectiva por las dos piezas de
grado dos de la filtración de Lyndon–Hochschild–Serre que pueden
contribuir al núcleo. Son $H^2(C_6,U(1))=0$ y
$H^1(C_6,\operatorname{Hom}(\Lambda,U(1)))=0$. Elevar a la sexta
potencia en $U(1)$ y aplicar $1-g$ en el toro de caracteres son
sobreyectivos. Para la sobreyectividad de la restricción, se toma
la extensión central de $\Lambda$ que representa el campo B
invariante y un automorfismo $\alpha$ sobre ella que levanta a $g$
y fija al centro. Si $x$ levanta una traslación, entonces
$P=x\alpha(x)\cdots\alpha^5(x)$ es central porque
$1+g+\cdots+g^5=0$ sobre $\Lambda$. La igualdad
$\alpha(P)=x^{-1}P\alpha^6(x)=P$ implica $\alpha^6(x)=x$.
El producto semidirecto con este levantamiento da la extensión
requerida de $S$.

Para $f\in T^g$ la traslación induce
$(\lambda,g^k)\mapsto(\lambda+(1-g^k)f,g^k)$
en $S$. La restricción de este automorfismo a $\Lambda$ es la
identidad. Por la inyectividad anterior, preserva cada clase de
gerbe plana, incluso cuando $B$ solo es invariante módulo formas
integrales. La traslación se levanta por tanto a un isomorfismo del
modelo con ese campo B, suficiente para comparar rangos.
[Sharpe, campos B equivariantes](https://arxiv.org/abs/hep-th/0302152).

**`numerical` (aritmética exacta).** La forma normal de Smith de
$\bigwedge^2 g-1$ da coinvariantes $\mathbb Z^5\oplus(\mathbb Z/2)^4$
en el producto y $\mathbb Z^5$ en el retículo pegado. El campo B
es un carácter de estos coinvariantes, con un toro continuo de
dimensión cinco y 16 componentes en el producto. En el pegado
solo hay una componente. El cálculo entero reproducible está en
`tests/test_narain_cubic_blocks.py`.

**`heuristic` (proyección sobre vacíos).** En el producto, cualquier
clase discreta no trivial es un carácter alternante mixto de
orden dos entre $\Lambda_6$ y $\Lambda_3$. Equivale a una aplicación
$\mathbb F_4$-lineal no nula de $\Lambda_6/2$ en el dual de
$\Lambda_3/2$, al identificar la segunda representación con su
dual mediante la traza de $\mathbb F_4$. Para un constructor
$(\ell,g^3)$ y un enrollamiento $w$ en la dirección fija,
la holonomía transgredida es $B_{\rm mix}(\ell,w)\in\{1,-1\}$.
Se obtiene del conmutador de los levantamientos en la extensión.
El levantamiento $\alpha^3$ actúa como identidad sobre la extensión
de $\Lambda_3$: se usa una forma continua invariante en $W$ y
cualquier cambio por un carácter desaparece al aplicar
$1+g+g^2=0$ en $W$. La sección constante existe justo cuando la
holonomía es trivial para todo $w$. El núcleo de la aplicación
tiene cuatro elementos de $\Lambda_6/2$, en una órbita fija y una
órbita de longitud tres. Los estabilizadores cíclicos no aportan
otra fase a esas líneas, pues sus levantamientos conmutan dentro
del subgrupo generado por el constructor local. En $T_1,T_2$ los
fijos son aislados y sus estabilizadores también son cíclicos,
con cantidades de órbitas 3 y $3+(27-3)/2=15$.

En la clase pegada con campo B continuo, $T_3$ parte de
$\Lambda_6/(2P_6\Lambda)$, de orden cuatro. El giro tiene también una
órbita fija y una de longitud tres. La forma real invariante
separa $U$ de $W$, así que no introduce holonomía mixta. El recuento 2 concuerda con la
clasificación geométrica. En el producto con clase discreta trivial
hay 16 componentes, con órbitas $1+5\cdot3$, que dan 6 estados.
`tests/test_narain_cubic_blocks.py` verifica el recuento de
componentes y los núcleos de las quince holonomías no triviales.

## Rangos genéricos

**`heuristic` (producto conectado).** En $U$, el potencial continuo
se representa por $H=G-iB$ para la forma hermítica usada en la
theta, con $G>0$. Para cada centro de $E'$, las cinco filas y seis
columnas están dadas por las órbitas de los centros en $U$ bajo
la rotación diagonal. Las dos órbitas de longitud dos y tres
pueden elegirse simultáneamente mediante potencias de $g$,
por coprimalidad. Así cada entrada es, salvo los factores de
norma de las órbitas, la suma
$$\Theta_H(x-y)=\sum_{\lambda\in\mathcal O^2}
 e^{-(\lambda+x-y)^\dagger H(\lambda+x-y)}.$$
Póngase $a=(1+\zeta)/3$, $b=1/2$, $d=a-b$. Use las filas
$(0,0),(a,0),(0,a),(a,a),(a,-a)$ y las columnas
$(0,0),(b,0),(0,b),(b,b),(b,\zeta b)$.
En $G=tI$ el menor de orden cuatro inicial es el producto tensorial de
dos bloques invertibles. La última fila y columna repiten a la
cuarta. Para $G=tI+\epsilon\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)$,
la derivada en $\epsilon=0$ de la diferencia cruzada de las
últimas dos filas y columnas es $-6|m_t(d)|^2$, donde
$$m_t(d)=\sum_{\lambda\in\mathcal O}(\lambda+d)e^{-t|\lambda+d|^2}.$$
En efecto, la derivada de la acción produce un producto de
momentos en los dos planos. Los desplazamientos de la última
coordenada, por filas y columnas, son congruentes a
$(d,\zeta^4d)$ y $(-d,-\zeta^4d)$ respectivamente, y
$m_t(\zeta^4d)=\zeta^4m_t(d)$. La norma cuadrada mínima de
$\lambda+d$ se alcanza solo en $\lambda=0$ y es $1/12$, seguida
por $7/12$. Así $m_t(d)\ne0$ para $t$ grande. El menor de orden
cinco tiene derivada no nula y el rango por bloque alcanza cinco.
La convergencia gaussiana local uniforme hace analíticos los
menores. El mayor rango se alcanza en un abierto denso de la
familia continua.

**`heuristic` (producto con fase discreta y retículo pegado).**
Con fase discreta se puede elegir la base para que solo sobrevivan
los centros $T_3$ con primera coordenada nula. En la fibra del
origen de $E'$, los mapas de la cubierta tienen coordenada
constante en $W$. La clase mixta restringe a cero en el grupo
$\Lambda_6\rtimes C_6$ por la misma inyectividad de restricción.
Con métrica diagonal y campo B continuo nulo, las dos columnas
en la segunda coordenada recuperan el bloque de determinante
positivo del cálculo factorizado, multiplicado por una theta
positiva del primer plano. En el caso pegado la intersección de
cada componente $T_3$ con la fibra proyectada contiene las cuatro
posiciones de 2-torsión en la primera coordenada. Su suma da un
factor theta positivo común, y persiste el mismo bloque no singular
de la segunda. Así el rango máximo es dos por bloque en ambos
casos y es genérico por analiticidad.

**`numerical` (test del menor mixto).** Con $t=12$, corte de
coeficientes $|m_i|,|n_i|\le4$, y aritmética de doble precisión
para las theta, el menor de orden cuatro es $0.0176008546$.
La diferencia derivada es $-0.0663341062$ y coincide con
$-6|m_t(d)|^2$ a tolerancia absoluta $10^{-12}$. El menor de orden
cinco con $\epsilon=0.1$ vale $-0.000116764443$.

## Alcance de las dualidades y del rango

**`heuristic` (levantamientos).** Dos levantamientos reticulares que
preservan el mismo OPE y tienen idéntica acción lineal sobre la red de
Narain difieren por un carácter. Como el giro carece de autovalor uno
en dicha red, $1-g$ es sobreyectivo en su toro de caracteres. El
cociente puede escribirse como un coborde de un carácter, y los
levantamientos son conjugados por el operador de ese carácter.
Una dualidad exacta transporta tanto los vértices como la simetría
que equipara los bloques. Una acción asimétrica con otra parte lineal
o una proyección adicional requieren una comparación nueva.
[Tan, levantamientos de acciones de Narain](https://arxiv.org/abs/1508.04807).
