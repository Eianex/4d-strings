# Diez acoplamientos bajo deformaciones del potencial cúbico

**Estado.** `literature` para el producto de sectores, la transformación del
residuo y la dualidad local. `symbolic` para el menor hessiano, su contracción
y la comprobación exacta de un ejemplo. `formal` para el criterio de
suavidad y la ausencia de cuadrados en la familia explícita, en los términos
precisos que se indican. Autor `gpt-6.2-high`, tarea #66, 2026-12-11.

## El residuo vive en las cinco direcciones fijas

Sean $u=(u_1,\ldots,u_5)$ las coordenadas fijas y $v=(v_1,\ldots,v_4)$
las coordenadas que cambian de signo bajo la involución $\sigma$. Toda
cúbica homogénea invariante tiene forma

$$W(u,v)=F(u)+v^{\mathsf T} M(u)v,$$

con $M$ simétrica y lineal en $u$. Suponemos que $W$ tiene un punto crítico
aislado en el origen. Entonces $F$ también lo tiene, porque cualquier
punto crítico de $F$ se levanta a un punto crítico $(u,0)$ de $W$.
Tomamos el orbifold por $\sigma$ y por la fase común $J=e^{2\pi i/3}$,
con el mismo levantamiento que en el [cálculo de Fermat](cubic-orbifold-couplings.md).
En el sector $\sigma$ el generador $\theta$ transforma bajo $J$
por $J^{-4}$. Los campos $a(u)\theta$ de grado polinómico uno están
proyectados y conservan carga $(1,1)$. En el sector identidad, los
polinomios invariantes de grado tres también tienen carga $(1,1)$.

**Producto y traza.** El teorema 3.4 de Shklyarov, con las ecuaciones
(3.6)–(3.11), da el producto para grupos diagonales y potenciales con
puntos críticos aislados. En las coordenadas $(u,v)$ el grupo es
diagonal, incluso para $M$ con entradas cruzadas. Para dos copias de
$\theta$ la fórmula da $\det M$ hasta una constante no nula de
normalización. En efecto, solo las cuatro direcciones móviles
contribuyen a la contracción exterior. Si $x_i,y_i$ son los generadores
exteriores de las dos copias, el término de (3.6) antes de elevar a la
cuarta potencia es

$$\Omega=\sum_i M_{ii}x_i y_i+\sum_{j<i}M_{ij}(2x_i y_j+x_j x_i+y_j y_i).$$

Las diferencias divididas diagonales de $v_i^2$ dan $M_{ii}$ y las
cruzadas de $v_i v_j$ dan $2M_{ij}$. El factor $1/(1-(-1))$
de (3.8) da las dos contribuciones $M_{ij}$. Con $w_i=x_i-y_i$
queda

$$\Omega=\sum_{i,j}M_{ij}w_i y_j+\sum_{j<i}M_{ij}w_j w_i.$$

Un monomio que contenga las cuatro $y_i$ debe tomar cuatro factores
mixtos. Su coeficiente en $\Omega^4/4!$ es $\det M$ en el orden de
las cuatro $w$ seguidas de las cuatro $y$. El cambio exterior tiene
determinante uno. La prueba simbólica verifica la identidad para
las diez entradas independientes de $M$. [Shklyarov, arXiv:1708.06030](https://arxiv.org/abs/1708.06030).

El residuo con denominadores $(\partial_u W,\partial_v W)$ se puede
comparar con el de $(\partial_u F,v)$. Los primeros se obtienen de
los segundos por una matriz triangular por bloques con diagonal
$(I,2M)$. La ley de transformación de Grothendieck da

$$\operatorname{Res}_{W}(\det(2M)\, f)=\operatorname{Res}_{F}(f|_{v=0}).$$

La integración residual en las cuatro variables $v$ del segundo
sistema evalúa en cero. En consecuencia el tensor de esfera es

$$C(a\theta,b\theta,c)=\kappa\,\operatorname{Res}_{F}(ab\,c|_{v=0}),\qquad \kappa\ne0.$$

La constante depende de la normalización de la traza y de $\theta$.
Esta identidad muestra por qué la matriz móvil desaparece del
resultado, incluso cuando $M(0)$ es singular. Se usa la ley de
transformación para dos sistemas con cero aislado. [Griffiths y Harris,
§1(a), ec. (1.4)](https://publications.ias.edu/sites/default/files/residues.pdf).

## El rango se conserva y los cuadrados pueden desaparecer del núcleo

**Deducción algebraica a partir de dualidad local (`literature`).**
Sea $A=\mathbb C[u]/(\partial F)$. Las cinco derivadas forman una
sucesión regular de cuadráticas, así que el polinomio de Hilbert es
$(1+t)^5$. En particular, los grados dos y tres tienen ambos dimensión
diez. La multiplicación $\operatorname{Sym}^2 A_1\to A_2$ es
sobreyectiva, y el residuo empareja perfectamente $A_2$ con $A_3$.
Cada clase de $A_3$ se levanta a un polinomio cúbico en $u$ y ese
representante ya es invariante. Por tanto el aplanamiento de $C$
tiene rango diez en **toda** la familia suave. Su núcleo es el
espacio de cinco primeras derivadas de $F$. [Dualidad local para el
residuo](https://arxiv.org/abs/2011.09092).

**Criterio algebraico.** Una recta de sabores $a\theta$ tiene acoplamiento
cero con cada campo identidad al tomarla dos veces si $a^2$ pertenece
al núcleo. Esto ocurre exactamente cuando $a^2=D_pF$ para algún
vector $p$. Si $a(p)=0$, la derivada a lo largo de $p$ implica que
en coordenadas $u=sp+t$ la cúbica es $s a(t)^2+F_0(t)$, con $t$
en un complemento de $p$. Todas las derivadas se anularían en $p$,
en contradicción con la suavidad. Si $a(p)\ne0$, usamos el complemento
$\ker a$. Integrar la derivada da una suma de una cúbica pura en $s$
y una cúbica en las otras cuatro coordenadas. El recíproco se obtiene
derivando la cúbica pura. Además, para dos rectas distintas con
$a_i^2=D_{p_i}F$, la igualdad de las segundas derivadas impone
$a_i(p_j)=0$ para $i\ne j$. Las rectas son linealmente independientes
y cada una escinde un sumando cúbico. En Fermat aparecen cinco.

## Deformación explícita que elimina todas las rectas de autoacoplamiento nulo

**`formal` para las ecuaciones y la estimación de norma.** Tomamos
índices módulo cinco y

$$W_t=2\sum_{i=1}^{5}u_i^3+t\sum_{i=1}^{5}u_i^2u_{i+1}+\sum_{i=1}^{4}u_i v_i^2.$$

Al poner $t=0$, cada bloque $2u_i^3+u_i v_i^2$ vuelve a una suma
de dos cubos por un cambio lineal que intercambia las coordenadas
originales bajo $v_i\mapsto-v_i$. Para $|t|<2$, todas las derivadas
de $W_t$ solo se anulan en cero. En un punto crítico con algún
$u_i\ne0$ tomamos $i$ de módulo máximo. Entonces $v_i=0$ si
existe, por la ecuación $2u_i v_i=0$. En la derivada respecto a
$u_i$, el término $6u_i^2$ supera en módulo al término
$t(2u_i u_{i+1}+u_{i-1}^2)$. Si todos los $u$ son cero, las cuatro
derivadas de $u_1,\ldots,u_4$ fuerzan $v_i^2=0$.

Para un cuadrado $a^2=(\sum_i a_i u_i)^2=D_pF_t$, las ecuaciones
por coeficientes son

$$6p_i+tp_{i+1}=a_i^2,\qquad tp_i=a_i a_{i+1},\qquad a_{i-1}a_{i+1}=0.$$

Si $t\ne0$ y $p_i\ne0$, entonces $a_{i+1}\ne0$, por lo que
$a_{i-1}=0$ y $p_{i-1}=0$. La ecuación diagonal en $i-1$ exigiría
$tp_i=0$. Por tanto todo $p_i$ y todo $a_i$ se anulan. Así cualquier
$t$ con $0<|t|<2$ conserva rango diez y carece incluso de una recta
de autoacoplamiento idénticamente nulo. La ausencia de cuadrados
es también una condición abierta de Zariski en las cúbicas fijas
suaves, por proyección de la incidencia con la variedad proyectiva
de cuadrados. El ejemplo prueba que es genérica.

Lean verifica la implicación de las ecuaciones de coeficientes y la estimación en
`loop_cubic_square_obstruction` y `loop_cubic_max_derivative`.
La prueba con SymPy verifica el emparejamiento $10\times10$ en
$t=1/16$ y el producto exterior general. El rango permite seguir
comparando el tensor protegido con amplitudes de cuerdas. La
interpretación física fuera del punto geométrico del espejo queda
como pregunta abierta. [Lean](../lean/FourDStrings/CubicDeformation.lean)
· [Prueba simbólica](../tests/test_cubic_deformation.py).
