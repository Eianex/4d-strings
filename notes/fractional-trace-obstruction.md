# Crecimiento de la traza de los modos fraccionarios de orden seis

Estado: `formal` para la inversión de las contracciones de dos modos, el término máximo
de la mezcla de palabras y los índices de la familia de prueba. `heuristic` para la
obstrucción física, bajo las hipótesis de traza y emparejamiento declaradas abajo.
Convenciones de [CONVENTIONS.md](../docs/CONVENTIONS.md). Usamos `ζ` para la fase de
intercambio y reservamos $q=e^{2\pi i\tau}$ para la variable modular.

## Hipótesis

Consideramos una sola familia de creadores $C_i$, con $i\ge 0$, que eleva el peso
en $r_i=i+\delta$, con $0<\delta\le 1$ y $6\delta\in\mathbb Z$. Sus aniquiladores
normalizados satisfacen
$$D_i C_j = \zeta C_j D_i+\delta_{ij},\qquad D_i|0\rangle=0.$$
El vacío es distinto de cero. Cada creador tiene una carga fija para la fase de
orden seis. Esta es la hipótesis de osciladores de la pareja de pesos $1/6,5/6$
de Rausch de Traubenberg y Simon, con modación regular y contracción no nula en
cada modo. Basta que haya una familia con $\zeta^2\ne1$. En particular es compatible
con que la familia de peso $1/2$ sea fermiónica.
[arXiv:hep-th/9606188v2, §§4.1 y 5.2](https://arxiv.org/abs/hep-th/9606188v2).

Para la aplicación al toro pedimos una traza térmica ordinaria de espectro acotado
inferiormente y convergente a alguna temperatura finita. Su transformación $S$ debe
ser una combinación finita, con coeficientes constantes, de las trazas por holonomía
y estructura de espín. Enunciamos por separado qué estados deben estar presentes
en la traza izquierda-derecha.

## El cociente mínimo conserva todos los pares ordenados

**Derivación algebraica.** En el espacio libre de palabras, $D_i$ borra cada
aparición de $i$ con un factor $\zeta^j$ si ocupa la posición $j$ contando desde
cero. Definimos $\mathcal S(w)$ como el vector de **todas** las contracciones
completas de $w$. El coeficiente de $u_1\cdots u_n$ es el coeficiente del vacío
al aplicar $D_{u_1}$ primero y $D_{u_n}$ al final. Para un producto de palabras
$vw$, las supresiones de $v$ y $w$ se intercalan. Cada letra de $w$ suprimida antes
que una letra de $v$ da un factor $\zeta$. Así,
$$\mathcal S(vw)=\mathcal S(v)\mathbin{\shuffle_\zeta}\mathcal S(w),$$
donde $\shuffle_\zeta$ suma las intercalaciones con el peso de sus cruces.
Aplicar $D_i$ equivale a conservar los términos de $\mathcal S(w)$ que empiezan
por $i$ y borrar esa primera letra. En consecuencia $\ker\mathcal S$ se conserva
al crear y al aniquilar. Cualquier relación homogénea compatible con el vacío debe
pertenecer a ese núcleo, porque toda contracción completa produce un múltiplo del
mismo vacío. La conclusión también vale para un espectro de energía positiva si
se toma cada vez el coeficiente a energía del vacío. El cociente por ese núcleo
es la realización de mezcla cuántica del álgebra de Nichols para la matriz de
trenzado constante $\zeta$. [Rosso, DOI 10.1007/s002220050249](https://doi.org/10.1007/s002220050249).

**`formal` para el bloque de dos modos.** Si $i\ne j$, la matriz de
$\mathcal S$ sobre $ij,ji$ es
$$\begin{pmatrix}1&\zeta\\\zeta&1\end{pmatrix}.$$
Su determinante $1-\zeta^2$ permite elegir el operador
$$P_{ij}=\frac{C_i C_j-\zeta C_j C_i}{1-\zeta^2}$$
cuya imagen por $\mathcal S$ es la palabra $ij$. Un modo aislado admite la
potencia contigua nula de orden seis, pues en esa potencia la primera supresión
da el factor $1+\zeta+\cdots+\zeta^5=0$. Los pares con índices distintos
requieren la matriz completa de contracciones. Lean verifica la inyectividad
en `two_mode_injective`. [Prueba](../lean/FourDStrings/FractionalShuffle.lean).

## Hay demasiados estados neutros con espín conforme entero

**`formal` para el término máximo.** Tomamos cualquier subconjunto de pares $ij$
con $i<j$ y formamos el producto de sus $P_{ij}$ en orden lexicográfico descendente.
La palabra máxima entre las intercalaciones se obtiene al tomar el par
lexicográficamente mayor entero. Su primera letra es la mayor disponible entre
los comienzos de pares. Una vez elegida, su segunda letra excede todos los
comienzos restantes. Si varios pares tienen el mismo comienzo, la segunda letra
mayor decide cuál tomar. Se repite este paso hasta agotar los pares. Hay un solo
camino para la palabra máxima y tiene cero cruces, de modo que su coeficiente
es uno. Las concatenaciones máximas son distintas para subconjuntos distintos.
La triangularidad prueba independencia en el cociente mínimo y en cualquier
realización que conserve las contracciones. Lean verifica el paso combinatorio
en `greatest_pair_shuffle` y la recuperación de los pares en
`pairWord_injective`. [Pruebas](../lean/FourDStrings/FractionalShuffle.lean).

**`formal` para los índices.** Para cada $m>0$ escogemos $3m^2$ pares
$$i,\ m+3k+s,\qquad 0\le i,k<m,\quad s=0,1,2.$$
Los tres valores de $s$ dan un grupo por cada $(i,k)$. Incluimos o excluimos cada
grupo entero y reordenamos todos los pares elegidos. Esto produce $2^{m^2}$
estados independientes. Cada grupo tiene seis creadores, por lo que conserva
la carga módulo seis y la paridad. Su incremento de peso es entero porque
$6\delta\in\mathbb Z$. Cada par eleva el peso en a lo sumo $5m$ y cada
grupo en a lo sumo $15m$. Lean comprueba que los pares son distintos y que
satisfacen las cotas en `rectangle_injective` y `rectangle_pair_bounds`.
[Pruebas](../lean/FourDStrings/FractionalShuffle.lean).

## La traza ordinaria contradice S

**`heuristic` (aplicación a la hoja de mundo).** Para el emparejamiento se necesitan
una de estas dos inclusiones en el espectro ordinario:

- La familia actúa en un módulo izquierdo sobre el vacío del sector considerado,
  y el módulo aparece con un estado derecho fijo. Los incrementos enteros de
  los grupos preservan $L_0-\bar L_0$ módulo uno.
- El emparejamiento retiene al menos los pares de cada estado probado y su
  homólogo derecho de igual peso. Estos estados tienen $L_0-\bar L_0=0$ si se
  parte de pesos iguales. La fase conjugada de la derecha da la misma cota.

Para la traza sobre el círculo basta espín entero. La segunda inclusión cumple
también la igualdad exacta de niveles. En ambos casos
cada grupo incrementa $L_0+\bar L_0$ en a lo sumo $30m$. Con
$\beta=2\pi\operatorname{Im}\tau$ y $\beta_m=1/(30m)$, la contribución
del subconjunto de $r$ grupos es al menos $e^{-r}$ veces el factor térmico
del estado inicial. Si $E_0$ incluye el corrimiento de Casimir,
$$
Z(\beta_m)\ge e^{-\beta_m E_0}(1+e^{-1})^{m^2}.
$$
Por tanto el logaritmo crece al menos cuadráticamente con $1/\beta_m$.
La misma cuenta vale al comenzar con un estado de energía finita de una
carga admitida por una proyección por fase. Basta desplazar todos los índices
por un entero fijo lo suficientemente grande para que los $D_i$ correspondientes,
al bajar la energía, aniquilen dicho estado. El desplazamiento suma una constante
por grupo y conserva la cota cuadrática.

**`literature` para el argumento térmico.** En el eje imaginario, $S$ lleva
$\beta$ a $\beta'=4\pi^2/\beta$. Si una traza de destino tiene energía acotada
por $E_*$ y converge absolutamente a $\beta_0$, su valor absoluto para
$\beta'\ge\beta_0$ queda acotado por
$Z_{\rm abs}(\beta_0)e^{-(\beta'-\beta_0)E_*}$.
Una combinación finita de estas trazas da $\log Z(\beta)=O(1/\beta)$
como cota superior. La cota es incompatible con la familia de estados neutros.
[Cardy, DOI 10.1016/0550-3213(86)90552-3](https://doi.org/10.1016/0550-3213(86)90552-3).

La proyección ordinaria por la fase de orden seis conserva los estados que
parten del carácter admitido. Una supertraza GSO con signos puede cancelarlos,
pero tal cancelación no da la traza ordinaria requerida. La estimación se aplica
al espacio conforme de materia con los emparejamientos indicados. Una cohomología
BRST o un sistema con otras contracciones exige una construcción propia. Como
control, para $\zeta=-1$ el determinante de dos modos se anula y el álgebra
exterior tiene una sola elección por modo, de modo que la familia cuadrática
desaparece.
