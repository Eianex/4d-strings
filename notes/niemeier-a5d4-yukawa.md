# El ascenso de 1/6 participa en un Yukawa de la red N(A₅⁴D₄)

**Estado.** `numerical` exacto para momentos, fases, multiplicidades en la
descripción de fase y soporte del tensor. La comparación independiente con
las trazas modulares usa tolerancia $10^{-7}$. `formal` para el lema del
menor diagonal. `literature` para la equivalencia por corrientes y las
amplitudes de exponenciales. La inferencia de no nulidad se hace en esa
realización de los vértices. Tarea #122. Convenciones de
[la red pegada](leech-spacetime-plane.md).

En el [modelo del plano diagonal](niemeier-a5d4-z6ii.md#el-plano-diagonal-admite-el-ascenso-de-16),
el giro de orden seis admite dos osciladores de energía $1/6$ por cada
uno de seis vacíos. Seguimos los doce estados resultantes a una
descripción en la que el giro de los bosones se vuelve un desplazamiento
de momento en ambos lados. Los acoplamientos se calculan entre
exponenciales de momento. Cada uno de los doce estados tiene dos pares
de socios sin masa, uno de orden tres y el otro de orden dos.

## Transformar los dos lados de la cuerda

Los giros izquierdos viven en grupos generados por corrientes de raíz.
El desplazamiento $V$ ya se construyó con dos ciclos de seis en los
primeros $A_5$, dos ciclos de tres en los otros $A_5$ y las dos
reflexiones en $D_4$. Los bosones derechos forman un
$A_2\oplus D_4$ con una transformación de Weyl. El ciclo de
$A_2$ es una matriz de permutación en tres dimensiones, con
autovalores $1,e^{2\pi i/3},e^{-2\pi i/3}$.

Para $D_4$, representamos la acción de Weyl como una permutación
de cuatro planos complejos en la representación vectorial. Hay un
ciclo de longitud tres que conjuga una de sus coordenadas, y un
plano fijo que se conjuga. En los ejes reales del ciclo salen
$1,e^{\pm2\pi i/3}$ y en los ejes imaginarios salen
$-1,e^{\pm\pi i/3}$. El cuarto plano añade $1$ y $-1$.
Por tanto una fase derecha conjugada es
$$6U=(0,2,-2\ ;\ 0,3,2,1)$$
en las coordenadas cartesianas de $A_2$ y $D_4$.
La sexta potencia es trivial porque $6U$ pertenece a la red derecha.
El giro derecho original carece de subespacio fijo. Las diferencias
de fase entre dos levantamientos derechos se absorben mediante una
traslación de bosones derechos, resolviendo una ecuación lineal con
$1-\theta$ invertible, donde $\theta$ es el giro derecho. La
conjugación actúa sobre el lado bosónico y lleva consigo el
supercorriente. Deja los campos de espín de los fermiones intactos.
[Correspondencia de Weyl y desplazamientos, arXiv:hep-th/9705163, apéndice B](https://arxiv.org/abs/hep-th/9705163)
· [Orbifolds heteróticos de desplazamiento, arXiv:2012.02778, §5](https://arxiv.org/abs/2012.02778).

## Cerrar el nivel y recuperar el espectro por otra vía

Sea $k$ el exponente espacial de $g$. En la Cartan diagonal,
los momentos bosónicos son $(p_L,p_R)=(P_L,P_R)+k(V,U)$,
con $(P_L,P_R)$ en la red de Narain pegada $\Gamma$.
El momento $H$ de un fermión de Ramond es $r=q+k v$,
donde $v=(0,1,2,-3)/6$ y la primera componente es la
helicidad externa. Con el producto de Narain de firma
$(22,6)$, la fase temporal en vueltas es
$$
p_L\cdot V - p_R\cdot U - r\cdot v
-\frac{k}{2}(V^2-U^2-v^2).
$$
Los cuadrados de $V,U,v$ son $5/3,11/18,7/18$.
Por tanto seis veces su diferencia con signos es
$6(5/3-11/18-7/18)=4$, que es par. Esta fórmula
incluye el término de fase del vacío.

El código enumera los momentos izquierdos en capas
racionales mediante una factorización triangular exacta
y después impone el pegado de cada clase con la derecha.
Para cada helicidad $+1/2$ toma los momentos derechos
con $p_R^2+|r|^2=1$ y conserva los que tienen fase
temporal entera. La descripción reproduce por carga y
momento $H$ el resultado de las trazas modulares.

| Exponente espacial $k$ | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|
| Componentes sin masa con $p_L^2=2$ | 72 | 54 | 72 | 36 | 0 |

[Cálculo](../src/strings4d/niemeier_a5d4_cubic.py)
· [Comparación independiente](../tests/test_niemeier_a5d4_cubic.py).

## El modo marcado y la esfera

Para una de las copias con ciclo de seis, un oscilador
original de Cartan es una combinación de corrientes
diagonales ponderada por raíces sextas de la unidad.
El cambio de base por la matriz de Fourier la convierte
en una suma de corrientes de raíz que enlazan dos
autofases consecutivas. Sea $p$ un momento de uno de
los seis vacíos con $p^2=5/3$. Sumar una raíz $\alpha$
de norma dos resta o añade peso
$$\frac{(p+\alpha)^2-p^2}{2}=1+p\cdot\alpha.$$
En cada copia hay una sola corriente de esta suma con
$p\cdot\alpha=-5/6$. Une la coordenada mínima con la
máxima. La diferencia de peso es $1/6$, de modo que
$p+\alpha$ alcanza norma cuadrada dos. Esto identifica
dos estados marcados por vacío, en total doce.

Las tres patas $k=1,2,3$ del Yukawa tienen cargas
escalares $H$ $(1/6,1/3,1/2)$, $(1/3,2/3,0)$ y
$(1/2,0,1/2)$. Al tomar dos fermiones, se resta medio
en cada componente de cada uno de los dos. La suma
resultante es cero. En los dos lados bosónicos hacen
falta además sendas sumas de momento cero. Por ejemplo,
un triple marcado tiene momentos derechos en sextos
$$
(0,2,-2\ ;0,3,2,1),\quad
(0,-2,2\ ;0,0,-2,2),\quad
(0,0,0\ ;0,-3,0,-3).
$$
La suma es cero coordenada a coordenada. En esta base
la proyección actúa diagonalmente, por lo que un vértice
que sobrevive conserva sus dos momentos definidos.
El cálculo se puede hacer para cada triple de
exponenciales sin promediar fases de estados distintos.

En el marco de fase, la esfera se reduce al correlador
de exponenciales bosónicos y los campos de espín de
conservación de carga. El factor de momentos
conservados es no nulo, con un cociclo de módulo uno.
La cuenta da 108 entradas para órdenes $6,3,2$.
Cada una de las 72 filas de la pata primitiva tiene
al menos un socio, y cada columna de dos socios
tiene como máximo una fila porque fija el momento
izquierdo que falta. El tensor tiene rango 72 para este
aplanamiento. Al restringir la primera pata a los
doce ascensos, quedan 24 entradas y rango 12.
Aquí se aplana la pata de orden seis frente al
producto de las otras dos patas.

[Equivalencia con retículos covariantes y amplitudes, DOI 10.1016/0550-3213(88)90212-X](https://doi.org/10.1016/0550-3213(88)90212-X)
· [Menor diagonal comprobado en Lean](../lean/FourDStrings/AsymmetricA2Cubic.lean).

## Control en el ejemplo quiral

En el plano en $D_4$ aplicamos el mismo procedimiento
a los dos candidatos a masa de pares vectoriales
de [la nota del vacío](niemeier-a5d4-vacuum.md).
Los dos cúbicos de órdenes $1,3,3$ conservan ambos
momentos y la carga $H$. En la base de pesos hay
tres entradas por cúbico y las seis patas sin giro
son distintas, como también las seis patas de $g^4$.
Se pueden levantar los dos pares del segundo color
cuando los valores de vacío de $g^2$ son no nulos.
La construcción con ascenso primitivo de 1/6 y el
vacío con materia quiral de color usan planos
distintos de la red.
[Prueba](../tests/test_niemeier_a5d4_cubic.py).
