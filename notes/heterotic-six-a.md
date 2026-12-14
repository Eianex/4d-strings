# Forma 6A en un orbifold heterótico supersimétrico

Estado: `formal` para la forma espectral, la aritmética de niveles,
los momentos y las fases indicadas. La interpretación física se apoya en
la construcción orbifold heterótica estándar. Convenciones de
[CONVENTIONS.md](../docs/CONVENTIONS.md).

## Construcción 4D

**`literature`.** Un giro geométrico $v$ en tres planos complejos y un
desplazamiento de gauge $V=(V_1,V_2)$ definen un orbifold heterótico cíclico
sin líneas de Wilson cuando satisfacen la cuantización de los desplazamientos
y la condición de un lazo $N(V^2-v^2)\in2\mathbb Z$. Un giro en $SU(3)$
conserva un supercargo 4D en el levantamiento supersimétrico correspondiente.
[Dixon–Harvey–Vafa–Witten, *Strings on orbifolds II*](https://doi.org/10.1016/0550-3213(86)90287-7) ·
[Vafa, condición modular](https://doi.org/10.1016/0550-3213(86)90379-2).

**`heuristic` (construcción).** En $T^6$ se toman tres retículos $A_2$,
con rotaciones de órdenes $6,6,3$. Se elige el giro y los desplazamientos
$$
\begin{aligned}
6v&=(0,1,1,-2),\\
6V_1&=(3,3,0,0,2,-2,0,0),\\
6V_2&=(2,-2,0,2,-2,0,0,0).
\end{aligned}
$$
El primer cero de $6v$ corresponde a la polarización externa en cono de luz.
El modelo es de tipo $\mathbb Z_6$-I. En cada $A_2$ la rotación de $60^\circ$
es un automorfismo y el tercer plano usa su potencia inversa de orden tres.
La acción preserva la supercorriente derecha y un espinor invariante.
El fondo conserva supersimetría y carece de taquiones perturbativos.

Para ver la forma del giro en los osciladores de izquierda, se usa en cada
$E_8$ el subgrupo de tipo $D_8$. En un sistema de ocho planos de $SO(16)$,
conjugar cuatro planos complejos da cuatro signos negativos sobre su Cartan.
Hay cuatro autovalores reales $-1$ en la representación vectorial, equivalentes
a dos rotaciones de ángulo $\pi$. Un ciclo de tres permuta tres de los otros
planos de $SO(16)$ y se diagonaliza con ángulos $0,\pm2\pi/3$. Así se obtiene
$V_1$. Dos ciclos positivos de tres en el segundo factor dan $V_2$. La
elección de levantamiento corresponde a las dos medias unidades con el mismo
signo en $V_1$.

**`formal`.** $6V_1,6V_2$ pertenecen a la componente entera de suma par de
$E_8$. Las normas verifican $V^2=7/6$, $v^2=1/6$ y
$6(V^2-v^2)=6$. Los exponentes de los autovalores izquierdos en unidades de
$2\pi/6$ son
$$
 (0,0)_{\rm ext},\quad (1,5,1,5,2,4)_{\rm geom},\quad
 (3,3,3,3,0,2,4,0)_{D_8},\quad (0,2,4,0,2,4,0,0)_{D_8}.
$$
Su forma es $1^2 2^2 3^2 6^2$. El peso torcido físico a izquierda es
$5/6$ en el mínimo del momento de gauge, por lo que la energía de cilindro
izquierda es $-1/6$, de acuerdo con $-\frac{2}{24}\sum_{d\mid6}1/d$.
Esto realiza los recíprocos en un solo giro sobre grados de libertad
geométricos y de gauge. Las comprobaciones discretas están en
`order_and_even_sums`, `cyclic_level_matching`, `shifted_gauge_minima` y
`heterotic_left_frame` de
[HeteroticSixA.lean](../lean/FourDStrings/HeteroticSixA.lean).

## Masa cero y proyección

**`literature`.** Para el sector $g^k$, los lados izquierdo y derecho de
la ecuación de masa cero toman los valores
$$
N_L+\tfrac12(P+kV)^2+\delta_k=1,quad
N_R+\tfrac12(q+kv)^2+\delta_k=\tfrac12,
\qquad \delta_k=\tfrac12\sum_i\eta_i(1-\eta_i),
$$
donde $\eta_i$ son las partes fraccionarias de $kv_i$. Usamos la fase
de proyección
$(P+kV)\cdot V-(q+kv)\cdot v-\frac{k}{2}(V^2-v^2)$
más el carácter del oscilador y del punto fijo.
[Buchmüller et al., arXiv:hep-th/0606187, §2](https://arxiv.org/abs/hep-th/0606187) ·
[Cabo Bizet et al., arXiv:1301.2322, ec. (2.9)](https://arxiv.org/abs/1301.2322).

**`formal`.** En $g$, $\delta_1=1/4$. Los mínimos de
$\tfrac12(P_i+V_i)^2$ son $13/36$ y $2/9$. Se comprueba cada componente
de $E_8$, entera o semientera de suma par, por una cota componente a
componente. En las semienteras los cuadrados numeradores mínimos
por componente suman 38 y 40, mayores que 26 y 16 del caso entero.
Para $P=0$, el vector derecho $q=(0,0,0,1)$ tiene
$\tfrac12(q+v)^2=1/4$. Un oscilador izquierdo geométrico de energía $1/6$
en el primer o segundo plano sube el peso izquierdo de $5/6$ a uno.
La fase sin oscilador es $5/6$ y el modo de carácter $e^{2\pi i/6}$
hace trivial la fase total. Un segundo mínimo de gauge cambia a la vez
las dos medias unidades de $V_1$ y cambia la fase por un entero.
Véanse `primitive_massless_levels`, `primitive_projection` y
`second_minimum_same_phase`.

**`heuristic` (espectro de esta familia).** La condición de suma par
deja exactamente las dos elecciones de gauge indicadas. Hay tres
puntos fijos, porque los índices de $1-g$ en los tres planos son
$1,1,3$. Cada punto tiene órbita trivial bajo el giro y las líneas de
Wilson son nulas. Resultan doce componentes escalares de esta familia,
dos osciladores por dos pesos de gauge por tres puntos. La excitación
es interna y la polarización 4D es escalar.

## Un Yukawa de los sectores de órdenes seis, tres y dos

**`formal`.** Se obtiene el siguiente triple de estados sin
osciladores de coordenadas, todos en el punto fijo del origen.
Cada par de vectores en la tabla es $6(P+kV)$ en los dos factores.

| Sector | Primer $E_8$ | Segundo $E_8$ |
|---|---|---|
| $g$ | $(-3,3,0,0,-4,-2,0,0)$ | $(2,-2,0,2,-2,0,0,0)$ |
| $g^2$ | $(0,0,0,0,4,-4,0,0)$ | $(-2,2,0,-2,2,0,0,0)$ |
| $g^3$ | $(3,-3,0,0,0,6,0,0)$ | $(0,0,0,0,0,0,0,0)$ |

Las tres normas izquierdas aportan $(54,48,54)/72$, que completan
el peso uno con $\delta_k=(1/4,1/3,1/4)$. A derecha se toma una
componente NS y dos R. Las cargas $H$ internas en sextos son
$(1,1,4),(-1,-1,-1),(0,0,-3)$. Suman cero y las tres normas
derechas dan $(18,12,18)/72$. La fase de cada estado es entera
con el punto fijo del origen y la suma de momentos de gauge es cero.
El producto de los tres elementos de grupo espacial es la identidad.
Lean verifica los datos en `yukawa_mass_and_projection` y
`yukawa_neutrality`.

**`heuristic` (correlador).** El correlador de los giros desnudos de
Casas, Gómez y Muñoz para $g,g^2,g^3$ es una suma theta. En el origen
y con $B=0$ incluye el instantón constante y tiene pesos reales positivos.
Los exponenciales de gauge y de $H$ tienen cargas totales nulas y aportes
no nulos. Se obtiene un Yukawa. Este triple usa otros estados $g$ que
los que alcanzan el nivel por el oscilador de $1/6$. La amplitud
NS–NS/RR/RR del issue #5 pertenece a la realización tipo IIB.
[Casas–Gómez–Muñoz, arXiv:hep-th/9110060, ec. (36)](https://arxiv.org/abs/hep-th/9110060) ·
[Amplitud tipo IIB](rr-cubic-amplitude.md).

### Canal con el oscilador de energía $1/6$

**`formal` (niveles y fase).** Descomponer $6V=A+C$ con
$A=(3,3,0,\ldots,0)$ da $A^2=18$, $C^2=24$ y $A\cdot C=0$.
Un segundo triple de momentos desplazados en sextos es
$(A+C,-C,-A)$ en $g,g^2,g^3$. Se toman un oscilador holomorfo en
el plano 1, otro holomorfo en el plano 2 y uno antiholomorfo en el
plano 1 respectivamente. Las energías $1/6,1/3,1/2$ completan
los tres pesos y las fases antes del factor geométrico son
$(0,1/2,2/3)$. Se usan las mismas cargas $H$ de arriba.
Véase `excited_yukawa_phases`.

**`heuristic` (proyección y no nulidad).** En los planos 1 y 3
se elige el origen. En el plano 2, con $\Lambda=\mathbb Z[\zeta]$
y $\zeta=e^{\pi i/3}$, se toman $f_1=0$,
$f_2=(1+\zeta)/3$ y $f_3=1/2$. Como $1-\zeta$ es una unidad,
un traslado reticular del representante de $f_1$ permite que cada
rama satisfaga la regla del grupo espacial. El carácter de proyección
del campo de desorden bajo la sustitución $X\mapsto\zeta X$ debe ser
$(0,1/2,1/3)$. La sustitución manda el centro del campo de desorden a
$\zeta^{-1}f$. Por ello los coeficientes de las ramas etiquetadas por
$\zeta^s f$ llevan el signo positivo del carácter. La fase del
oscilador del plano 2 da $\zeta^s$ y cada una de las seis ramas
tiene el exponente total entero, como verifica
`excited_yukawa_orbit`. Esto usa la conjugación inversa de la
ecuación (4.7) de [arXiv:1308.5669](https://arxiv.org/abs/1308.5669).

La única solución clásica relevante en ese plano es holomorfa. La
suma con una inserción holomorfa es proporcional a una theta lineal
en el coset $\delta+\Lambda$, con
$\delta=f_2-f_3=i\sqrt3/6$. La norma cuadrada mínima es $1/12$ en
un representante único y el siguiente valor es $7/12$.
Así la suma empieza en $\delta e^{-\kappa/12}$ con $\kappa$
proporcional al área, y es no nula a área suficientemente grande.
En el plano 1 los dos osciladores de cargas opuestas se contraen
en la parte cuántica. La razón respecto al producto de giros desnudos
es $1/\sqrt3$ en magnitud. En el plano 3 queda un par de giros conjugados.
Por tanto también hay un Yukawa con el modo físico de energía $1/6$
en un régimen abierto de módulos. No se fija aquí su normalización
global. [Kobayashi et al., instantones con osciladores](https://arxiv.org/abs/1107.2137) ·
[Bailin–Love–Sabra, arXiv:hep-th/9307172, ec. (3.44)](https://arxiv.org/abs/hep-th/9307172).

## Qué fija el número de dimensiones

**`heuristic` (contraejemplo con núcleo geométrico).** En seis dimensiones
se puede elegir $6v=(0,0,2,-2)$ y
$6V_1=6V_2=(1,2,3,0,0,2,-2,0)$. Cada factor $D_8$ usa un ciclo negativo
de tres, un fijo negativo, un ciclo positivo de tres y un fijo positivo.
El par de ciclos negativos suministra los autovalores de orden seis
de la forma 6A. La acción geométrica es de orden tres y el generador
completo tiene orden seis. Se verifica $6(V^2-v^2)=6$ y el peso izquierdo
mínimo vuelve a ser $5/6$. En el sistema de desplazamientos,
$P=-e_2-e_3$ en uno de los factores aumenta el peso en $1/6$ y, con el
mismo vector derecho $q$, pasa la proyección. Los dos ejemplos comparten
forma y nivel. Véanse `six_dimensional_level_matching` y
`six_dimensional_massless_weight`.

**`heuristic` (criterio dentro de una clase).** Se puede exigir que el
giro sea fiel ya en las coordenadas compactas. Para una geometría
factorizable supersimétrica con al menos cinco dimensiones externas,
el giro geométrico no trivial debe actuar en dos planos con ángulos
opuestos. El orden seis exige los ángulos $\pm1/6$ y utiliza los dos
pares de autovalores de orden seis. Quedan en gauge
$\Phi_1^4\Phi_2^4\Phi_3^4$ para el polinomio característico.
Dentro de los levantamientos monomiales de $D_8\times D_8$,
esto obliga a dos ciclos positivos de tres y dos signos negativos
por factor. Las reflexiones imponen que la sexta potencia sea
identidad también en la representación vectorial. En un ciclo
positivo de tres los residuos de ángulos en sextos son pares o impares,
con norma numeradora ocho u once módulo doce. Cada factor tiene una
rotación de ángulo $\pi$ por las dos reflexiones, de norma numeradora
nueve. La paridad de $6V_i$ exige un ciclo de cada clase. El desajuste
total es $2(9+8+11)-2\equiv6\pmod {12}$, incompatible con modularidad.
El ejemplo fiel 4D sí la cumple. Por tanto **cuatro es el máximo** en
esta clase restringida. Queda por derivar físicamente la exigencia de
fidelidad del giro geométrico.

La [prueba dimensional posterior](heterotic-dimensional-test.md) construye
un levantamiento fiel 6D con un factor $A_8$ y obtiene un criterio que usa
el Yukawa físico y es independiente del levantamiento de gauge.
