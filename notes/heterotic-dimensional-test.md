# Una condición de interacción para la dimensión heterótica

Estado: `formal` para la aritmética de cargas y fases, `numerical` para la
enumeración exacta de raíces, `heuristic` para la aplicación física bajo las
hipótesis declaradas de los orbifolds toroidales.
Convenciones de [CONVENTIONS.md](../docs/CONVENTIONS.md).

## El criterio físico

**`heuristic` (resultado bajo las hipótesis).** En una compactificación
heterótica supersimétrica factorizable, considérese un giro geométrico fiel
de orden seis, sin rotaciones de las direcciones externas. Se exige un
Yukawa de esfera entre estados sin masa de los sectores de órdenes seis,
tres y dos, todos geométricamente torcidos. **La máxima dimensión externa
es cuatro.** La construcción 4D proporciona el acoplamiento y los casos
5D y 6D fallan por una selección del lado derecho, independiente del
levantamiento de gauge. El resultado usa un acoplamiento físico de las
tres patas, además de la forma de los osciladores de izquierda.
[Caso 4D](heterotic-six-a.md).

**`literature`.** Un Yukawa de tres puntos tiene imágenes derechas
$(-1,-1/2,-1/2)$ para las patas NS, R y R. Su suma es $-2$, así que
el correlador no necesita un operador de cambio de imagen. El bosón libre
que representa cada carga fermiónica interna $H_i$ exige que su carga total
se anule. Para las fórmulas de masa, la clase vectorial NS tiene momentos
enteros de suma impar. En las clases espinoriales R todos son semienteros.
[Kobayashi et al., arXiv:1107.2137, §2](https://arxiv.org/abs/1107.2137) ·
[Cabo Bizet et al., arXiv:1301.2322, ecs. (2.5)–(2.9)](https://arxiv.org/abs/1301.2322).

**`heuristic` (geometría).** Si $D=5$ o $6$, el giro que preserva un espinor
actúa en dos planos internos con ángulos opuestos. En $D=5$ queda una
dirección compacta espectadora. Como el giro geométrico es fiel, se puede
usar $v=(0,0,1,-1)/6$ en la base de cargas transversales. En $D\ge7$ hay
como máximo un plano de rotación interno. Una rotación no trivial de ese
único plano, con el espacio-tiempo externo fijo, carece de un espinor
invariante. En los sectores $g^k$, $k=1,2,3$, la contribución geométrica
al peso es $a(1-a)$ con $a=k/6$.

**`formal` (carga derecha).** La condición de masa cero implica que la
norma cuadrada de las cargas desplazadas, expresadas en sextos, es a lo
sumo $36-12k+2k^2$. Las contribuciones adicionales de momento y de
osciladores son no negativas. En NS, los dos componentes no girados
deben ser cero, pues el menor entero no nulo costaría 36. En los planos
activos, la condición GSO y la cota dejan únicamente los pares
$(a,1-a)$ y $(a-1,-a)$ en unidades físicas. En R, los dos componentes
no girados tienen magnitud $1/2$, y el par activo es
$(a-1/2,1/2-a)$. Ambos sectores tienen
$$H_1-H_2=2a-1,$$
y las tres patas suman $-1$. El triple con giros conjugados tiene la
suma opuesta. Con una pata de cada orden, la regla de grupo solo deja
los exponentes $(1,2,3)$ o sus conjugados $(5,4,3)$, hasta permutación.
Así resulta una obstrucción exacta antes de la suma sobre fijos o
instantones. Lean comprueba que la diferencia es obligatoria para
todos los momentos bajo las cotas en
`ns_internal_difference`, `r_internal_difference` y
`three_sector_h_charge_obstruction`.
[HeteroticRightCharges.lean](../lean/FourDStrings/HeteroticRightCharges.lean).

## Tres patas de materia con una acción derecha de orden menor

**`heuristic` (alcance físico).** El criterio se puede imponer sobre los
multipletes de las patas. En 5D y 6D se descarta un cúbico de esfera
sin masa entre un escalar de hipermultiplete y dos fermiones de
hipermultiplete. En 4D se pide el acoplamiento correspondiente de tres
multipletes quirales de materia. Se permite que el orden total de una
pata provenga en parte o por entero de la acción izquierda o de una
traslación. Se supone una descripción toroidal del lado supersimétrico,
con una supercarga común y sin actuar sobre las direcciones externas.
En particular, se permite una acción asimétrica de Narain sobre los
bosones. Una traslación actúa sobre sus momentos y sus fases, sin cambiar
la rotación de sus compañeros fermiónicos.
[Groot Nibbelink, arXiv:2012.02778, §§4–6](https://arxiv.org/abs/2012.02778).

**`heuristic` (reducción del grupo).** En 5D o 6D los giros derechos
que fijan la supercarga actúan por un $SU(2)$ en dos planos con ángulos
opuestos. Sean $A,B,C$ los giros de las patas de órdenes totales 6, 3 y
2, respectivamente. Pasar de la holonomía del vértice a su giro derecho
preserva los productos. Así, $ABC=1$ y $A^6=B^3=C^2=1$. La única
involución no trivial de ese $SU(2)$ es su centro $-1$: una matriz
unitaria de determinante uno con autovalores que valen $\pm1$ tiene
los dos signos iguales. Por tanto $B$ y $C$ conmutan y $A=(BC)^{-1}$
también. Se elige una base común y se escriben los tres ángulos en
sextos de vuelta, con numeradores $a,b,c$ entre 0 y 5. Como $b$ es
par, $c$ vale 0 o 3 y la suma es cero módulo seis, las opciones son
$(0,0,0)$, $(3,0,3)$, $(4,2,0)$, $(1,2,3)$, $(2,4,0)$ y $(5,4,3)$.
Lean enumera las seis en `mixed_right_rotation_triples`.

**`formal` (selección de cargas).** Para el giro de $k$ sextos con
$1\le k\le5$, la diferencia $d=6(H_1-H_2)$ se fija en $2k-6$.
La prueba anterior da los casos $k=1,2,3$. Intercambiar los dos planos
manda $k$ a $6-k$ y cambia el signo de la diferencia. Para $k=0$
se usa la polarización del hipermultiplete. Su escalar NS lleva una
unidad de carga de uno u otro signo en un plano activo, y cero en
el otro. En R, la supercarga invariante tiene pesos con signos
iguales en los dos planos. Los pesos del fermión del hipermultiplete
tienen signos opuestos, cada componente de magnitud $1/2$. En ambas
clases $d\in\{-6,+6\}$. Para 5D la quinta dirección compacta es
espectadora. La polarización en esa dirección del multiplete vectorial
y las polarizaciones externas permiten diferencia cero.

En todos los casos de hipermultiplete, $d-2k$ es congruente con 6
módulo 12. En un producto cerrado la suma de los tres $2k$ es un
múltiplo de 12, y la suma de tres residuos iguales a 6 sigue dando 6
módulo 12. La condición de carga H, que pide suma cero en el cúbico
NS–R–R, falla para cada producto, incluso antes de la proyección de
los estados. Lean prueba el residuo en `three_hypers_forbid_sphere`.
En el control de seis dimensiones una de las patas tiene $d=0$ y
las otras son $-2$ y $+2$, comprobadas por
`untwisted_vector_allows_mixed_h_charge`.
[Lean](../lean/FourDStrings/MixedOrderDimension.lean) ·
[Control con pata vectorial](heterotic-sixd-gauge-control.md).

**`literature` y `heuristic` (contraste de espacio-tiempo).** En 6D
la exclusión del Yukawa sin derivadas también se ve por quiralidad.
Con ocho supercargas, los fermiones de hipermultiplete tienen una
misma quiralidad 6D. Dos espinores de esa quiralidad transforman como
$\mathbf4\otimes\mathbf4=\mathbf6\oplus\mathbf{10}$ para el grupo de
Lorentz complejificado, o como la representación conjugada. Por eso
no forman un escalar con el escalar externo. Una inserción vectorial
sí puede contraer la parte $\mathbf6$. El argumento de cargas cubre
también 5D, donde ese descarte por quiralidad no está disponible.
[Chen, arXiv:1712.09660, §2](https://arxiv.org/abs/1712.09660) ·
[Cheung y O’Connell, arXiv:0902.0981, §3](https://arxiv.org/abs/0902.0981).

**`heuristic` (comparación con gravedad).** En 7D o más los giros
internos de un modelo toroidal supersimétrico son triviales a derecha:
hay a lo sumo tres direcciones internas y un giro no trivial no fija
una supercarga. Con las 16 supercargas originales, la
materia sin masa viene en multipletes vectoriales. Para el límite
inferior, una polarización de gravitón perturbativo es un tensor
simétrico sin traza en las $D-2$ direcciones transversales. Hay dos
en 4D y cero en 3D. Si se piden tanto ese gravitón propagante como el
cúbico de tres patas de materia indicado arriba, se obtiene 4D en
esta familia. El gravitón también existe en el control 6D; no impone
el tipo de las patas. Sigue abierta una derivación de ese criterio
de materia a partir de la regla de los divisores.

## Control 6D con giro geométrico fiel

**`heuristic` (construcción).** En $T^4=A_2\times A_2$ con signo de giro
opuesto en cada plano se toma $6v=(0,0,1,-1)$. El primer $E_8$ reutiliza
el levantamiento $6V_1=(3,3,0,0,2,-2,0,0)$ en el sistema $D_8$.
El segundo usa $A_8\subset E_8$. En el subgrupo de tipo $SU(9)$ se
permutan tres ternas separadas. Al quitar el vector de traza de las nueve
coordenadas, el Cartan tiene dos fijos y tres pares de orden tres. El
desplazamiento conjugado es
$6V_2=(0,2,-2,0,2,-2,0,2,-2)$ en nueve coordenadas de suma cero.
Los polinomios del giro de gauge son $\Phi_1^2\Phi_2^4\Phi_3$ y
$\Phi_1^2\Phi_3^3$. La geometría da $\Phi_6^2$ y las cuatro
coordenadas transversales externas completan la forma $1^2 2^2 3^2 6^2$.
Con un levantamiento $A_8$ en el segundo factor, la exclusión anterior
de modelos 6D fieles en la clase monomial $D_8\times D_8$ queda
correctamente limitada a esa clase.
[Carter, tabla 11](https://www.numdam.org/item/CM_1972__25_1_1_0/) ·
[Límite monomial](heterotic-six-a.md).

**`formal`.** $36(V^2-v^2)=48$, por lo que la condición modular
$6(V^2-v^2)=8$ es par. En el giro primitivo, la norma de gauge mínima en
sextos tiene numerador $26+24=50$. Para el segundo $E_8$ la cota
componente a componente da 24 en cada una de las tres clases de
tercios de $A_8$, y se alcanza tomando $P=0$. El peso torcido total es
$50/72+5/36=5/6$. Con $q=(0,0,0,1)$, el peso derecho es $13/36+5/36=1/2$.
La fase sin oscilador es $5/6$ y un modo geométrico de energía $1/6$
la completa hasta un entero. El ejemplo cumple modularidad y masa
cero con un giro geométrico fiel. La obstrucción de carga sigue
excluyendo el Yukawa anterior.
[HeteroticWeyl.lean](../lean/FourDStrings/HeteroticWeyl.lean).

## Control 10D mediante un giro puramente de gauge

**`heuristic` (construcción).** El primer factor usa cuatro Coxeter de
tipo $A_2$ mutuamente ortogonales. Tres están en las ternas obvias de
$A_8$ y el cuarto lo generan dos raíces que toman $2/3$ en una terna
y $-1/3$ en las otras dos. El segundo factor usa dos ciclos negativos
de longitud tres y dos fijos negativos sobre un Cartan $D_8$.
Sus autovalores son $\Phi_3^4$ y $\Phi_2^4\Phi_6^2$. Los ocho
osciladores transversales fijos dan la misma forma 6A. En el sistema
de desplazamientos conjugado,
$$
18V_1=(10,-2,4,4,-8,-2,4,-8,-2),\qquad
6V_2=(3,3,2,-2,1,-1,0,0).
$$
El primer levantamiento tiene orden tres y el segundo orden seis.
En el segundo bloque cada ciclo negativo de tres aporta un ángulo de
$\pi/3$, otro de $2\pi/3$ en la representación vectorial y un par de
signos reales. Con los dos fijos negativos se obtienen además dos
rotaciones de ángulo $\pi$. El lado derecho y sus supercargos son
invariantes bajo todo el giro.

**`formal`.** $6V\in E_8\oplus E_8$, $V^2=5/3$ y $6V^2=10$.
El peso primitivo es $5/6$ para $P=0$. Un momento de raíz
$P=-e_1-e_3$ en el sistema $D_8$ cambia el peso por
$P\cdot V+P^2/2=-5/6+1=1/6$ y da fase total
$P\cdot V+V^2/2=0$. A derecha el oscilador vectorial ordinario
completa el nivel. La excitación física es un vector de gauge 10D.
Los datos están en `pure_gauge_frame`,
`pure_gauge_quantization_and_level` y `pure_gauge_primitive_state`.

**`heuristic` (retículo proyectado).** En el sistema de desplazamientos,
el retículo de pesos de gauge del orbifold es
$$
\bigcup_{k=0}^5\{P+kV:\ P\in E_8\oplus E_8,
      P\cdot V+kV^2/2\in\mathbb Z\}.
$$
El subretículo del sector cero tiene índice seis porque el carácter de
$V$ tiene orden seis. La misma condición de fase admite todos los
sectores y los seis cosets forman una extensión de índice seis.
Las normas son pares por la condición de proyección. La polarización
de la norma da integralidad y los dos índices dan unimodularidad.
Este es un cierre por retículo quiral ordinario.
[Gross–Harvey–Martinec–Rohm, DOI 10.1103/PhysRevLett.54.502](https://doi.org/10.1103/PhysRevLett.54.502).

**`numerical` (exacto).** Enumerando todas las coordenadas capaces de
contribuir a norma cuadrada dos, las raíces se reparten como
$108,72,90,48,90,72$ en los seis sectores. Sus 480 raíces forman una sola
componente de emparejamientos no nulos, de tipo $D_{16}$. El retículo
es por tanto $D_{16}^+$, el de la heterótica supersimétrica
$\mathrm{Spin}(32)/\mathbb Z_2$. La enumeración da además el mínimo
primitivo no proyectado $540/(2\cdot324)=5/6$.
[Comprobación reproducible](../tests/test_pure_gauge_six_a.py).
