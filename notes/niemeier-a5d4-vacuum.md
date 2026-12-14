# Un vacío perturbativo conserva materia quiral con color en N(A₅⁴D₄)

**Estado.** `numerical` exacto para las cargas, el certificado D,
el censo de monomios y el índice quiral. Las multiplicidades de
entrada se extraen de las trazas con tolerancia $10^{-7}$, como
en la [nota del espectro](niemeier-a5d4-z6ii.md). `literature`
para la regla de momento $H$ y el término Fayet–Iliopoulos (FI).
`heuristic` para la no nulidad de los dos correladores que
pueden dar masas. Tarea #115.

## Tres valores de vacío cancelan el término D

El ejemplo con el plano de espacio-tiempo en $D_4$ tiene una
dirección abeliana con traza de carga no nula. Su término FI
puede cancelarse dando valores de vacío a tres escalares
singletes de $SU(3)\times SU(3)\times SU(2)$. El primero
es un campo sin giro. Los otros dos están en el sector
$g^2$, donde $g$ genera los seis giros. Denotamos por
$q_0,q_1,q_2$ sus vectores de cargas de Cartan. Los
momentos izquierdos que determinan esos vectores se
dan en la tabla. Cada fila multiplica el momento por
tres y usa cinco coordenadas de raíces simples en
cada $A_5$. El bloque $D_4$ es cero en las tres.

| Campo | Primer $A_5$ | Segundo $A_5$ | Tercer $A_5$ | Cuarto $A_5$ |
|---|---|---|---|---|
| $s_0$ | $(0,0,0,0,0)$ | $(0,0,0,0,0)$ | $(0,0,0,0,0)$ | $(0,-3,0,0,0)$ |
| $s_1$ | $(0,1,0,0,1)$ | $(0,1,0,0,1)$ | $(0,-1,0,0,0)$ | $(-1,0,0,-1,1)$ |
| $s_2$ | $(-1,-1,0,-1,-1)$ | $(1,0,0,1,0)$ | $(0,-1,0,0,0)$ | $(1,1,0,1,-1)$ |

Sus momentos tienen norma cuadrada dos y son ortogonales
a las raíces que sobreviven. Sumar o restar cualquiera
de esas raíces elevaría la norma a cuatro. Así los
modos de corriente de índice cero dejan invariantes
estos estados, que son singletes.

Si $L$ es la suma de las cargas de los fermiones
izquierdos, el cálculo exacto da
$$12q_0+12q_1+12q_2=-L.$$
Puesto que el término FI es proporcional a $L$, los tres
valores de vacío al cuadrado son iguales y positivos
en esa normalización. Los tres vectores de carga son
independientes. El grupo no abeliano se conserva, y
17 direcciones abelianas dan 14 después de romper tres
combinaciones. La condición D se comprueba al orden
del término FI de un lazo, con la métrica de los
campos en el punto orbifold.
[Cleaver et al., arXiv:hep-th/9711178](https://arxiv.org/abs/hep-th/9711178)
· [Certificado exacto](../tests/test_niemeier_a5d4_vacuum.py).

## El único candidato a término F queda prohibido

Un término del superpotencial que produzca una
derivada no nula sobre este soporte debe contener
un campo $Y$ y un producto $s_0^{a_0}s_1^{a_1}s_2^{a_2}$.
Los exponentes $a_i$ son enteros no negativos. Para
cada $Y$, la ecuación de carga exacta
$$q_Y+a_0q_0+a_1q_1+a_2q_2=0$$
tiene como máximo una solución racional porque las
tres columnas son independientes. Por eso se pueden
comprobar todos los grados del superpotencial al mismo
tiempo. Para un campo neutro la única solución es
$(0,0,0)$, que no genera un término nuevo sobre
la dirección. El punto de partida define una teoría
supersimétrica con los multipletes considerados sin masa.

La proyección de giro exige que la suma de exponentes
de $g$ sea múltiplo de seis. Entre los campos realmente
proyectados, el único candidato de grado al menos tres
es $Y s_1s_2$ con $Y$ en el mismo sector $g^2$.
Cada una de las tres patas tiene carga interna derecha
$(1/3,2/3,0)$ en la componente escalar. La suma es
$(1,2,0)$. Para un Yukawa con dos fermiones, convertir
dos componentes escalares en fermiones resta
$(1,1,1)/2$ a cada una. En un cúbico no hace falta
cambiar la imagen del vértice, por lo que la carga
total de los fermiones bosonizados debe ser cero
en los tres planos. El candidato queda excluido.
El resultado establece la condición F para el
superpotencial perturbativo de los campos sin masa
sobre este soporte.
[Reglas de los correladores, arXiv:1107.2137](https://arxiv.org/abs/1107.2137)
· [Censo](../src/strings4d/niemeier_a5d4_vacuum.py).

## Qué color sigue siendo quiral

Restringimos las cargas a los generadores que se anulan
en los tres valores de vacío y volvemos a emparejar cada
estado con su conjugado. Sobreviven 12 componentes
coloreadas sin pareja. Son dos tripletes y dos
antitripletes bajo el primer $SU(3)$, singletes bajo
el segundo $SU(3)$ y bajo $SU(2)$. Los tripletes y los
antitripletes se distinguen por sus cargas abelianas
conservadas. La forma universal de Green–Schwarz
garantiza que las anomalías locales se anulan al
restringir los generadores al mismo subespacio,
porque allí la traza lineal es cero.

El censo de masas entre campos con color deja dos
cúbicos posibles. Cada uno empareja una pata sin giro
con una de $g^4$ y uno de los valores de vacío de $g^2$.
Son pares vectoriales del segundo $SU(3)$. Los dos
candidatos de grado tres tienen suma de cargas
$H$ igual a $(1,1,1)$. Un bloque candidato de grado
cuatro tiene suma $(2,2,0)$. Harían falta tres
unidades de cambio para llegar a $(1,1,1)$, y en
grado cuatro solo se inserta un operador de
cambio de imagen. Los otros candidatos cuadráticos
pertenecen al espectro sin masa del punto inicial.

**Argumento físico para los dos cúbicos.** En el marco de
fase izquierda, sus exponenciales de gauge tienen
momento total cero. A derecha los dos giros son
conjugados y la pata sin giro lleva momento bosónico
nulo, así que la parte bosónica se reduce a dos puntos.
La multiplicidad de vacío de orden tres es uno para
cada momento, y las etiquetas del pegado de ambas
patas se oponen porque la pata sin giro es una raíz
en $L$. La conservación de carga $H$ deja un factor
fermiónico no nulo. Con el apareamiento usual de
vértices conjugados esto da una masa a cada uno
de los dos pares del segundo color. El índice
del primer color está protegido por las cargas
conservadas. El análisis se limita al régimen
perturbativo y a este soporte de valores de vacío.
