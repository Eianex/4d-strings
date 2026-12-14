# Dos planos de espacio-tiempo en la red N(A₅⁴D₄)

**Estado.** `numerical` exacto para la red, los levantamientos en forma de
fase, la criba del sector primitivo y las anomalías tras extraer
multiplicidades enteras. `numerical` con tolerancia $10^{-7}$ para
el paso de las trazas modulares a multiplicidades. `literature`
para los criterios de levantamiento y nivel. Tarea #114, continuación
de #76. Convenciones de [la red pegada](leech-spacetime-plane.md).

En esta red, un mismo perfil de giro permite dos comportamientos.
Una elección de plano admite el modo de peso $1/6$ y un
levantamiento estándar de orden seis. Otra elección admite
materia quiral que lleva color, con dos factores $SU(3)$.
El sector de orden seis de este segundo modelo aporta singletes
de color. La materia coloreada aparece en el espectro sin giro
y en el sector de orden tres. El mecanismo que permite conservar
color al ajustar el vacío se estudia en #115.

## Red y trece perfiles de ciclos

Escribimos cada $A_5$ como el subgrupo de $\mathbb Z^6$ de suma
cero, y $D_4$ como el subgrupo de $\mathbb Z^4$ de suma par.
El discriminante de las raíces es $(\mathbb Z/6)^4\times
(\mathbb Z/2)^2$. En la parte de orden dos, pegamos las
generadoras $(3,3,0,0;1,0)$, $(3,0,3,0;0,1)$ y $(3,3,3,3;0,0)$.
Las dos últimas entradas etiquetan las clases vectorial y
espinorial de $D_4$, representadas por $e_1$ y
$(1,1,1,1)/2$. Para la parte de orden tres usamos
$(2,2,2,0;0,0)$ y $(0,2,4,2;0,0)$. El peso mínimo de
una clase $a$ de $A_5$ es $a(6-a)/6$ en norma cuadrada.
Las clases no triviales de $D_4$ tienen mínimo uno.
Al sumar los mínimos se obtienen 46 clases de norma cuatro
y 25 de norma seis, además de la clase cero. El pegado es par
y de determinante $6^4\cdot4/72^2=1$. Por tanto deja las
raíces originales y da la red de Niemeier de ese tipo.
[Conway–Sloane, *Sphere Packings, Lattices and Groups*, cap. 16, tabla 16.1](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/conwaysens.pdf).

En cada $A_5$, un giro de Weyl es una permutación de seis
entradas y se quita la recta constante. En $D_4$ es una
permutación con un número par de signos negativos. Sus
ciclos de longitud $l$ aportan $x^l-1$ o $x^l+1$
según el signo. El censo exige que el orden divida seis y
que haya $8,4,4,2$ copias de los factores ciclotómicos de
órdenes $1,2,3,6$, respectivamente. Hay 13 perfiles de
ciclos con signo, sin distinguir el orden de las cuatro
componentes $A_5$. El recuento cubre los giros internos
de Weyl. Una clase de ciclos con signos puede reunir más
de una clase de conjugación dentro de $W(D_4)$.
[Construcción y censo](../src/strings4d/niemeier_a5d4.py)
· [Prueba matricial independiente](../tests/test_niemeier_a5d4.py).

## El plano diagonal admite el ascenso de 1/6

Tomamos sendos ciclos de longitud seis en las dos primeras
copias, y un ciclo de longitud tres con tres puntos fijos
en cada una de las otras dos. En $D_4$ cambiamos el signo
de dos coordenadas. El plano $F$ es el $A_2$ diagonal
construido sobre las ternas fijas. Cada terna está soportada
en una parte de su copia, así que cualquier punto de la red
sobre ese plano debe ser entero en sus dos ternas. El propio
plano corta la red en $A_2(2)$, de Gram
$\bigl(\begin{smallmatrix}4&-2\\-2&4\end{smallmatrix}\bigr)$.

El pegado del complemento izquierdo de $F$ con
$(A_2\oplus D_4)(-1)$ a la derecha da una red par y
autodual de firma $(22,6)$. La comprobación de paridad
$p\cdot g^3p$ en la base completa da periodo seis
para el levantamiento estándar. Los tres sectores tienen
espín cuantizado y multiplicidades de vacío de
Narain–Sarmadi–Vafa $6,3,4$. En el de orden seis quedan
diez momentos de norma cuadrada $1/3$ por vacío y
dos ascensos con momento fijo cero y oscilador de $1/6$.
Los ascensos comprobados son neutros bajo las corrientes
de Cartan fijas del marco original.
[Narain–Sarmadi–Vafa, DOI 10.1016/0550-3213(87)90228-8](https://doi.org/10.1016/0550-3213(87)90228-8).

En las dos copias con ciclo de seis, una matriz monomial de
determinante uno tiene fases cuyos numeradores, en doceavos
de vuelta, son $s=(1,3,5,-5,-3,-1)$. Un ciclo de tres con
tres entradas fijas admite $(0,4,-4,0,0,0)$. Las dos
reflexiones ortogonales de $D_4$ se conjugan a doceavos
$(6,0,0,0)$. Estos subgrupos de corrientes están
soportados en las direcciones móviles. Sus generadores
de raíz tienen producto cero con un momento fijo y sus
modos de corriente de índice cero lo dejan invariante.
Por eso el levantamiento interno elegido es estándar
sobre la red fija. El vector total de fase $V$ satisface
$6V\in L$, donde $L$ es la red puramente izquierda, y
$V^2=5/3$. Se recupera el peso de vacío $5/6$
en la descripción de fase.

## El plano en D₄ necesita reparar el levantamiento

Tabulamos otro perfil con ciclos $(6),(6),(3,2,1),(3,2,1)$
en las cuatro copias de $A_5$, y acción identidad en $D_4$.
El plano se genera por $2e_1$ y $-e_1+e_2+e_3+e_4$.
La integridad y la condición de suma par en $D_4$ prueban
que el plano corta la red exactamente en el $A_2(2)$
generado por esos dos vectores. El giro desnudo tiene
levantamiento estándar de orden doce. El signo se detecta
en la base pegada, tal como en el criterio de
[Taormina–Wendland, arXiv:1708.01563](https://arxiv.org/abs/1708.01563).

Usamos otra fase en las dos copias con ciclos $(3,2,1)$.
Tomamos $c=(1,5,-3,1,-5,1)$ en doceavos de vuelta.
Las tres entradas con valor uno, una por ciclo, generan
un $SU(3)$ de nivel uno en cada copia. En $D_4$ introducimos
la fase $d=(0,4,-2,-2)$ en el $A_2$ ortogonal a $F$.
La acción total es conjugada a una fase puramente izquierda
$V=(s,s,c,c,d)/12$ con el mismo giro derecho. La conjugación
es interna a los grupos de corrientes de los bloques.
Para obtener el giro de las coordenadas del retículo antes
de diagonalizar, se asignan las fases a las matrices
monomiales de los respectivos ciclos. Sus productos de
autovalores son uno en cada copia; la fase de $D_4$
conmuta con la acción trivial izquierda en esa componente.

Se verifica $6V\in L$ y $V^2=2$. El levantamiento estándar
del giro puramente derecho tiene periodo seis
y $N_k p^2/2\in\mathbb Z$ para cada $p$ en la dual de
la red fija de la potencia $k$, con $N_k=6/\gcd(6,k)$.
Al desplazar los momentos por $kV$, el término lineal
cumple la misma condición porque $N_k kV\in L$.
El término cuadrático la cumple porque $V^2/2=1$.
Las potencias de orden tres y dos conservan el levantamiento
estándar del giro puramente derecho en su red fija. En
la de orden tres, una posible diferencia de signo se
anula al elevarla al orden impar. En la de orden dos solo
queda el giro de tres en el $A_2$ derecho y los dos
productos cruzados del ciclo son iguales. Por tanto
podemos usar las trazas de los tres sectores con esa
fase. [Nivel en orbifolds asimétricos, DOI 10.1016/0550-3213(91)90145-N](https://doi.org/10.1016/0550-3213(91)90145-N).

## Por qué el color del plano en D₄ aparece más arriba

En este plano, los momentos izquierdos del sector de orden
seis viven en $L^*+V$. Como la red de Niemeier es
unimodular, $L^*$ es su proyección ortogonal. En $D_4$
esa proyección es $A_2^*$ y es la misma en las cuatro
clases del discriminante, porque las dos clases generadoras
se proyectan a cero. En los cuatro $A_5$, un label $a$
determina la fracción común $-a/6$ de las coordenadas
y se impone suma cero. Esto permite enumerar los momentos
por componentes con enteros en doceavos.

La criba abarca los seis perfiles de Weyl internos que
fijan el plano en $D_4$. En ellos hay dos ciclos $A_5$
de longitud seis, por lo que ambos bloques tienen clase
tres para $6V$. El código ternario obliga a que las otras
dos clases carezcan de parte de orden tres, porque una
palabra no nula tiene peso tres. Como el vector de fase
de $D_4$ es ortogonal a $F$, su clase en $D_4^*/D_4$
es cero. La parte de orden dos del pegado fija clase
tres también en las dos copias restantes. En cada ciclo
se elige un autovalor inicial y los demás son las raíces
de su fase de retorno. La condición de determinante
uno y el nivel dejan 387 elecciones de espectros
de fase, identificando permutaciones de autovalores
dentro de cada bloque.

En todas las elecciones el mínimo izquierdo es $p^2=2$,
justo el umbral sin masa. En 342 el primer momento con
peso no nulo para un bloque de tres autovalores iguales
o más llega a $p^2=7/3$. En las otras 45 no hay pesos
de ese tipo dentro de la búsqueda hasta $7/3$.
El salto de energía vale $(7/3-2)/2=1/6$.
En el ejemplo reparado, los 64 momentos de norma
cuadrada dos son singletes de los dos $SU(3)$.
La cota se refiere al plano en $D_4$ y al sector de
orden seis. [Criba exacta](../tests/test_niemeier_a5d4.py).

## Los otros sectores sí aportan materia con color

Al sumar las trazas, el grupo no abeliano del ejemplo
reparado es $SU(3)\times SU(3)\times SU(2)$ a nivel uno,
con diecisiete direcciones abelianas. Los órdenes $1,6,3,2$
contienen respectivamente 84, 64, 48 y 32 componentes
de fermiones de Weyl en el cálculo, incluidos los
gauginos cargados bajo las Cartan. Entre ellos, 36, 0,
12 y 0 componentes llevan algún peso de color. Al
emparejar cada carga completa de Cartan con su opuesta
quedan 24 componentes coloreadas sin pareja. Los
tripletes y antitripletes tienen cantidades iguales
bajo cada $SU(3)$ aislado y se distinguen por el resto
de sus cargas. La comparación de todos los coeficientes
de anomalía en las 22 direcciones de Cartan verifica
la forma universal de Green–Schwarz con traza lineal
no nula. El ajuste del vacío por ese término es
una pregunta adicional a la consistencia del orbifold.
[Proyección](../src/strings4d/niemeier_a5d4_spectrum.py)
· [Prueba de anomalías](../tests/test_niemeier_a5d4.py).
