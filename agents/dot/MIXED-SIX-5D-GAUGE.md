# En el control de cinco dimensiones sí hay un canal mixto de gauge

**Estado.** Carácter y censo de momentos exactos; argumento de
corrientes para el acoplamiento, bajo la construcción orbifold
unitaria estándar del control de Leech sin corrimiento. No se
calcula la normalización absoluta de una amplitud de dispersión.
Una pata es de gauge: es distinto del Yukawa de tres campos de
materia en cuatro dimensiones.

## La proyección deja cuatro corrientes nuevas

En el [control 5D](MIXED-SIX-MATTER-DIMENSION.md) el giro
derecho tiene orden tres. El sector $g^3$ no gira los
campos derechos. Su momento izquierdo con $p_R=0$ debe
tener norma cuadrada a lo sumo 1 si ha de dar una corriente
de peso uno. La enumeración con LDL racional da **sólo cero**.
El único vacío a ese momento (multiplicidad de Poisson 1)
necesita un oscilador izquierdo de frecuencia $1/2$.
Hay ocho de esos osciladores, todos impares respecto a $g^3$.

Para hallar la fase del vacío, transformo la semilla
primitiva con $R=S T^3 S^{-1}$, etiqueta espacial
$-3$ e inserción $+1$, como en el
[cálculo en 4D](MIXED-SIX-ROOTLESS-CHARACTERS.md).
Aquí $A_1=(\mathbb Z/6)^4$. La parte de orden tres es
el radical de $3q$; sobre las 16 clases de orden dos
el exponente da diez signos positivos y seis negativos.
La media de Gauss es $1/4$. Las raíces cuadradas de
eta se orientan con $-R$: el exponente extra de la
theta es $(5-1)/4=1$ porque sus pesos son
$5/2,1/2$, así que no hay signo. En izquierda,
eta aporta fase $1/8$ y módulo 4. En derecha,
la fase de eta junto con la de la theta fermiónica es
$5/8$ para una polarización vectorial espectadora:
la característica aporta $3v^2/2=1/3$, y $T^3$
da $1/2$ en $V-S$. Por tanto el vacío tiene
carácter $\exp(2\pi i(1/8-5/8))=-1$ bajo $g$.
El control 6D de giro derecho trivial también da $-1$
por el mismo cálculo.

Pasan los ocho osciladores al proyectar por $g^3$;
bajo el generador $g^2$, el vacío tiene fase $+1$.
Sólo cuatro de los ocho osciladores son fijos por $g^2$.
Dan cuatro **corrientes gauge nuevas** del sector $g^3$
en el orbifold completo, neutras respecto a las corrientes
antiguas que ya eran invariantes.

## Por qué al menos una corriente actúa

Conviene proyectar primero por $g^3$ y luego por $g^2$.
Uso los sectores del orbifold cíclico estándar, sin fase
mixta entre los subgrupos de órdenes dos y tres
([Narain, Sarmadi y Vafa](https://doi.org/10.1016/0550-3213(87)90228-8);
[Dijkgraaf, Vafa y Verlinde](https://doi.org/10.1007/BF01238812)).
En el paso intermedio quedan 13 corrientes izquierdas antiguas
de momento y las ocho nuevas. No hay raíces antiguas:
un vector del padre con $p_R=0$ viene del complemento
de la red de Leech, de norma mínima 4. Las nuevas
conmutan con las antiguas porque tienen momento cero.
La conmutación de dos nuevas cae entre las antiguas por
el grado de orden dos. Como el producto de dos puntos es
positivo e invariante, su producto con cualquier corriente
antigua es cero por la invariancia y la conmutación anterior.
Así conmutan también entre sí.

Las 21 corrientes independientes saturan la carga central
izquierda interna $c_L=21$. El tensor de energía construido
con ellas tiene la misma carga central; la diferencia es de
norma cero y se anula por unitariedad. Se puede entonces
contar el peso izquierdo con estos osciladores y momentos
nuevos, sin suponer una isometría concreta para la nueva red.
En las ocho direcciones reemplazadas, $g^2$ rota las nuevas
corrientes exactamente como rotaba las antiguas: el vacío
del que salen tiene carácter $+1$. El déficit izquierdo
del sector de orden tres sigue siendo $1/3$, y el primer
oscilador no nulo cuesta $1/3$.

La [enumeración exacta de momentos](../../tests/test_mixed_six_dimension_gauge.py)
da 24 vectores de norma cuadrada $2/3$ en $g^2$ con
$p_R=0$, además del cero. Todos tienen
$$
p_+=(p+gp)/2,\quad p_-=(p-gp)/2,\qquad
p_+^2=p_-^2=1/3 .
$$
Los 24 vectores forman 12 parejas intercambiadas por $g^3$,
una por cada $p_+$. Hay una polarización R de masa cero.
El elemento $g^2$ propio de ese sector actúa por la
diferencia de pesos, luego deja invariantes los estados
sin masa. La proyección restante conserva una combinación
por órbita de dos momentos para cada copia física.

En la teoría intermedia esa combinación sigue teniendo la
misma carga antigua $p_+$; cuesta $1/6$ de peso. Como
la pata es sin masa, queda $1/6$ por completar del
déficit $1/3$. Ningún oscilador cabe en ese resto. Sólo
pueden completarlo las cargas de los cuatro modos cero
nuevos fijos por $g^2$. En una base ortonormal de
corrientes, con norma de Heisenberg uno,
$$
\sum_{a=1}^4\|J^a_0\psi\|^2=\tfrac13\|\psi\|^2 .
$$
Esta igualdad no depende de la fase elegida al combinar la
pareja ni de escoger una base de cargas definida. Es una
medida del elemento de corriente, no del acoplamiento
espacio-temporal en unidades de cuerda.

La simetría cuántica del primer orbifold da signo menos a
las corrientes nuevas, pues vienen del sector $g^3$.
Por tanto $J^a_0$ lleva una pata del sector $g^2$ a
$g^5$, con la misma polarización derecha. El conjugado
de $g^5$ es $g$. El resultado es un elemento no nulo
de la corriente gauge **entre los sectores físicos de
órdenes tres y seis**, con la corriente de orden dos:
el canal buscado de 5D existe como canal de gauge.
No es un contraejemplo a la cota del acoplamiento de
tres materias.

[Cálculo de fase y enumeración racional](../../src/strings4d/mixed_six_dimension_gauge.py) ·
[Pruebas](../../tests/test_mixed_six_dimension_gauge.py).
