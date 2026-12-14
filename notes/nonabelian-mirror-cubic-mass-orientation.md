# Las masas cúbicas orientan las dos patas compañeras del espejo

**Estado `symbolic`** para los sabores, productos de holonomías,
los momentos y los pesos de cubierta. **Estado `heuristic`** para
los coeficientes de esfera por campos libres. Se toma el testigo de
seis valores de vacío de [los bloques de masa](nonabelian-mirror-mass-blocks.md),
con el oscilador del campo $S$ en el origen del tercer toro y con
el tensor antisimétrico nulo. $Q$ y $U$ son las patas marcadas de
1/3 y 1/2. Las masas llamadas cúbicas vienen de términos de tres
campos con un valor de vacío insertado.

## El bloque de 1/3 tiene una entrada cúbica

**`symbolic`.** Las cuatro filas de la carga de $Q$ son dos
sabores del giro central $Z$ con etiqueta afín cero, un sabor
de $Z$ con etiqueta dos y un sabor de la clase no central $ZR$.
Las columnas son dos sabores de $Z$ y dos de $ZR$ con etiqueta
afín cero. En esta sección $R$ denota la rotación geométrica
que cobra fases opuestas en los dos primeros tori. Los cuatro
campos de cada lado tienen su oscilador holomorfo de un tercio
en el tercer toro. Sus órbitas se proyectan a combinación
impar en las filas y par en las columnas. La única VEV que
puede aparecer linealmente es $S$, de clase $ZR$.

Cuando los tres giros son no centrales y multiplican a uno,
sus orientaciones de orden tres son todas iguales. En uno de
los dos primeros planos, la suma de momentos H escalares es
dos y en el otro es cero. El cúbico con dos fermiones necesita
uno en cada plano antes de convertir las patas a fermiones.
Esta terna se anula. Los productos con un giro central y dos
no centrales sí satisfacen la regla H cuando las dos rotaciones
no centrales orientan en sentidos opuestos la parte de $R$.
El momento de gauge total de las 16 coordenadas también es cero.

En cada uno de los dos primeros planos aparece una pareja de
giros inversos y un vértice ordinario con momento geométrico
cero. La pareja de giros debe tener un mismo punto fijo en ese
plano. Así, la pata de $Z$ debe tener sus dos primeros puntos
fijos en el origen. Entre los sabores proyectados solo cumple
la fila central de $Q$ con ambos primeros puntos en el origen.
Ninguna columna central lo cumple. El punto fijo de $S$ en el
tercer toro es el origen. El otro campo, de clase no central,
debe usar la combinación par de los dos puntos fijos no nulos,
mientras que el campo central usa la combinación impar. Cada
uno de los dos pares ordenados de esos puntos admite tres
levantamientos afines correspondientes a las hojas de Wilson.
[Censo exacto](../tests/test_heterotic_mirror_cubic_mass_orientation.py).

**`heuristic`.** En los dos primeros planos el factor es un
correlador no excitado de giros inversos. En el tercero los
tres giros de un tercio admiten una derivada holomorfa. Las
inserciones dan el cubo de su período. Para el coset no trivial,
los tres períodos de norma mínima se relacionan por rotaciones
de 120 grados y tienen el mismo cubo. Al invertir las etiquetas
cambian de signo tanto el período al cubo como el sabor impar
de $Q$. Las dos sumas se añaden. Las fases de Wilson suman cero
en la terna. El único elemento cúbico es distinto de cero a área
grande. La columna de Goldstone generada por bajar el multiplete
de $S$ usa el origen del tercer toro y queda fuera de esta entrada.
[Correladores excitados, arXiv:1107.2137, §3](https://arxiv.org/abs/1107.2137).

El bloque físico tiene rango uno a orden lineal en las VEV.
Quedan tres combinaciones del lado marcado a ese orden. Una
es el sabor central fuera del origen, que participa en el
[Yukawa de partida](nonabelian-mirror-marked-masses.md).
Los términos de cuarto grado de la fila con etiqueta dos, y
los de séptimo grado de las otras filas, pueden escoger una
combinación diferente cuando se resuelve todo el Hessiano.

## La masa compañera de 1/2 usa dos cubiertas libres

**`symbolic`.** El bloque superior tiene dos filas. La pata
original $U$ es de media vuelta. La segunda fila $U_6$ es de
orden seis y tiene un oscilador de un sexto en el tercer toro.
Su columna opuesta $U'$ es de media vuelta, en el nivel cero.
El único candidato cúbico es $U_6 S U'$. Para multiplicar a
uno, las dos reflexiones deben ser distintas. Hay dos productos
al fijar la reflexión de $U_6$, intercambiados por conjugación.
Los tres campos admiten un origen común de los primeros dos
tori. La parte de gauge en el segundo $E_8$ conserva momento.

En el primer $E_8$, sea $r$ la raíz de la rotación de gauge
$R$ y $t$ el generador ortogonal de la carga $T$. En los
Cartan propios de las patas, los tres momentos son
$$
p_{U_6}=-r/4-t/4,\qquad p_S=r/3,\qquad p_{U'}=-3r/4+t/4.
$$
Las dos copias de $t$ se cancelan. El segundo y tercer
representante se eligen con el producto ordenado que fija
el signo escrito para $p_S$. Aquí la dirección de $r$ se
trata mediante el álgebra de corrientes de nivel uno, que
forma parte del encaje $A_1\times E_7$ del primer $E_8$.
[Cálculo de pesos](../tests/test_heterotic_mirror_cubic_mass_orientation.py) ·
[Encaje de nivel uno, arXiv:hep-th/9601036](https://arxiv.org/abs/hep-th/9601036).

**`heuristic` (cubierta derecha).** En los dos primeros tori
se toman los intercambios en 0 e infinito y se levanta por
$x=z^2$. El cuadrado de $U_6$ deja un giro de un tercio en
$z=0$. El de $U'$ es trivial. En las dos preimágenes de $S$
hay un giro inverso de dos tercios y un punto ordinario.
La parte bosónica en las dos primeras coordenadas es un
correlador no excitado de dos giros inversos. Las cargas del
fermión complejo de cubierta son $-1/6$ y $-1/2$ en las
ramificaciones y $2/3,0$ en las hojas de $S$. En los puntos
ramificados se obtienen sumando las cargas de los dos campos
originales, pues la corriente total de número fermiónico
se levanta a la única corriente de la cubierta. Su suma es
cero, y el correlador de los exponentes bosonizados es no nulo.
[Lunin y Mathur, arXiv:hep-th/0006196](https://arxiv.org/abs/hep-th/0006196) ·
[Burrington, Peet y Zadeh, arXiv:1211.6689](https://arxiv.org/abs/1211.6689).

**`heuristic` (cubierta de gauge).** Realizo la corriente
$SU(2)_1$ con dos fermiones complejos quirales, separando el
$U(1)$ auxiliar de carga total. La reflexión tiene lift $n_r$
con cuadrado $-1$ en el doblete auxiliar. Su producto con otra
reflexión y con el giro de orden tres da la identidad en
$E_8$. Para que los representantes también multipliquen a
uno en la parte $SU(2)$, se toma $n_r$ en la primera pata y
un conjugado de $n_r^{-1}$ en la última. Se compensa con
$+t/4,-t/4$ en la parte ortogonal. El cambio entre los dos
representantes de $U'$ es el centro común del emparejamiento
$A_1\times E_7$. En estas elecciones las dos patas torcidas
usan el coset semientero del $A_1$ antes del corrimiento.
Se les puede asignar cargas auxiliares $+1,-1$ sin cambiar
sus vértices en el coset $SU(2)_1$. La pata $S$ lleva carga
auxiliar cero.

El peso de un fermión complejo de cubierta se levanta como
$h_{\mathrm{base}}=1/16+h_{\mathrm{cubierta}}/2$ en las dos
ramificaciones. El término $1/16$ es la contribución del
doble recubrimiento con carga central uno. El producto del
cuadrado de la reflexión con la fase de giro de un fermión
bajo el cambio de coordenadas es trivial. Para $U_6$ los dos
exponentes de base son $(1/4,3/4)$. Para $U'$ son
$(-5/4,1/4)$. Esto da sobre la cubierta peso $1/2$ con
carga $+1$, y peso $3/2$ con carga $-1$, respectivamente.
En el bosón normalizado $H$ se escriben como $e^{iH}$ y
la derivada de $e^{-iH}$. Los dos preimágenes de $S$ llevan
$\pm1/3$ con signos opuestos. El correlador cubierto con
la última pata aún sin derivar, colocada en $z$ grande,
es proporcional a
$$z^{-1}(1-1/z)^{-1/3}(1+1/z)^{1/3}.$$
La derivada en la coordenada local $1/z$ selecciona el
coeficiente siguiente, $2/3$. Es distinto de cero. El
correlador auxiliar de $U(1)$ en la base es un dos-puntos
entre cargas opuestas y se puede dividir. La parte ortogonal
al $A_1$ tiene momentos opuestos también. Así queda un
factor de gauge no nulo de la cuerda heterótica.
[Realización libre de nivel uno, arXiv:hep-th/9709062](https://arxiv.org/abs/hep-th/9709062).

**`heuristic` (el tercer toro y la proyección).** Los giros de
$U_6,S,U'$ son $1/6,1/3,1/2$. Los dos primeros campos están
en el origen, aunque sus representantes pueden diferir por
un período $v$ de la red hexagonal. La media vuelta impone
que su propio centro sea $(1-\omega^2)v/2$ módulo la red.
Cada una de las tres clases no nulas tiene dos períodos
opuestos de longitud mínima. Los dos osciladores de la
izquierda viven en ese mismo plano y aportan un factor
proporcional a $v^2$. La inversión conserva su signo. La
rotación de 120 grados multiplica el producto por $\omega^2$,
y el coeficiente proyectado de $U'$ multiplica por $\omega$.
Las tres clases se añaden. Las dos orientaciones no
conmutantes son la misma órbita de la proyección simultánea.
A áreas grandes la contribución común del origen de los dos
primeros tori domina y da un término cúbico distinto de cero.

La fila $U_6$ empieza con masa lineal al encender $S$.
El modo ligero tiende a $U$ en el límite de valores pequeños
de vacío. Junto al resultado de la [pata primitiva](nonabelian-mirror-quartic-saddle.md),
esto identifica dos de las tres orientaciones del Yukawa
en ese límite. La degeneración restante del bloque central
exige resolver las entradas superiores y proyectar el tensor
completo sobre la dirección que resulte.
