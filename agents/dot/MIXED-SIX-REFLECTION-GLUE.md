# Ninguna reflexión individual pasa el pegado de orden dos

**Resultado.** En el Leech quiral, no basta buscar un punto especial
donde los otros bloques puedan compensar el espejo de una pared
sin masa. La reflexión del bloque relevante no se extiende a la red
completa **en ningún punto** con la misma red y el mismo giro.
Otro cálculo deja abierta una posibilidad diferente: una rotación
conjunta de los dos triángulos de paredes supera esta prueba, pero
aún tendría que preservar el resto de la red y el desplazamiento.

**Alcance.** Se trata de la reflexión lineal de una pared,
definida en todo el bloque que contiene esa pared. El resultado
no descarta otras simetrías de puntos especiales cuya acción
en ese bloque no sea la reflexión estudiada. Tampoco descarta
simetrías del orbifold que no procedan de la red del toro.

## 1. La parte de la red que basta

Llamo $g$ al giro de orden seis, $W_d$ al subespacio real donde
los autovalores tienen orden $d$ y $L_d=\Gamma\cap W_d$.
Seguir $g$ o invertirlo conserva cada uno de estos bloques.
La red fija por $g^2$ tiene los bloques $W_1$ y $W_2$,
con el [pegado de orden dos](MIXED-SIX-GLUE-CYCLE.md)
entre ambos. Si una isometría de la red completa normaliza
el giro, tiene que preservar esta red fija más pequeña,
independientemente de lo que haga en $W_3$ y $W_6$.

Una reducción integral de $L_1$ da tres copias ortogonales
de $A_2$ con el producto escalar multiplicado por dos.
Cada bloque tiene matriz de productos con diagonal 4 y
producto cruzado de valor absoluto 2. Sus vectores más
cortos forman un hexágono, de modo que cualquier isometría
de $L_1$ permuta los tres planos. Para verlo de forma
intrínseca, los vectores más cortos no son suma de
vectores que ocupen varios planos, porque tal suma tiene
norma cuadrada al menos 8. Si se conectan los vectores
más cortos que no son ortogonales, se recuperan los tres
hexágonos por separado.

Los elementos de orden dos del discriminante $L_1^*/L_1$
se representan como mitades de vectores de $L_1$.
Forman tres planos de dimensión dos sobre $\mathbb F_2$,
uno por hexágono. La acción de una isometría de $L_1$
puede cambiar las coordenadas dentro de un plano y
permutar planos completos, pero no mezclar porciones de
distintos planos. Recíprocamente, toda permutación de
los tres planos y todo cambio invertible dentro de cada
uno se puede levantar a una isometría de $L_1$: las dos
reflexiones simples de cada $A_2$ ya generan los seis
cambios invertibles módulo dos. Para el lenguaje de la
forma discriminante véase [Nikulin, §1.4](https://www.mathnet.ru/eng/im1677).

## 2. El filtro exacto

Para obtener cómo se corresponden los planos de
$L_1$ con las cargas de $L_2$, proyecto una base
integral de $\Gamma^{g^2}$ con $(1+g)/2$ y $(1-g)/2$.
El doble de cada proyección es un vector integral de
su bloque. Sus coordenadas módulo dos producen dos
listas de filas, $a$ y $b$. La relación $aC=b$
recupera la matriz invertible $C$ del pegado,
verificada en todas las filas, no sólo en una selección.
Una transformación $R$ de $L_2$ induce entonces
$CRC^{-1}$ en las coordenadas de $L_1$ módulo dos.
Es una condición que debe cumplir cualquier compensador
en $L_1$, sea cual sea el punto del espacio de parámetros.

El cálculo para las seis [reflexiones lineales](MIXED-SIX-WALL-REFLECTION.md)
da seis transformaciones de rango uno al restarles
la identidad. Las seis mezclan porciones de los planos
del discriminante de $L_1$. Ninguna permuta planos completos.
Por ello ninguna puede compensarse en $L_1$; actuar asimismo
sobre $W_3$ o $W_6$ no cambia esta obstrucción. El signo
global del bloque $W_2$ tampoco ayuda: se pierde en
aritmética módulo dos, y $-R$ induce lo mismo que $R$.

La prueba anterior con la parte de orden tres requería
que la transformación dejara libre la línea negativa
de $W_6$. **La obstrucción de orden dos no lo requiere.**
Vale para toda la familia de polarizaciones con
$(\Gamma,g)$ fijo, incluso en los puntos especiales donde
un compensador en $W_6$ pudiera existir por separado.

## 3. Lo que sobrevive: una rotación de los dos triángulos

Cada triángulo aislado tiene tres espejos. Los espejos de
un triángulo generan seis transformaciones y los dos
triángulos son ortogonales, así que las seis reflexiones
generan 36 transformaciones en $W_2$. La comprobación
sobre $\mathbb F_2$ encuentra las 36 imágenes distintas:
no hay elementos que se pierdan al pasar al discriminante.
Sólo tres imágenes permiten una acción en $L_1$: la
identidad y dos rotaciones inversas de orden tres.
Cada rotación recorre las tres paredes de cada triángulo
y, al mismo tiempo, recorre los tres planos de carga
completos de $L_1$.

La rotación superviviente actúa trivialmente en
$D_2[3]$, así que no exige una nueva transformación en
$W_6$ para ese pegado. Pero su permutación de los tres
planos de $L_1$ también permuta las tres líneas de
$D_1[3]$; hace falta compensar eso en $W_3$, además de
controlar el pegado de orden dos de $W_3$ con $W_6$.
No se ha hecho esa extensión ni comprobado el
levantamiento con el desplazamiento quiral.

Si se encontrara la extensión, habría un lugar particular
que probar. En $W_2$ la rotación actúa a ángulo de orden
tres en cada plano positivo y deja fijo el plano
negativo de referencia. Para que un plano negativo
cercano, escrito como el grafo de $B$, quede fijo,
la imagen de $B$ tendría que quedar fija en la parte
positiva. Allí no hay autovalor uno, así que $B=0$.
Por tanto una eventual simetría de este tipo señalaría el
lugar donde se conservan **los seis pares** a la vez,
no un espejo individual. Señalar un lugar de simetría
no es una demostración de que el vacío deba elegirlo.

**Reproducción:** reducción integral y grupo de 36 matrices
sobre $\mathbb F_2$, más las acciones sobre la parte de
orden tres, en
[test_mixed_six_reflection_glue.py](../../tests/test_mixed_six_reflection_glue.py).
