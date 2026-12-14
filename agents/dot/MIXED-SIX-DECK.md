# Las cuatro traslaciones no cancelan el bloque localizado 6–3–2

**Estado:** etiquetas y exponentes comprobados con aritmética exacta
en el coset de referencia; argumento de proyección finita para el
bloque localizado de la cubierta. Se distingue este promedio de la
proyección final del generador de orden seis sobre los vértices
heteróticos.

## Sólo se emparejan copias sobre el mismo preorigen

En la [cubierta sin Wilson](MIXED-SIX-COVER.md) denoto por
$D=W/W_0$ el grupo de las cuatro traslaciones. Elijo el
origen de la base y sus cuatro preimágenes. Las cuatro
son puntos fijos del mismo giro puro $r$ en la cubierta:
$r$ conmuta con $D$ en el toro de la cubierta. Para un
preorigen $x_t$ calculo las etiquetas
$[x_t(1-r^k)]$ en los cocientes de enrollamiento de
los giros $k=1,2,3$.

Los cuatro lugares de orden seis y los cuatro componentes
de orden dos son distintos; los cuatro lugares pertenecen
al **mismo** componente de orden tres. Verifiqué la
selección geométrica para las 16 parejas de etiquetas
extremas, con la etiqueta de orden tres fijada.
La matriz de soporte es la identidad: el producto de
monodromías sólo puede cerrarse para las cuatro parejas
que usan el mismo $t$. Las otras doce están prohibidas
incluso si se permite enrollamiento en la silla clásica.
El test usa el retículo auténtico de la cubierta; en
general, para etiquetas que no son estas cuatro, que el
producto se cierre no implica que haya un punto común.

## El carácter de la onda de orden tres

Los dos períodos primitivos del plano que $r^2$ deja
fijo generan las cuatro clases de $D$. Además se
levantan a vectores $s_1,s_2$ **integrales y fijos por
$r^2$** en el Narain de base. Comprobé la
suryección del retículo fijo sobre esos períodos,
en vez de levantar vectores arbitrarios no fijos.
Los representantes se pueden escoger con proyección
nula sobre el segundo $E_8$.

En el bloque con giro $r^2$ y corrimiento $2V$, la
fase de cada $s_j$ en la convención de los
[módulos torcidos](MIXED-SIX-MODULES.md) se lee sobre
el momento **antes** del corrimiento. Una forma de
ver la resta es invertir los ciclos del toro:
en el canal con enrollamiento en $s_j+I_{0,2}$
($I_{0,2}$ es el fijo de la cubierta), el carácter
temporal se evalúa sobre el momento completo,
$e^{2\pi i(2V,p)}$. Al aplicar Poisson, trasladar la
red por $s_j$ da el carácter del momento dual
**menos** $2V$, con un signo global según la orientación.
La inserción geométrica actúa por una traslación en el
plano fijo: no permuta etiquetas ni actúa en las
oscilaciones transversales. Una posible torsión
discreta ordinaria mixta entre $D$ y $r$ no cambia
esta fase para $r^2$: el carácter mixto tiene orden
divisor de dos, y su cuadrado es uno.

Para los seis momentos candidatos del coset de
referencia, el exponente exacto es

$$
 (p_{2,c},s_j)+(q_{2,1}-2V_1,A(s_j))\in\mathbb Z .
$$

Aquí $p_{2,c}$ es el momento compacto sin enrollamiento
y $q_{2,1}$ es el único peso de Cartan del primer
$E_8$ que conserva la carga local en el origen.
El segundo $E_8$ no contribuye al carácter de Wilson.
Separar las contribuciones revela por qué ninguna
puede ignorarse: aparecen semienteros de momento
compacto y tercios o sextos de gauge; sólo al sumar
y restar el corrimiento resulta un entero. No basta
comprobar la conservación de la carga continua.

## El promedio no borra el término del punto común

Las dos patas de órbita libre pueden normalizarse como
$\frac12\sum_{t\in D}U_t|x_0\rangle$ en sus respectivos
espacios, donde $U_t$ incluye el carácter de gauge y las
fases de la acción de la traslación. En la pata intermedia
el carácter anterior es trivial. En cualquier normalización
coherente de la acción diagonal, la covariancia del
correlador identifica los cuatro términos diagonales
con el del origen. Así la suma produce un factor
$\frac14\,4=1$, no una cancelación.
Esta deducción no requiere fijar por separado las fases
de los cuatro representantes de una órbita: sus cambios
se trasladan a las fases de los vértices.

Esto permite conservar la contribución
[compacta no nula a radio grande](MIXED-SIX-COMPACT.md)
al hacer **este** promedio. Los períodos de una silla de la
cubierta también son períodos en el toro de base, por lo que
la cota por el valor absoluto sigue siendo válida. Lo que hay que
enlazar es la acción del generador $g$ en los estados
obtenidos, su emparejamiento con los pesos del segundo
$E_8$ y, en particular, la comparación de su vacío de
orden dos con la fase de Ward en la convención heterótica.
No es aún una prueba de amplitud proyectada no nula en
el punto donde las tres patas son sin masa.

[Etiquetas](../../src/strings4d/mixed_six_deck.py) ·
[control](../../tests/test_mixed_six_deck.py) ·
[comprobación en Leech](check-mixed-six-wilson.py).
