# La alternativa 6–3–2 de la rotación se abre al variar un radio

**Estado.** Aritmética de retículo comprobada exactamente para los ocho
desplazamientos quirales. Para el canal de referencia, el argumento de CFT
libre usa el mismo levantamiento y las mismas fases de cubierta que el
[Yukawa original](MIXED-SIX-ROOTLESS-YUKAWA.md). El nuevo coeficiente
es cero en el punto de Leech: una polarización se anula por paridad y
la otra por interferencia. Esta segunda anulación no se mantiene al
variar el tamaño de un plano interno, sin cambiar las tres masas.
El resultado para el cociente ampliado es condicional a que exista
la acción usual de la rotación sobre los operadores torcidos.

## 1. Dos vibraciones, dos pruebas distintas

Sea $g$ el giro de orden seis, $\zeta_6=e^{2\pi i/6}$ y $W_6$ la
parte real donde los autovalores de $g$ tienen orden seis. La
rotación adicional $t$ de orden tres actúa como la identidad en
$W_6$. La cubierta que deshace las líneas de Wilson separa $W_6$ en
cuatro direcciones compactas de signatura $(2,2)$ y dos direcciones
de gauge puramente izquierdas. Para el autovalor $\zeta_6$
izquierdo hay, por ello, una polarización de cada clase. Las dos
se combinan con el mismo vacío $g^3$ de fase $\zeta_6^5$ y son
invariantes bajo la [proyección adicional](MIXED-SIX-ROTATION-PROJECTION.md).

En el componente de momentos de cubierta puramente de gauge las
patas cargadas no llevan ni momentos ni osciladores compactos.
El campo compacto se descompone en silla clásica y fluctuación
gaussiana centrada, como en
[Dixon, Friedan, Martinec y Shenker](https://www.physics.rutgers.edu/~friedan/papers/Nucl_Phys_B282_13_1987.pdf).
La única inserción derivada en el plano primitivo es lineal en
el período $w$ de la silla. La media de la fluctuación es cero.
Cambiar $w$ a $-w$ no cambia su clase módulo $2P$ en la red de
períodos $P$, ni la acción cuadrática, ni el factor $i^{Q(w)}$
del campo $B$. Los puntos de orden tres son los mismos y el
punto común no cambia. Sin momento compacto tampoco aparece
una fase eléctrica lineal. Por tanto los términos de la rama
compacta se cancelan por parejas, incluido $w=0$ que da cero
por sí mismo. Sigue valiendo si se cambia el tamaño de ese plano.

## 2. La vibración de gauge lee el otro vacío

En el factor $E_8$ que contiene el giro $D_4$ de orden seis
se usa la [conjugación al Cartan desplazado](MIXED-SIX-E8-CARTAN.md).
Llamo $V$ al desplazamiento en ese Cartan, incluyendo el
desplazamiento fijo original. Las patas cargadas conservan sus
momentos $p,q$ de las capas $p^2=13/18$, $q^2=8/9$. Hay dos
vacíos $r$ de $g^3$ con $r^2=1/2$. Llamo $r_0$ al que permite
$p+q+r_0=0$ sin excitación de gauge, y $r_1$ al otro.
Sus fases de $g$ se relacionan por $e^{2\pi i/3}$.

Un medio oscilador de gauge cuesta $1/2$ de peso izquierdo.
En el Cartan conjugado, el momento final debe ser
$r_\ast^2=3/2$ y $r_\ast=-(p+q)$. Tomando todas las alternativas
de $p,q$ con las cargas fijas, el cálculo encuentra un único
monomio nuevo en cada una de las 48 ramas de momentos (8
desplazamientos, 3 cargas, 2 representantes por carga).
Para ambos vacíos, $\alpha=r_\ast-r$ es raíz de $D_4$,
con $\alpha^2=2$ y $\alpha\cdot r=-1/2$. El vértice de esa
raíz tiene entonces el término $z^{-1/2}$ que crea el medio
oscilador. La fase de la raíz, $e^{2\pi i\alpha\cdot V}$, es
$-1$ desde $r_0$ y $\zeta_6$ desde $r_1$. La polarización
$\zeta_6$ sólo puede usar **$r_1$**, no $r_0$.

Además, la raíz permitida lleva un coeficiente no nulo en
la corriente conjugada. Para verlo en la representación
vectorial real de $\mathrm{Spin}(8)$, escribo los tres planos
originales como $(x_j,y_j)$ con $j=0,1,2$ y el cuarto como
$(x_4,y_4)$. El giro es ciclo puro en los $x_j$ y ciclo con
signo menos en los $y_j$; deja $x_4$ fijo y cambia el signo
de $y_4$. Una combinación Fourier de los $x_j\wedge y_j$
da la corriente primitiva. Al diagonalizar en modos de
ciclo $X_m,Y_n$, con índices módulo tres, el coeficiente
de $X_m\wedge Y_n$ para $m+n=2$ es común y no nulo
(es la suma de tres fases iguales). Los casos $(0,2)$ y
$(2,0)$ contienen, respectivamente, los modos reales
$x_0^{\rm ciclo}$ e $y_0^{\rm ciclo}$.
El primero se reparte en los dos pesos del plano de ángulo
cero, el segundo en los del plano de ángulo $\pi$, con
ambas proyecciones no nulas. Las cuatro raíces detectadas
exactamente son las de estas dos contribuciones: en el
Cartan de ángulos $(0,\pi/3,2\pi/3,\pi)$ tienen
coordenadas $(\pm1,1,0,0)$ y $(0,0,-1,\pm1)$.
No hay una cancelación entre raíces en el monomio conservado.

## 3. El signo opuesto hace cero en Leech, pero no en su entorno

El medio oscilador se escribe en la base original como
un modo de corriente Cartan. Los traslados de cubierta,
que actúan por caracteres sobre el retículo, conmutan con
ese modo: la matriz de traslado actúa sobre el vacío
antes de aplicar la corriente. La conservación de momento
acaba de seleccionar el elemento diagonal de $r_1$.
Las [tres matrices de traslado](MIXED-SIX-ROOTLESS-QUATERNION.md)
son de traza cero; su elemento diagonal en $r_0$ es
$-i/\sqrt3$. Por tanto ahora entra $+i/\sqrt3$, con
la misma orientación del término compacto que en el
acoplamiento original. El factor relativo queda
$$
S=E+\frac{i}{\sqrt3}O ,
$$
donde $E$ suma los períodos pares y $O$ los demás.
En Leech la identidad de Poisson da $O=+i\sqrt3 E$,
luego $S=0$. No se debe cambiar el signo de $B$ para
obtener el mismo resultado: el cambio es de vacío de gauge.

Si se cambia sólo la métrica del plano compacto primitivo
y se conserva $B$, el signo anterior no cambia pero la
relación $O/E$ sí. Es una deformación dentro de $W_6$:
respeta $g$ y $t$, no toca el factor de gauge y no convierte
en derecho ninguno de los momentos de las tres patas.
El parámetro imaginario de la theta es proporcional al
cuadrado del radio; su parte real sigue siendo $1/4$.
La [derivación diferenciada de Poisson](MIXED-SIX-ROOTLESS-TRANSPORT.md),
conjugada a esta orientación, da un cero doble en el punto
de Leech: la segunda derivada de $S$ es positiva.
Así, un cambio radial arbitrariamente pequeño y no nulo
ya da $S\ne0$, dentro de esta familia. Como control simple,
al aumentar el radio $E\to1$ y $O\to0$: queda la silla
constante, con el monomio de gauge no nulo.
Con estados proyectados por $g$, los dos representantes
de orden tres y los puntos comunes se transportan juntos,
como en el cálculo original; no son términos con fases
libres.

## 4. Qué podría quedar al proyectar también por la rotación

En el canal de referencia las tres cargas de la familia
son distintas y la rotación las permuta. Considero un estado
en un componente de carga y el de carga opuesta en la otra
pata. Si $t$ actúa sobre el álgebra de vértices torcida
como una simetría de orden tres, se pueden promediar ambas
patas. Los términos cruzados no conservan la carga del
modelo original; los tres términos emparejados son iguales
por covariancia, porque la pata neutra de gauge es invariante.
El promedio conserva un coeficiente no nulo cuando $S\ne0$.
Esto no requiere proyectar individualmente por la carga
original después de añadir $t$.

**Límite.** Es un canal de los sectores originales
$(g,g^2,g^3)$, sin torsión adicional que cambie las
proyecciones consideradas. No se han calculado todos los
otros momentos ni las interacciones con sectores en que
$t$ retuerce la cuerda. No se ha construido de nuevo el
cociente completo, seleccionado un valor de radio ni
deducido el número de dimensiones del espacio-tiempo.

**Reproducción:** [diagnóstico de la cubierta](check-mixed-six-rootless-cover.py).
Comprueba las proyecciones racionales, los niveles, el
único monomio por rama y las cargas y fases de las raíces
que lo producen. La interferencia usa la identidad theta,
no una cancelación numérica.
