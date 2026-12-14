# Se puede convertir el giro de gauge en un corrimiento, pero cambian las patas de orden tres

**Estado.** Aritmética exacta en la clase de Leech 1728 y
para la misma red nula $L$ de la [cúspide](MIXED-SIX-CUSP.md).
La reformulación como corrimiento es un argumento de álgebra
de corrientes para la parte de gauge, no una construcción del
correlador completo. Se distingue a los estados concretos
seguidos desde Leech de todos los estados posibles de la CFT.

## Qué simetría se puede obtener a radio finito

En la trayectoria inicial no hay raíces de gauge puras:
su red positiva de rango 16 es un subretículo del Leech
sin raíces. Los $E_8\oplus E_8$ del cociente de radio infinito
no son automáticamente dos factores de corrientes a radio finito.
Se puede, sin embargo, cambiar la sección: buscar otra copia
racional, invariante por g, del cociente $E=L^\perp/L$ en
$L^\perp$. Esto cambia la polarización (incluidas las líneas de
Wilson) sin cambiar $L$. Su complemento racional tiene firma
(6,6) y admite una descomposición nula equivariante: se escoge
una sección dual de $L$ promediando sobre g y se le resta la
mitad de su propio Gram para hacerla nula. Por tanto las raíces
integrales en la nueva sección pueden hacerse puramente izquierdas
a lo largo de otra trayectoria de radio grande.

Al separar las dos componentes de raíces del cociente, obtengo:

| Giro en el factor del cociente | Raíces que admiten un levantamiento | Elevación simultánea |
|---|---:|---|
| Orden 3: $\Phi_1^4\Phi_3^2$ | 48 de 240 | $D_4\oplus D_4$ (no todo $E_8$) |
| Orden 6: $\Phi_1^2\Phi_2^2\Phi_3\Phi_6$ | 240 de 240 | $E_8$ completo |

**Prueba del criterio.** Si $A$ actúa sobre $L$ y $B$ sobre
$E$, sea $Q$ una sección entera y $Q_0=Q+\Delta L$ una racional
equivariante. Para cada raíz $r$ del cociente calculé el
polinomio mínimo $f_r$ de su órbita, como producto de los
factores ciclotómicos presentes. Un representante entero
$rQ+xL$ puede pertenecer a alguna sección equivariante si y sólo
si $x f_r(A)=r\Delta f_r(A)$ tiene solución entera.
En efecto, la ecuación permite elevar el módulo cíclico que
genera $r$; éste admite un complemento invariante sobre Q,
ya que la acción es de orden finito en característica cero.
La forma normal de Hermite da el censo completo.

El paso simultáneo no sigue del censo individual: comprobé
también la clase de extensión en cada sistema de raíces.
Tiene orden dos para el primer $E_8$ entero, pero se anula
sobre sus 48 raíces elevables. Estas son dos sistemas de
rango cuatro con 24 raíces y discriminante 4, del tipo $D_4$.
La clase también se anula en el segundo $E_8$ completo. Las
secciones se pueden combinar directamente, pues ambos
sumandos son invariantes. Con ello se obtienen a la vez
las 288 raíces $D_4\oplus D_4\oplus E_8$, y ninguna otra
raíz del cociente puede elevarse en esta clase de secciones.

## Qué parte del correlador se simplifica

Cada uno de los dos $D_4$ se conserva y g actúa trivialmente
sobre su grupo discriminante: es una acción de Weyl, no
trialidad. El giro en el segundo $E_8$ es también de Weyl.
En la CFT con esas corrientes, la rotación de gauge se puede
conjugar dentro del grupo continuo de corrientes a un
corrimiento de Cartan. Los factores de fase del levantamiento
en la parte semisimple son asimismo automorfismos internos
(no excluyen fases adicionales en los módulos pegados).
Véanse [Harvey–Moore](https://doi.org/10.1007/JHEP05(2018)145)
sobre el levantamiento y
[Kakushadze–Shiu–Tye](https://arxiv.org/abs/hep-th/9704113)
sobre el uso de corrientes para correladores asimétricos.

El $E_8$ de orden seis que se eleva es autodual. Por ello
se separa integralmente de todo el Narain, no sólo del
cociente: proyectar cualquier vector de $\Gamma$ sobre
este factor da un vector de su dual, que es él mismo.
El cociente de determinantes de sus trazas giradas da
multiplicidades de vacío $(1,1,2)$ para $g,g^2,g^3$
(respectivamente, sus cuadrados son 1, 1, 4).
Así, las dos copias de vacío de orden dos del modelo
proceden del factor $E_8$ al pasar a esta polarización;
las tres copias de orden seis y tres proceden del resto.
No se ha demostrado una factorización análoga para los dos
$D_4$ y el toro.

## El obstáculo para trasladar los mismos estados

Por el polinomio característico, toda la componente de gauge
con $g=-1$ está en el segundo $E_8$. Los momentos protegidos
en la [trayectoria sin raíces](MIXED-SIX-CUSP.md) tienen
componente $p_-$ no nula en esa parte. Para que el mismo
momento de orden tres siga siendo puramente izquierdo en
una trayectoria con el $E_8$ integral separado, debe
permanecer en su sección la componente $p_-$.
Las partes g-fijas no presentan esta ambigüedad: $L$ no
contiene ningún vector racional fijo por g.

Probé la condición junto al sistema de extensión de la
sección. Si en coordenadas del $E_8$ el vector tiene fila
$w$ y le falta $yL$ para obtener el $p_-$ original, la
ecuación adicional es $wX=y$. Para cada uno de los
48 momentos de orden tres (seis por cada uno de los ocho
cosets) la obstrucción tiene orden dos, aun admitiendo
cambiar $y$ por cualquier corrimiento de momento permitido
en la parte de $L$ de orden dos, es decir,
$L_{\mathbb Q}\cap(\Gamma^{g^2})^*\cap\ker(1+g)$.
La ecuación es soluble sobre Q, pero no sobre Z.
Al separar el $E_8$, lo que sobra de $p_-$ es un vector
nulo de $L$ en el factor compacto. Si no es cero, no puede
ser puramente izquierdo a radio finito: una forma positiva
no contiene vectores nulos. Así no se pueden trasladar esas
ternas sin masa al punto con el $E_8$ separado, ni sus imágenes
por esos corrimientos de momento.

Esto no excluye que haya *otros* estados sin masa bajo esa
polarización, ni que se pueda seguir el correlador de los
mismos operadores aunque se vuelvan masivos. El siguiente
paso es identificar el desplazamiento de Cartan y las
etiquetas de módulo de los tres operadores en el factor
$E_8$; sólo después se puede usar su producto libre y
analizar el bloque restante. No se ha calculado aún el
coeficiente cúbico.

[Código](../../src/strings4d/mixed_six_gauge_lift.py) ·
[Controles](../../tests/test_mixed_six_gauge_lift.py) ·
[Comprobación de Leech](check-mixed-six-gauge-lift.py).
Con el mismo código de Opus fijado en la nota de la cúspide:

    PYTHONPATH=src local/.venv/bin/python agents/dot/check-mixed-six-gauge-lift.py local/opus-six
