# Orden 6: en Fermat la pata de orden seis ya no lleva el oscilador 1/6

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** pesos y cargas exactos en la cubierta, tres estados
físicos en la imagen relativa marcada y ningún oscilador de
corriente ocupado en ella. Se identifica el rótulo de la
fase en el espejo. No se sigue una combinación particular
de estados a lo largo de la deformación.

El [Yukawa de tres osciladores](MIXED-SIX-GEPNER-SINGLET-YUKAWA.md)
de la fila I tiene, en el punto de partida de Hesse, un cuanto
de corriente \(1/6\) en la pata \(r\). El
[espejo heterótico](MIXED-SIX-GEPNER-HETEROTIC-MIRROR.md)
compara el espectro en el extremo de Fermat. Para no confundir
ambos puntos, fijamos el estado derecho de \(r\), el mismo
flujo relativo izquierdo \(-1\), y resolvemos de nuevo el
problema de peso izquierdo uno y carga izquierda cero.
El resultado no es el viejo oscilador escrito en otras
coordenadas de la cubierta.

## 1. La cubierta del extremo de Fermat

Usamos los tríos de Fourier del [camino de Hesse](MIXED-SIX-GEPNER-MIRROR.md),
\(B=D_1^2\), \(r=(BA)^{-1}\). La fase positiva de \(r\)
es \(-\tfrac12(2D_1+2D_2)=2(D_1+D_2)\bmod3\);
la parte de fase negativa se quita por conjugación.
Los ciclos de la parte de permutación son
\((14),(25),(36),(78),(9)\), de longitudes
\(\ell=(2,2,2,2,1)\). La fase por coordenada en ellos
es \(v=(0,2,1,0,0)\), y la fase por ciclo es \(\ell_i v_i\).
Las rotaciones de la variable cúbica actúan como
desplazamientos nulos de la red, no como rotaciones de sus
osciladores de corriente. Cada cubierta NS física de par
usa un módulo semilla Ramond, y la copia fija un módulo
NS, tal como en el
[teorema de Barron y Vander Werf](https://arxiv.org/abs/1310.3812).
En particular aquí sólo aparecen denominadores 1 y 2
en los osciladores neutros de corriente de Fermat.

El estado derecho marcado es el compañero de la unidad
en el sector \(r\) del anillo B. Usamos el representante
derecho NS antes del medio flujo que da el fermión. Si
\(x,y\) son los momentos izquierdo y derecho en cubiertas
(en unidades \(1/\sqrt3\)), escribimos \(X=2x,\ Y=2y\).
En el representante quiral en ambos lados del anillo B
se tiene
\[
  Y=(1,1,3,1,0),\qquad X_{\rm ch}=(1,3,1,1,0).
\]
En un par sin fase la unidad fija tiene \(x=y=1/2\);
con fase no trivial se toman \(1/2,3/2\) en el orden
que fija \(x-y=\ell_i v_i\bmod3\).
Ambos pesos son \(1/2\) y las cargas son uno.
La fase \(J\) representa el flujo relativo del módulo
izquierdo: un flujo entero \(-1\) resta \(\ell_i\)
a cada \(x_i\) pero deja los \(y_i\) fijos. El operador
izquierdo de 27 que se obtiene tiene
\[
  X_0=(-3,-1,-3,-3,-2),\qquad (h_L,q_L)=(1,-2).
\]
La pérdida de un peso \(1/2\) del vector Spin(10) compensa
el aumento del peso interno por ese flujo: aquí se usa
el vacío de Spin(10), como en el canal físico de Hesse.
No se identifica esta pata de referencia con un singlete
de \(E_6\).

## 2. Cota de peso y tres reemplazos físicos

Con la misma fase relativa \(rJ^{-1}\) y el mismo \(Y\),
las condiciones de red fijan, antes de proyectar,
\[
  X_i=Y_i+2\ell_i(v_i-1)\pmod 6,\qquad
  X\equiv(3,5,3,3,4)\pmod6 .
\]
El peso izquierdo del vector de momentos es
\[
 h_L^{(0)}=\sum_i\left(\frac{X_i^2}{24\ell_i}
                 +\frac{\ell_i-1/\ell_i}{24}\right)
           \ \ge\ \frac{12+(9+9+1+9)+2(4)}{48}=1 .
\]
La igualdad obliga a \(X=(\pm3,-1,\pm3,\pm3,-2)\).
Para que \(q_L=\sum_i X_i/6=0\) exactamente dos de los
tres signos deben ser positivos. Las tres soluciones son,
por tanto,
\[
   (-3,-1,3,3,-2),\qquad (3,-1,-3,3,-2),\qquad
   (3,-1,3,-3,-2).
\]
Ya agotan el peso uno, así que **no hay peso disponible
para ningún oscilador positivo**.
No se requiere un cálculo de una amplitud para excluir
el oscilador \(1/6\) en esta imagen de \(r\) en Fermat.

Los tres vectores pasan también las proyecciones.
Cada uno se obtiene del estado físico de referencia
aplicando \(G_0^+\) Ramond de la cubierta en dos de los
tres pares con \(X=-3\). En ese bosón libre \(G_0^+\)
manda \(x=-3/2\) a \(x=3/2\) sin cambiar el peso;
el coeficiente de OPE de las dos exponenciales es no
nulo. La fase cúbica temporal no cambia al sumar tres
al momento, y la proyección por \(A\) recibe dos signos
impares compensados, uno por cada par cambiado. La
paridad izquierda total sigue par y el vacío de
Spin(10) se conserva. Los nuevos \(q_L=0\) y la
ausencia de excitaciones del bosón U(1) diagonal no
dan polos con las corrientes de extensión de \(E_6\).
Son singletes genuinos y primarios de peso uno:
en la misma torsión no existe un estado de peso cero
al que puedan bajar. El medio flujo **derecho**
vuelve a dar la pata fermiónica. La construcción
no obliga a que uno de estos tres singletes sea
el límite de la rama concreta de Hesse.

Más generalmente, dentro de un módulo de Fermat
con los momentos derechos y las fases espaciales
fijados, desplazar un \(x_i\) por \(3n\) cambia su
peso en \(n x_i/\ell_i+3n^2/(2\ell_i)\);
es un semientero tanto para \(\ell_i=1\) y \(x_i\)
entero como para \(\ell_i=2\) y \(x_i\) semientero.
Un cambio de módulo sí puede cambiar el origen de
la graduación, pero no es el descenso de un
oscilador dentro del mismo módulo.

## 3. Fase espejo de los tres reemplazos

Para \(A\) espacial, el carácter de una fase temporal
positiva \(a\) es el producto de los caracteres semilla
sobre las cinco cubiertas:
\(\exp[-2\pi i\sum_i a_i(x_i+y_i)/3]\). La fase
espacial sobre cada cubierta es \(\ell_i v_i\); así
la reflexión de \(y\) intercambia el rótulo de fase y
el carácter ciclo por ciclo. La ortogonalidad se
expresa con la forma ponderada por \(\ell_i\) en el
espacio positivo, como en la
[comparación de fases planas](MIXED-SIX-GEPNER-MIRROR.md).
Los tres vectores dan el mismo rótulo nuevo del
representante NS, \((x+y)\bmod3=(2,0,0,2,2)\).
Dividiendo por la longitud de cada ciclo módulo tres,
los exponentes en nueve coordenadas son
\[
     (1,0,0;\,1,0,0;\,1,1,2)\quad\text{con }A .
\]
Los multiplicadores de los tres toros en la cámara
geométrica son entonces \((\omega,\omega,\omega)\).
Dentro de esta **misma** convención de reflexión NS,
la pata quiral \(X_{\rm ch}\) tiene rótulo de fase
\((x_{\rm ch}+y)\bmod3=(1,2,2,1,0)\) por cubiertas.
Los dos vectores de nueve exponentes difieren
exactamente por \(J^{-1}\), que desaparece al
proyectivizar. Por tanto el cambio físico de
momentos no fuerza un canal geométrico distinto
para esta pata. No se debe comparar el rótulo
NS de este cálculo directamente con el de la
[clase protegida del anillo](MIXED-SIX-GEPNER-MARKED-MIRROR.md):
allí se cambia también la imagen de flujo y se
usa la convención del intercambio fase–monomio.
Ninguna de estas coincidencias sustituye un
mapa del vértice o de su Yukawa.

**Alcance.** En esta imagen de \(r\) queda separado
el papel del oscilador de Hesse del papel de los
momentos en Fermat. Falta calcular qué combinación
de los tres singletes, si alguna, conecta con el
acoplamiento de partida, y calcular el Yukawa
con las otras dos patas. No es una obstrucción
a todos los acoplamientos de Fermat ni una prueba
de cuatro dimensiones intrínsecas.

**Prueba reproducible:** PYTHONPATH=tests python -m unittest
test_mixed_six_gepner_fermat_r.
