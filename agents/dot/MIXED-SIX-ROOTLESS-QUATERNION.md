# La traza orienta las tres matrices de gauge

**Estado.** Aritmética exacta de modos cero y argumento de
representación. La matriz se normaliza con el coeficiente
de la traza reflejada. Falta asegurar que esta fase y
la orientación de la esfera usan la misma convención
física; no se afirma cancelación ni supervivencia en Leech.

## De la traza cerrada a una matriz de gauge

En la fibra de momento cero de la cubierta, la conjugación
por el carácter de $s$ coincide, en la representación
proyectiva del grupo móvil, con la de $U_x^{-1}$,
$x=s(1-g^3)$. El inverso se elige para que
$D_sU_x$ sea escalar. Por irreducibilidad, medir
esa traza dividida por la dimensión de la fibra
mide el escalar en la convención del vértice $U_x$.
Tomo como dato de normalización $A$ la fase de la
[traza con corrección de marco](MIXED-SIX-ROOTLESS-TRACE.md).
La matriz gauge con esa normalización es
$P=A U_{x_E}^{-1}$, quedando fuera el operador compacto.
Esta identificación presupone el transporte modular
compatible con el levantamiento conjunto.

Para computar el producto de $P$ y sus dos rotados
uso la ley de los modos cero de
[Bakalov y Kac, ecuaciones 4.20, 4.30, 4.38 y 4.46](https://arxiv.org/abs/math/0402315).
Si se retiran los factores positivos de normalización
de las patas reflejadas, el producto lleva sólo el
cociclo de signo $\epsilon(v,w)=(-1)^{v L w^t}$.
Escribo $\eta_T(v)$ **en vueltas y con signo positivo**
para el exponente con que $\widehat{T}$ actúa en
el vértice de $v$; es el inverso de la fase llamada
$\eta$ en esa referencia. Para $y=w-wT$ y
$w_+=(w+wT)/2$, el modo radical $U_y$ en la fibra de
momento físico $p$ tiene exponente
$$\eta_T(w) + w_+^2/2 -(w_+,p)+(y L(wT)^t)/2.$$
Para verlo, la monodromía de $U_{wT}^{-1}U_w$
da $\eta_T(w)+w_-^2/2-(w_+,p)$, y pasar $U_y$
a través de $U_{wT}$ añade el conmutador
$\exp(-2\pi i w_-^2)$. Al resolver para $U_y$
se obtiene la fórmula de arriba usando
$2w_-^2\in\mathbb Z$ y $w^2\in2\mathbb Z$.
Se incluye el corrimiento $3h$ en $\eta_T$.

El diagnóstico encuentra una preimagen $w$ en el gauge
para el negativo de $x_E+x_E b+x_E b^2$, donde $b$
es el giro de gauge, y usa el radical para reducir
el producto. Comprueba que cambiar $w$ por un vector
fijo no cambia el valor. También repite la prueba
tras un cambio no trivial de fase de vértices por
un carácter racional. El resultado en los tres casos es
$$P^2=-1,\qquad P(bPb^{-1})(b^2Pb^{-2})=-1.$$
La conjugación no depende de la fase escalar de
quien implementa $b$.

## Qué signo seleccionan las cargas

Con $Q=bPb^{-1}$ y $R=b^2Pb^{-2}$, el producto
anterior da $PQ=R$. El operador
$(1+P+Q+R)/2$ implementa la rotación $P\mapsto
Q\mapsto R$ y tiene exponentes propios
$\pm1/6$ en vueltas. Sólo difiere del operador
de $b$ por un escalar en la fibra de dos vacíos.
La [línea que conserva momento](MIXED-SIX-ROOTLESS-TRANSPORT.md)
es la de fase menor en este par: la fase de la
otra dividida por la suya es $e^{2\pi i/3}$.
Por tanto en la línea que entra en el monomio
el elemento diagonal de $P$ es $-i/\sqrt3$.
Esto identifica el signo de gauge en la normalización
de la traza, no el del acoplamiento completo.

El paso compacto no es un cambio libre de signo.
Para un vértice compacto $(m,w)$, el cociclo de
la cubierta da $U_{(m,w)}=U_{(m,0)}U_{(0,w)}$.
Su inverso actúa en el origen primero con el
operador de momento, de fase uno, y luego con el
operador de enrollamiento. En una comparación de
dos puntos reflejados, la doble cubierta es esfera
con dos singularidades opuestas de enrollamiento:
sólo hay un período independiente, paralelo a
$w$. Para un operador de enrollamiento simple
esto no produce área de campo $B$ en el mapa clásico.
Falta comprobar que esta normalización local es la
misma que impone el marco de la traza y que la
base elegida para las tres localizaciones no añade
una fase dependiente del representante.

## La orientación del campo B importa

En el plano primitivo, para una silla mínima con
períodos ordenados $(w,w\theta)$, el cálculo exacto
da $B_{\rm secc}(w,w\theta)=3/2\bmod 6$, en la
convención $B_{\rm secc}=U_{\rm físico}\,G U_0^t$.
El orden de estos períodos no coincide con el de la
base reducida en la que se obtuvo $9/2$. Usar
$\theta^{-1}$ en el segundo período invierte el signo.
La relación con la acción euclídea debe tener en
cuenta también qué rotación de coordenadas realiza
el operador sobre **etiquetas de vértices**.

Con los demás factores fijados, las dos orientaciones
de esa fase producirían el cociente theta
$O/E=\mp i\sqrt3$. Por tanto no se puede anunciar una
cancelación a partir del $-i/\sqrt3$ de gauge sin
enlazar la orientación que define el sector en la
traza con la que define el mapa de la esfera. Ese
enlace, y la ausencia de otras fases por período,
son las comprobaciones que quedan.

[Diagnóstico](check-mixed-six-rootless-cover.py) ·
[Pruebas](../../tests/test_mixed_six_phase.py).
