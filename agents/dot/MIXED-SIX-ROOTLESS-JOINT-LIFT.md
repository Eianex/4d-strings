# La traslación dual y el Wilson deben levantarse juntos

**Estado.** Aritmética exacta en la cubierta de Leech y
deducción algebraica sobre la ambigüedad de torsión mixta.
No se ha calculado la fase del correlador.

## El cuatro-grupo que transporta los puntos

Sea $D$ el grupo de 48 traslaciones de cubierta, con
la acción inducida $r$ del giro. En la parte de exponente
dos, $r$ tiene orden tres. El núcleo $J$ de $1+r+r^2$
en esa parte tiene cuatro elementos: $r$ permuta
cíclicamente los tres no nulos. Mediante su acción sobre
el origen en el sector $g^3$, $J$ corresponde
biyectivamente a las etiquetas de $P/2P$. El grupo que
actúa en estas cuatro etiquetas combina el cuatro-grupo
y el giro de orden tres: es el grupo alternante $A_4$.

En el sistema de coordenadas del
[diagnóstico](check-mixed-six-rootless-cover.py),
si $a,b$ generan $P$, los caracteres duales de los
representantes de $a,b,a+b$ toman sobre $(a,b)$,
en vueltas, los valores
$(1/2,1/2)$, $(0,1/2)$ y $(1/2,0)$.
Son triviales sobre $2P$ y no sobre $P$: en cada
caso evalúan a $1/2$ sobre su **propia** etiqueta.
Esto comprueba la constancia por etiqueta para ese
carácter de enrollamiento. No prueba que todo el
cociclo geométrico y de gauge se reduzca a él; sobre
el origen de tales fases véase
[Sharpe, Discrete torsion and shift orbifolds](https://arxiv.org/abs/hep-th/0302152).

## Las dos piezas tienen el mismo conmutador no trivial

Tomo un representante integral $s$ de una traslación de
$J$ en el retículo de base y $x=s(1-g^3)$. Se comprueba
que $x$ pertenece también al retículo de cubierta.
Allí lo descompongo como $x_C+x_E$, compacto y gauge.
Para los tres representantes no triviales resulta
$x_C^2=x_E^2=2\bmod4$ y $x^2=0\bmod4$.
Para dos clases no triviales distintas, tanto
$(x_C,y_C)$ como $(x_E,y_E)$ son impares.
En el sector reflejado, el conmutador torcido restringido
al subespacio móvil es $(-1)^{(x,y)}$. Así, los
operadores compactos anticonmutan por separado y los de
gauge también; los productos sí conmutan. Es el resultado
esperado de que $x\in(1-g^3)\Gamma$ pertenezca al radical
del conmutador en la base. No se puede normalizar el
transporte usando sólo las matrices de Pauli de gauge.

## Un cambio de torsión mixta no arregla esa fase

Considérese la diferencia entre dos levantamientos
proyectivos que conservan las restricciones a $D$ y
a $\langle g\rangle$. Tras elegir secciones con
esas restricciones iguales, queda un carácter $\chi$
de $D$ que mide la diferencia de la relación
$\widehat g\widehat d\widehat g^{-1}$ frente a
$\widehat{r(d)}$. Es un carácter porque la multiplicación
entre dos elementos de $D$ no cambió. Tras elevar a
tres la relación, el cambio en el conmutador de $g^3$
con $d\in J$ es
$\chi(d)\chi(rd)\chi(r^2d)=\chi((1+r+r^2)d)=1$.
Para esa pareja de elementos que conmutan, redefinir
operadores por escalares tampoco cambia el conmutador.

Esto no fija la fase absoluta de una silla. Sí impide
ajustarla a voluntad cambiando solamente esa torsión
mixta. Para terminar el cálculo hay que comparar el
operador real de traslación compacta y el de gauge
en la misma convención con el levantamiento de la base,
y después con el peso topológico de la silla. El
[criterio theta](MIXED-SIX-ROOTLESS-TRANSPORT.md)
sigue condicionado a esa comparación.

## Los representantes tienen una parte fija que no se puede borrar

Para una clase de $J$ no trivial, pongo $s_+=s(1+g^3)/2$.
La forma normal de Hermite de la imagen de $1+g^3$
en el retículo común da que $2s_+$ **no** pertenece
a esa imagen. Por tanto no se puede elegir un
representante puramente móvil cambiándolo por un vector
del retículo común. En los tres representantes del
diagnóstico, $s_+^2=1\bmod4$. Además ni $x_C$ ni $x_E$
pertenecen por separado al retículo de base, aunque
sí pertenecen a la cubierta y su suma pertenece a ambos.

Esto descarta dos atajos para calcular la fase: usar
una reflexión pura sobre el operador de $s$ o deducir
los signos separados de un operador de la base. Una
comparación por traza debe retener la parte fija:
una inserción de $V_{-x}$ en la traza con $g^3$ y
una traslación de cubierta compensa el cambio de
momento, $x=s(1-g^3)$. Esa traza puede distinguir
fases que no ve una traza sin inserción, que vale
cero si la traslación permuta los componentes sin
dejar ninguno fijo. Esta última vía es una propuesta
para calcular la fase, no una evaluación de la traza.
Como referencia metodológica, las funciones de un punto
del caso holomorfo con reflexión se calculan en
[1-Point Functions for Z₂-Orbifolds of Lattice VOAs](https://sigma-journal.com/2026/048/);
ese resultado no sustituye el cálculo Narain con corrimientos.
