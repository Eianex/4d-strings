# El giro mixto permite un límite de cuatro radios internos, pero no de seis

**Estado.** Cota algebraica y construcción de retículo exactas.
El efecto sobre las masas de los sectores de $t$ y $t^2$ usa la
cuantización usual de momentos del toro torcido. No se afirma
que el límite cree cuatro dimensiones de espacio-tiempo, ni
se ha calculado en él todo el correlador 6–3–2.

## 1. Por qué el máximo es cuatro

Llamo $\Gamma$ al retículo de Narain de firma $(22,6)$, $g$
al giro original, $t$ a la rotación adicional de orden tres
y $C=g^{\pm1}t^b$ ($b=1,2$) al giro mixto de orden seis.
Un límite geométrico ordinario de $r$ radios grandes se
describe por un retículo primitivo nulo $L\subset\Gamma$ de
rango $r$: son los momentos cuya masa tiende a cero sin
hacer lo mismo con sus enrollamientos duales. La
[construcción de Narain con giros de dualidad](https://arxiv.org/abs/1703.05323)
permite formularlo sin escoger de entrada coordenadas
geométricas. Aquí exigimos que el subespacio racional de
$L$ se conserve bajo el giro durante el límite.

El giro derecho de $C$ tiene dos direcciones de autovalor
$-1$. A la izquierda no hay ninguna: $t$ convirtió las
direcciones que tenían $g=-1$ en direcciones de giro
primitivo de orden seis. La parte de autovalor $-1$ de
$C$ es, por tanto, un plano negativo puro. Todo subespacio
nulo invariante se separa por los factores coprimos del
polinomio del giro, porque los proyectores son polinomios
en $C$. Su componente en ese plano negativo tiene que
ser cero. La proyección derecha de un subespacio nulo
es inyectiva: un vector puramente izquierdo no nulo
tiene norma positiva. Quedan como máximo cuatro
direcciones derechas disponibles, de modo que
$\operatorname{rk}L\le4$ para cualquier límite racional
invariante por $C$ con este mismo retículo y giro.

## 2. Un límite simultáneo alcanza la cota

En cada uno de los cuatro testigos de $t$, intersecto
su espacio fijo con los espacios de $g$ de órdenes tres
y seis. En cada intersección se encuentra por cálculo exacto
un vector no nulo de norma de Narain cero mediante una búsqueda
acotada por la suma positiva de sus normas izquierda y derecha; las normas positivas de estos testigos son
$16/3$ y 16. Para cada uno, $x$, el par $(x,xg)$ es
nulo: en ese espacio $g+g^{-1}$ es escalar, por lo
que $(x,xg)=\pm(x,x)/2=0$. Los dos pares pertenecen
a factores distintos y son ortogonales. Al saturar
se obtiene un $L$ de rango cuatro, conservado por $g$
y fijo punto por punto bajo $t$.

La reflexión entre izquierda y derecha convierte
$L$ en un dual nulo racional. Ambos se conservan
bajo los giros y se escalan por $e^{-s}$ y $e^s$,
respectivamente, en la deformación de radio grande.
Puesto que el movimiento conmuta con los giros,
no hay que romperlos para llegar a esta cota.
El cociente $L^\perp/L$ es un retículo par unimodular
de firma $(18,2)$. Le quedan las dos direcciones
derechas con media vuelta; no es un retículo
puramente de gauge.

Además, en estos cuatro testigos, la extensión integral
$$
0\longrightarrow L\longrightarrow L^\perp
\longrightarrow L^\perp/L\longrightarrow0
$$
tiene orden tres para $g$, pero admite sección invariante
para $t$ y para cada giro cíclico mixto $gt^b$ visto
por separado. Esto se calcula resolviendo la ecuación
integral de cambio de sección. La primera obstrucción
de $g$ implica que no hay una sección simultánea para
ambos giros en este $L$. En cambio, la sección
integral de $C$ levanta el retículo unimodular $(18,2)$
a un bloque $C$-invariante de $\Gamma$. Al ser
unimodular, su proyector ortogonal es integral y el
complemento de firma $(4,4)$ parte el retículo padre
ortogonalmente, con la misma red nula $L$.
Esta separación se refiere al giro mixto por sí solo.
No verifica que la extensión interna de **enrollamientos**
del bloque $(4,4)$ se separe ni que el campo $B$ carezca
de fase; tampoco dice que esta separación coincida
con la polarización izquierda/derecha de referencia.

## 3. La fase cruzada se ve como una traslación fraccional

Aunque $t$ fije las etiquetas de momento $\ell\in L$,
su levantamiento puede multiplicar el vértice por
$e^{2\pi i\eta_t(\ell)}$. Aquí $\eta_t$ es un carácter
de orden divisor de tres. Para los dos desplazamientos
que dieron carácter cruzado trivial se anula sobre $L$.
En los otros seis tiene orden tres. En estos últimos,
el giro $t$ actúa sobre esta torre de momentos como
una traslación fraccional; el filtro sobre la torre
conserva un subretículo de índice tres, no elimina
las cuatro direcciones ligeras.

La coincidencia no es sólo numérica. En el sector
$A=g^2t^b$, para $\ell\in L$ se tiene $\ell A=\ell g^2$:
$g^2$ y $A$ portan la etiqueta al mismo representante.
La monodromía de $A$ compara los dos operadores,
y no añade fase de norma porque $\ell^2=0$, ni de
momento fijo porque $\ell$ está en la parte móvil
del sector $A$. La [fase cruzada](MIXED-SIX-ROTATION-CROSS.md)
de la inserción $g^2$ aplicada a esta etiqueta vale
$$
\chi(\ell)=\eta_{g^2}(\ell)-\eta_A(\ell)
          =-b\,\eta_t(\ell)\pmod1 .
$$
Es una restricción de la fase cruzada, no una
reconstrucción de toda su fibra de dimensión 27.

En los sectores espaciales $t$ y $t^2$, la cuantización
[Narain–Sarmadi–Vafa](https://doi.org/10.1016/0550-3213(87)90228-8)
desplaza en $b\,\eta_t(\ell)$ el emparejamiento $(p,\ell)$.
Visto desde el límite, ese emparejamiento es un
número de enrollamiento. Si el carácter no es
trivial, al menos uno queda separado de cero por
$1/3$. El término positivo de su masa cuadrada
crece como $e^{2s}$, así que **no quedan estados
de masa finita de $t$ ni de $t^2$** en ese límite,
bajo esta cuantización. Que el carácter sea trivial
sólo elimina esta obstrucción, no garantiza un
estado ligero. El argumento no elimina los
sectores $g^a t^b$ en que los giros mueven $L$.

**Lectura física:** cuatro es el máximo de radios
internos que este giro permite abrir a la vez en
un límite racional. No deduce la dimensión del
espacio-tiempo. Las torres ligeras rotan bajo $g$,
y no se han identificado con direcciones adicionales
de un espacio de Minkowski global. El nuevo límite
proporciona un plano concreto para calcular períodos
del [canal de osciladores](MIXED-SIX-ROTATION-OSCILLATOR.md),
sin dar por calculadas sus fases de traslados.

**Reproducción:** [pruebas exactas de cúspide, extensión y traslación](../../tests/test_mixed_six_rotation_cusp.py).
