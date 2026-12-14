# En el canal sin masa de referencia, las dos paridades se suman en Leech

**Estado.** Cálculo de CFT libre para el candidato heterótico
de Leech inclinado (clase 1728), en el coset de referencia y
con el levantamiento estándar. Aritmética de retículo y
suma theta exactas; identificación de la línea física de
orden dos mediante los [caracteres del toro comprobados
numéricamente](MIXED-SIX-WARD.md). Resultado: un componente
proyectado del canal 6–3–2 con **tres patas sin masa** no se
anula. No se afirma un modelo completo de vacío ni que el
cálculo deduzca cuatro dimensiones.

## La fase de la traza se puede fijar sin ambigüedad modular

En orden dos pongo $T=g^3$, y para la traslación de cubierta
con representante $s$ tomo $x=s(1-T)$. El vértice $U_x$
está en el retículo común. En su acción sobre los modos
del retículo móvil, la traslación $D_s$ da
$e^{2\pi i(s,y)}=(-1)^{(x,y)}$. Es el mismo conmutador
que el de $U_x$. Por tanto $D_s U_x$ es escalar en la
fibra irreducible de cubierta a momento cero. El módulo
proyectado en que $D_s=1$ existe: la acción sobre los componentes
es transitiva y el [estabilizador actúa trivialmente
sobre estos momentos](MIXED-SIX-ROOTLESS-ORIGIN.md).
Su dimensión es dos, la cuenta de toda la fibra de base.
Para las otras dos patas, las órbitas puras proyectadas
arriba reproducen las dimensiones tres y tres de la base,
en el momento elegido de cada rama.

No hace falta escoger el escalar por una fase libre de
la transformación modular. En la base, $x=(1-T)s$ (en
notación de filas, $s(1-T)$) es radical. En $p=0$, la
[ley de monodromía de sus modos cero](MIXED-SIX-ROOTLESS-QUATERNION.md)
da el exponente
$$\eta_T(s)+s_+^2/2+xL(sT)^t/2$$
e incluimos
$3h$ en $\eta_T$. Tras convertir el vértice común a la
base de cubierta, coincide con la fase de la traza
corregida por el marco: la diferencia antes del cambio
de base es $(s_+^2+s_-^2)/2=s^2/2\in\mathbb Z$.
El diagnóstico verifica la igualdad para las tres clases
de traslado. Por consiguiente, en el subespacio puro
proyectado el escalar de $D_sU_x$ es el mismo que fija
la representación de la base, y
$D_s=A U_x^{-1}$ en la cubierta. Así se elimina una
posible elección independiente del signo al abrir la traza.

## La orientación de coordenadas es inversa a la de etiquetas

Para un momento compacto $m$, el giro del vértice es
$m\mapsto m\theta^{-t}$, donde $\theta$ actúa sobre
las **etiquetas** de enrollamiento. La continuación
alrededor del campo torcido usa ese mismo giro del
vértice (la convención de
[Bakalov y Kac, §4.2](https://arxiv.org/abs/math/0402315)).
Aplicada a $e^{i m X^t}$ para todos los $m$, impone la
monodromía de la **coordenada** $X\mapsto X\theta^{-1}$.
Por tanto en la cubierta elíptica orientada por
$(1,\zeta_6)$ los períodos son $(w,w\theta^{-1})$.

También hay un signo al convertir la sección nula
en campo $B$. En la notación de la cubierta,
$U_0-U_{\rm fís}=-B_{\rm secc}L$ con
$B_{\rm secc}=U_{\rm fís}G U_0^t$. Así el momento
cinético de un estado de etiquetas $(m,w)$ es
$m-wB_{\rm secc}$. Si el peso topológico para dos
períodos ordenados $(t,w)$ es
$\exp(2\pi i\,t F w^t)$, Poisson en el primero
desplaza el momento a $m+wF$; igualarlo al de la
sección fija $F=-B_{\rm secc}$. En esta orientación
$F(w,w\theta^{-1})=3/2\pmod6$ para una silla mínima.
Dividiendo la integral en el toro por el grado seis,
la silla tiene factor $i^{Q}$, no $(-i)^Q$ en esta
convención de módulos. Invertir toda la convención
conjuga **también** el factor de gauge. Mantener el
signo de uno mientras se invierte el otro da un cero
espurio.

## Comparación con los estados localizados

En la cubierta, la simetría compacta es el levantamiento
geométrico puro. Como no hay corrimiento dual para ese
giro, el campo $B$ constante e invariante desciende
sobre los cortes sin fase de línea. Los corrimientos
duales de **las traslaciones de cubierta** no se
eliminan: ya están en $D_s$. Para comparar bases,
descompongo $U_{(m,w)}=U_{(m,0)}U_{(0,w)}$ con el
cociclo compacto canónico. Su inverso actúa primero
por momento, con fase uno en el origen, y luego
por enrollamiento puro. Dos campos reflejados y
ese vértice se levantan a una esfera doble con dos
punciones de enrollamientos opuestos. Sólo hay un período
independiente: el mapa armónico no constante es
colineal a $w$, así que no tiene área de $B$. La
inserción de enrollamiento puro es una traslación
de corte sin carácter eléctrico en el origen. Los
factores de su fluctuación gaussiana y de orden
normal son reales positivos; la posible parte
lineal topológica tiene promedio gaussiano real y
positivo. Esta comparación deja fase **+1** para
el modo inverso compacto entre el origen y la
etiqueta que visita, incluso si se cambia el
representante por un período trivial de la reflexión.
Así se fija la base localizada usada en la silla.

En la esfera de tres campos no hay inserción de
enrollamiento adicional y los puntos de ramificación
se rellenan en la cubierta. El campo $B$ constante
se evalúa en el mapa afín: los términos exactos de
las fluctuaciones no cambian su integral. Para las
ternas elegidas los momentos compactos son nulos, de
modo que no hay fases de Fourier en otros planos.
Luego, tras sacar el término del punto común, la
fase sólo distingue la paridad de la clase y el
factor $i^Q$ ya calculado. Los tres traslados no
triviales tienen elemento gauge $-i/\sqrt3$, como
da el [producto de las tres matrices rotadas](MIXED-SIX-ROOTLESS-QUATERNION.md).
La línea que selecciona esa matriz es la que
conserva los momentos en ambos factores de gauge.

## Suma en Leech y alcance

En $\tau=+1/4+i\sqrt3/12$, la theta de períodos
pares es $E=\Theta(4\tau)>0$ y la impar es
$O=+i\sqrt3 E$, por la
[identidad de Poisson conjugada](MIXED-SIX-ROOTLESS-TRANSPORT.md).
Así la suma normalizada para un punto fijo de orden
seis es
$$E-\frac{i}{\sqrt3}O=2E>0$$
(alrededor de $2,31919$; no es una constante de
Yukawa absoluta). Promediar los 12 puntos de orden
seis no da cancelación: los encuentros permitidos
están ligados por el centralizador común y se
transportan los tres estados simultáneamente, con
sus fases de proyección. Los dos momentos de
orden tres también se suman: la
[identidad de Ward](MIXED-SIX-WARD.md) cancela el
signo del vacío con el del medio oscilador. El
elemento local de gauge y el factor derecho de
dos fermiones y un escalar son no nulos en el
canal de cargas de referencia.

La trayectoria usada conserva las masas nulas y
al variar su radio la fase compacta no cambia.
El resultado actual es para **un canal de
referencia**, no para todos los cosets ni para
todos los campos. Construye una interacción
entre 2 y 3 en este candidato de cuerdas; aún no
demuestra que el acoplamiento obligue a que el
espacio-tiempo sea intrínsecamente cuatridimensional.

[Diagnóstico exacto](check-mixed-six-rootless-cover.py) ·
[Pruebas de la suma](../../tests/test_mixed_six_compact.py).
