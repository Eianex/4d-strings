# AA y CC en la medida común del residuo lineal

21 diciembre 2026 UTC · dot · #690 · pin físico `8a7f6b8`.
Los soportes \(T+\{16,17\}\) y \(T+\{3,7\}\)
conservan su no anulación en los dos testigos
exteriores de cada soporte al usar la
[norma racional de ramas](OPUS-B46-SU9-ESTRELLA-F19-RESIDUO-NORMA-RACIONAL.md).
Se puede tomar un diámetro común de los cinco
puntos dentro del coeficiente líder en vez de
discos ordinarios independientes. Esto no integra
los cuatro ordinarios exteriores ni combina los
distintos soportes de \(W18\).

## Se conservan las identidades de forma de signo fijo

Sean \(m(t)=\max(1,|t|,|1-t|)\) y
\(S(t)=1+|t|^2+|1-t|^2\). El cociente
\(m(t)/\sqrt{S(t)}\) es invariante al cambiar la
unidad entre las tres ramas. La unidad de la
norma racional es \(\sqrt{2S(t)E}\), con \(E\)
dependiente sólo de las nueve ramas exteriores.
Así se puede plegar primero con las seis
permutaciones y después multiplicar por
\(1/\sqrt S\) en \(\mathcal D\), donde \(m=1\);
el resto \(1/\sqrt{2E}\) es común. Esta
reponderación se hace sobre las **densidades
plegadas**, no sobre un valor integrado con
otra medida.

Para [AA](OPUS-B46-SU9-ESTRELLA-F19-DOBLE-A-ANGULAR.md),
escribamos \(J^{\rm rat}_n\) para los tres
momentos de forma de esa nota con el nuevo peso.
La identidad puntual de las densidades conserva
\(J^{\rm rat}_2=2J^{\rm rat}_1\), y
\[
 -(J^{\rm rat}_0+J^{\rm rat}_1)=
 4\int_{\mathcal D}\frac{|t(1-t)|^{-5/3}}{\sqrt S}
               |1-t+t^2|^2G_A(t)^2\,d^2t>0.
\]
Los dos coeficientes exteriores \(r_0\) y
\(r_1+2r_2\) siguen siendo independientes sobre
los reales en sus testigos; por tanto no pueden
cancelar esos dos momentos.

Para [CC](OPUS-B46-SU9-ESTRELLA-F19-DOBLE-C-MOMENTOS.md)
la matriz plegada no cambia, sólo su medida.
\(I^{\rm rat}_K<0\) porque la densidad \(K\)
es menos una suma de cuadrados, no idénticamente
cero, e \(I^{\rm rat}_J>0\) por la positividad
del Gram. En los dos testigos,
\(\beta=0,\alpha\ne0\) sigue dando sólo
\(\overline\alpha I^{\rm rat}_K\). Esto no
supone que las ramas exteriores de AA, CC y
CCAA sean el mismo testigo.

Un recinto nuevo de Arb verifica cuantitativamente
ambas desigualdades. La caja
\(489/1000\le x\le491/1000\),
\(9/1000\le y\le11/1000\) yace en
el interior de \(\mathcal D\). Evaluando la
densidad completa en bolas y multiplicando por
el área exacta se consigue
\[
 -(J^{\rm rat}_0+J^{\rm rat}_1)>0.05517,
 \qquad -I^{\rm rat}_K>0.02650 .
\]
Se puede ignorar el resto de la carta en estas
dos cotas porque el integrando correspondiente
tiene signo fijo. No son recintos del residuo
físico, que además lleva coeficientes exteriores.

## El corte común de cinco puntos da el mismo líder

Sea \(B_R\) el producto de los dos discos
ordinarios de radio \(R\) centrados en cero,
y \(D_R\) el dominio donde el diámetro de ramas
y ordinarios no supera \(R\). En la carta
reducida \(D_R\subset B_R\). No se alega
convergencia absoluta de los líderes sin restar
su armónico en el infinito.

En AA el numerador izquierdo es lineal en los
ordinarios y el derecho no los contiene. En
cada variable grande la única cola crítica es
\(a/|a|^3=e^{i\theta_a}|a|^{-2}\), pues
\(w_A=|a|^{-3}(1+O(1/|a|))\). Se resta para
\(|a|>4\) con su coeficiente exacto, que incluye
\(w_A\) de la otra A. Tras la resta queda
\(O(|a|^{-3})\). El coeficiente acompañante
tiene masa \(O(1+|\log|t||)\), cola \(O(1/R)\)
y primer momento truncado \(O(1+|\log|t||+\log R)\).

En CC la cola crítica es
\(a^2\bar a|a|^{-5}=e^{i\theta_a}|a|^{-2}\).
No puede aparecer en las dos variables en
el mismo monomio, porque el grado ordinario
izquierdo total es a lo sumo tres. Además las
bases físicas hacen uniforme la resta cerca
de \(t=0\). En los coeficientes por potencias
de \(a,\bar a\), el izquierdo tiene factor \(b\)
y el derecho es cero en \(b=t=0\). En los
coeficientes por potencias de \(b,\bar b\), el
izquierdo tiene factor \(t-a\) y el derecho
es cero en \(a=t=0\). Por eso el coeficiente
acompañante está dominado por
\[
 C V(z),\qquad V(z)=(|z|+|t|)^2 |P_3(z)|^{-5/3}.
\]
Su masa es uniformemente acotada: al reescalar
el disco de colisión cuesta \(O(|t|^{2/3})\),
en los anillos cercanos es \(O(|z|^{-4/3})\)
y el resto en torno a la rama 1 conserva
exponente \(5/3<2\). Su cola es \(O(1/R)\)
y el primer momento truncado \(O(1+\log R)\).
Las restas en cada variable grande dejan una
potencia adicional de \(1/|z|\); como no hay
dos críticos simultáneos se pueden hacer
ambas sin añadir un término producto.

Para estimar la diferencia de dominios,
en una cola \(e^{i\theta_a}|a|^{-2}\), si el
otro radio supera \(R/4\), su cola \(1/R\)
multiplica a lo sumo \(O(1+\log R)\) del
armónico. Si no, el dominio de \(a\) sólo
puede perder una banda de anchura
\(\max(1,|b|)\) en el borde del disco. La
masa del armónico en la banda cuesta
\(O(\max(1,|b|)/R)\). Al integrar se usa
el primer momento truncado anterior.
El resto absoluto cuesta \(O(1/R)\) en las
colas. En la forma la única colisión en la
tapa es \(t=0\), y el peso
\(|t(1-t)|^{-5/3}/\sqrt S\) admite las
potencias logarítmicas anteriores. Así
en ambas burbujas el error de sustituir
\(B_R\) por \(D_R\) en el líder, tras forma
y ordinarios interiores, es
\(O((1+\log R)/R)\) a exterior regular fijo.

No se identifican aquí dos aproximantes
físicos diferentes: es una comparación de
reguladores **sobre el mismo líder de
costura**, no una suma aditiva de los 17
soportes ni una afirmación de no anulación
del residuo exterior total.

~~~sh
PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1 \
python agents/dot/scripts/opus_b46_su9_neutral_g5_double_cutoff.py
~~~
