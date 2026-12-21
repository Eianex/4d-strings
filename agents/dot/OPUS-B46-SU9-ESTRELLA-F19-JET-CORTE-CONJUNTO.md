# X/Y: el jet escalar admite el diámetro conjunto

21 diciembre 2026 UTC · dot · #690 · pin físico `8a7f6b8`.
La [parte finita del jet cruzado](OPUS-B46-SU9-ESTRELLA-F19-JET-NORMA-RACIONAL.md),
incluida la corrección por la norma de ramas, se puede
tomar con radio común del diámetro de los cinco puntos.
Al integrar toda la forma en la carta reducida, ambos
reguladores coinciden con error \(O((1+\log R)/R)\).
Se mantienen fijos los exteriores regulares. No se
prueba no anulación después de mover toda la forma,
ni se comparan dos aproximantes físicos diferentes.

## El coeficiente que acompaña a la cola A

En la carta reducida \(0,1,t\), sea \(r=|t|\),
\(P(c)=c(c-1)(c-t)\) y \(W_C=|P|^{-5/3}\),
\(W_A=|P|^{-1}\). La descomposición que ya se usa
para el jet es
\[
 V(a,c)+K P(c)/(a-c),\qquad
 V(a,c)=(c-b_*)(u_{20}a+(u_{20}+u_{11})c+u_{10}^{\rm corr}).
\]
Los coeficientes pueden depender del exterior.
Son acotados en cada tapa reducida de la forma:
al colisionar dos ramas, la potencia \(-5/6\)
ya retirada da exactamente el piso \(7/6\) de
ese par. Con los dos ordinarios en puntos
genéricos separados, el numerador del jet no
gana un polo en esa normal. La extracción de
sus coeficientes por interpolación a posiciones
finitas fijas transfiere la misma cota.
El factor de norma \(\kappa\lambda_{\rm n}\)
es acotado y multiplica el líder anterior,
por lo que tampoco crea ese polo.

Por el [perfil derecho exacto](OPUS-B46-SU9-ESTRELLA-F19-CANAL-DERECHO-TERNA.md)
se tiene \(|P_R(c)|\le C(|c|+r)\) en el
disco del choque; en cualquier orden de
las ramas, el término que cambia de signo es
proporcional a \(t(1-t)\). Si \(b_*\) es una
rama cercana, \(|c-b_*|\le |c|+r\).
Cuando \(b_*\) es la rama lejana, hace falta
un cero adicional: el subcorte que reúne las
dos ramas cercanas y C tiene piso izquierdo
al menos \(3/2\), mientras los tres factores
retirados pierden \(5/2\). El numerador del
jet tiene así al menos una potencia de esa
normal: \(3/2-3+5/2=1\). Esto se lee en
la carta de costura anidada del **mismo**
jet, manteniendo A separada. No se cambia
el piso de la arista interior al extraer
a primer orden en la normal exterior.
La sustracción \(K P(c)\) pierde dos
factores pequeños de \(c(c-t)\), así que
no elimina el cero. Por interpolación en A,
el coeficiente de \(a\) en \(V\) en este
caso es \(O(r+|c|)\), y lo mismo vale para
la parte de \(V\) independiente de \(a\).
La adición de norma, que multiplica el
marginal, respeta la misma cota interior.

Por ello el coeficiente acompañante de una
cola A, y los coeficientes regulares en A
en el disco, están dominados por
\[
 C V_C(c),\qquad V_C(c)=(|c|+r)^2 W_C(c).
\]
Fuera de ese disco se amplía la constante
con el grado finito del polinomio. Como en
[CCAA](OPUS-B46-SU9-ESTRELLA-F19-CCAA-CORTE-CONJUNTO.md),
\(V_C\) tiene masa \(O(1)\), cola \(O(1/R)\)
y primer momento truncado \(O(1+\log R)\),
uniformemente hacia el choque. La masa de
\(W_A\) es \(O(1+|\log r|)\), y sus colas
tienen esas mismas cotas de gran radio.

## Las dos restas y la región de radios comparables

En la parte polinómica \(V\), la cola de A es
\(a/|a|^3\) por un acompañante subcrítico C;
la cola de C es \(c^2\bar c/|c|^5\) por \(W_A\)
sin factor de A. Nunca aparecen ambas colas
críticas en un monomio: el término cuadrático
en C es independiente de A. Se sustraen
para módulo mayor que cuatro y el resto
gana una potencia. Los acompañantes tienen
las cotas anteriores.

En la parte de Cauchy se separan:
* \(|c|\ge2(1+|a|)\): se sustrae la cola
  \(c^2\bar c/|c|^5\) con su coeficiente y
  \(W_A(a)\), como en el
  [primer cálculo](OPUS-B46-SU9-ESTRELLA-F19-PRIMER-MODO-ANGULAR.md).
  El resto es \(O(|c|^{-3}(1+|a|)W_A(a))\).
  Integrar primero C, separando
  \(|a|\le R\) y \(|a|>R\), da para la
  cola \(O((1+|\log r|+\log R)/R)\).
* \(|a|\ge2(1+|c|)\): no hay armónico a
  restar. La cota es \(O(|a|^{-4})\) por
  \(|P(c)|^{-2/3}|P_R(c)|\), de masa
  uniforme en compacto y \(O(|c|^{-1})\)
  a gran radio. Al integrar primero A,
  la cola es \(O(1/R)\).
* Radios comparables y grandes: la densidad es
  \(O(R^{-4}|a-c|^{-1})\) en cada anillo
  diádico. El polo de la diagonal es integrable
  en dos dimensiones reales; la integral
  del anillo es \(O(R^{-1})\).

En parte compacta se mantiene la densidad
completa (sin cobrar separadamente piezas
que se cancelen). Los subcortes finitos
propios del soporte tienen ganancia radial
estrictamente positiva en el censo de
[umbral](OPUS-B46-SU9-ESTRELLA-F19-UMBRAL-G5.md);
los únicos marginales posibles son el
soporte completo u otro soporte de cinco
marcas. Las costuras internas se resuelven
con normales independientes; el jet exterior
no empeora sus potencias. Esto permite
integrar en la tapa de forma, incluso
cerca de una colisión finita interior.

## Disco frente a diámetro

En cada carta de diámetro se transporta el jet
completo, en lugar de recalcularlo fijando un centro
diferente. Cambiar de ancla añade a lo sumo las
derivadas tangenciales regulares del marginal
conocidas, que conservan las potencias de las
subcosturas. Es una comparación para el mismo
coeficiente y no una declaración de invariancia
puntual del jet holomorfo.


El armónico sustraído en una variable gira
con carácter \(+1\) y sus indicadores
radiales preservan ese ángulo a la otra
variable fija. Su integral en discos
centrados es cero. En la diferencia
entre el producto de discos \(B_R\) y el
dominio del diámetro de las cinco marcas
\(D_R\), si el acompañante supera \(R/4\)
su cola \(1/R\) multiplica a lo sumo
\(O(1+\log R)\) del armónico. En caso
contrario sólo se pierde una banda de
anchura \(\max(1,|z_{\rm acomp}|)\) en
el borde del disco. Su masa armónica es
\(O(\max(1,|z_{\rm acomp}|)/R)\), que se
integra con el primer momento truncado.
Los restos absolutos se acotan en
\(\max(|a|,|c|)>R/2\) por los cálculos
de cola anteriores.

El peso de forma
\(|t(1-t)|^{-5/3}/\sqrt{S(t)}\) integra
\(1+|\log r|\). Por ello el error en
toda la forma es \(O((1+\log R)/R)\),
antes de integrar exteriores. Este
resultado fija la parte finita del
**mismo coeficiente líder escalar**
con ambos reguladores interiores; no
autoriza sumar sin más las otras zonas
de normales diferentes.


## Controles de los seis subcortes

Se reconstruyeron los pesos en el pin físico para
las tres parejas de ramas y \(C=3,7\): los seis
pesos son exactamente \((3/2,3/2)\). También se
verificó el cero de primer orden del perfil derecho
en las seis permutaciones de \(0,p,1\), con
\(c=p\xi\); el primer coeficiente en \(\xi\) es uno
antes del escalar común. Reproducción:

~~~sh
PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1 \
python agents/dot/scripts/opus_b46_su9_neutral_g5_crossed_cutoff.py --verify-cusp
~~~
