# Orden 6: las dos cubiertas del Yukawa dan la misma familia theta

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** soluciones clásicas bosónicas y selección
de puntos fijos exactas para el representante geométrico
marcado. No es el tensor físico completo: faltan la
identificación de las ondas de las tres patas, sus
proyecciones y las contracciones cuánticas.

En el [dual geométrico](MIXED-SIX-GEPNER-GEOMETRIC-DUAL.md)
la terna \(q_rA,q_B,q_AA\) admite una cubierta de género
uno sobre los dos toros intercambiados y una de género
dos sobre el tercero. No necesitamos sumar mapas
arbitrarios del género dos: el giro de orden seis
selecciona un cociente elíptico concreto. La misma
red cuadrática cuenta los mapas en las dos cubiertas.
Usamos la separación usual de soluciones clásicas y
fluctuaciones en correladores de orbifold de
[Dixon, Friedan, Martinec y Shenker](https://doi.org/10.1016/0550-3213(87)90676-6).

## 1. Los dos toros intercambiados

Sea \(E_\omega=\mathbb C/\Lambda\), con
\(\Lambda=\mathbb Z[\omega]\),
\(\omega=e^{2\pi i/3}\), y \(\pi_3=1-\omega\).
Los dos campos se reúnen primero en una cubierta
doble de la esfera, ramificada sólo en \(r,A\).
En ella hay tres giros por \(\omega\): uno en
cada punto ramificado y uno en una de las dos
preimágenes de \(B\). El giro en la otra
preimagen de \(B\) es trivial. La cubierta
cíclica de grado tres de la esfera doble
es una curva elíptica con automorfismo de
multiplicación por \(\omega\), por lo que podemos
escribirla como \(E_\omega\) tras escoger origen
y unidad. Los tres puntos ramificados son
\(0,1/\pi_3,-1/\pi_3\) módulo \(\Lambda\);
la elección de cuál va segundo sólo fija el
signo que damos al rótulo.

Un mapa armónico de la cubierta a un toro plano
tiene la forma \(c u+d\bar u+f\). La equivariancia
bajo \(u\mapsto\omega u,\ z\mapsto\omega z\)
obliga a \(d=0\). Por periodicidad \(c\in\Lambda\)
y por el punto ramificado \(f\in E_\omega[\pi_3]\).
Denotando los valores de destino por
\(j_0,j_+,j_-\in\mathbb F_3\) en unidades de
\(1/\pi_3\), se obtiene
\[
  (j_0,j_+,j_-)=(j_0,j_0+c,j_0-c)\bmod\pi_3 .
\]
Hay nueve ternas permitidas, exactamente las
que suman cero: tres de puntos iguales y seis
de puntos distintos. La pendiente se suma en
la clase \(\kappa=j_+-j_0\) en
\(\Lambda/\pi_3\Lambda\). Hay mapa constante
sólo si \(\kappa=0\).

La acción de los **dos** campos originales es
la del campo único en la cubierta doble,
porque allí se han reunido las dos hojas.
Después de levantar a la cubierta cúbica hay
que dividir la acción por tres. Un mapa de
multiplicación por \(c\) en el toro de cubierta
tiene grado \(N(c)=c\bar c\). En la convención
en la que un mapa de grado uno sin cociente
pesa \(e^{2\pi i\rho'}\), el sumando en la
esfera original es
\[
                e^{2\pi i \rho' N(c)/3}.
\]
\(\rho'\) es el módulo de Kähler común a los
dos toros; su parte imaginaria es el área en
unidades de cuerda. No se aplica dos veces
la división por la multiplicidad de la cubierta.

## 2. El tercer toro y el cociente de género dos

Pongamos \(\zeta=e^{i\pi/3}=-\omega^2\).
En el tercer toro los giros son \(\zeta\)
en \(r,A\) y \(\zeta^4=\omega^2\) en \(B\).
Un modelo explícito de la cubierta es
\[
             \mathcal S:\quad Y^2=X^6+1,\qquad
             (X,Y)\mapsto(\zeta X,Y) .
\]
El mapa a la esfera es \(Y\): en \(Y=\pm1\)
hay un punto de ramificación seis, y en
\(Y=\infty\) hay dos de ramificación tres.
Los diferenciales holomorfos \(dX/Y\) y
\(X\,dX/Y\) tienen caracteres \(\zeta,\zeta^2\).
No hay diferencial holomorfo con
carácter \(\zeta^{-1}\), así que un mapa
armónico equivarante al toro con giro
\(\zeta\) no tiene componente antiholomorfa.

El diferencial permitido viene del cociente
por \(\iota:(X,Y)\mapsto(-X,-Y)\):
\[
        \Phi:\quad u=1/X^2,\quad v=Y/X^3,
        \qquad v^2=u^3+1,\qquad
        du/v=-2\,dX/Y .
\]
Es un mapa de grado dos a \(E_\omega\).
Todo mapa permitido se factoriza por
\(\Phi\): su diferencial es invariante
bajo \(\iota\), y la diferencia entre el
mapa y su composición con \(\iota\) es
constante. Los puntos sobre \(r,A\), que
intercambia \(\iota\), deben ir al mismo
origen porque \(1-\zeta\) es una unidad
de \(\Lambda\). Esto hace cero la constante.
En el toro cociente, la aplicación restante
es \(u_{\rm tor}\mapsto c u_{\rm tor}\),
\(c\in\Lambda\); tampoco admite traslación,
por el punto fijo único del giro de orden seis.

Los dos puntos sobre \(B\) van en \(\Phi\) a
\((u,v)=(0,\pm1)\), los dos puntos fijos no
triviales del giro de orden tres. Elegimos
uno para etiquetar \(B\) y escribimos su
rótulo después de multiplicar por \(c\) como
\(\kappa\in\Lambda/\pi_3\Lambda\).
Los tres rótulos aparecen. Sólo \(\kappa=0\)
admite el mapa constante. Al dividir por
el grado seis de la cubierta y contar el
grado dos de \(\Phi\), el peso resulta otra vez
\[
                  e^{2\pi i\rho'_3 N(c)/3}.
\]
Este \(\rho'_3\) se mantiene fijo durante Hesse.
En conjunto obtenemos 27 ternas de rótulos
permitidas en las dos componentes, antes de
las proyecciones de los vértices. Tres admiten
un mapa constante en ambas componentes:
un punto común del primer par y el origen
del tercero.

## 3. Cancelaciones y ausencia de ceros en los bloques simples

Ambas familias clásicas se expresan mediante
\[
 \Theta_{\kappa}^{m,n}(Q)=
           \sum_{c\in\kappa+\pi_3\Lambda}
                   c^m\bar c^{\,n}\,Q^{N(c)},\qquad
 Q=e^{2\pi i\rho'/3}.
\]
\(m=n=0\) da el bloque sin derivadas y los otros
son momentos de pendientes útiles para inserciones
clásicas de corriente; por sí solos **no** son las
contracciones ni los cociclos del vértice físico.
Al multiplicar \(c\) por \(\omega\) se conserva
cualquier clase, así que \(m-n\) debe ser
múltiplo de tres. En la clase cero se conserva
también \(c\mapsto-c\): allí \(m-n\) debe ser
múltiplo de seis. Para las clases opuestas
\(\Theta_{-\kappa}^{m,n}=(-1)^{m+n}\Theta_{\kappa}^{m,n}\).
La cancelación por unidades es exacta.

A la inversa, para \(m+n\le4\), \(0<|Q|<1/6\)
y los momentos que pasan esa selección, cada
\(\Theta_\kappa^{m,n}\) es **no nula**.
Esto incluye todo \(B\) real y
\(\Im\rho'\ge\sqrt3/2\) en la base indicada,
pues \(e^{-\pi\sqrt3/3}<1/6\).
En las clases no cero, la primera corona
tiene tres pendientes de norma uno y sus
fases se suman, no se oponen. En la clase
cero, si \(m+n=0\) el primer término es uno;
si \(m+n>0\), la primera corona no nula
es de seis pendientes de norma tres.
Para controlar exactamente el resto, el
número de pendientes de norma \(N\ge1\)
se acota por \(6(N+1)\): fijada la segunda
coordenada entera \(b\), hay a lo sumo dos
primeras, y \(3b^2/4\le N\).
Poniendo \(t=|Q|^3\le1/216\), resultan las
siguientes cotas del resto relativo, en el
mismo orden:
\[
  2\sum_{k\ge1}(3k+2)(3k+1)^2\,t^k<4/5,\qquad
  6\sum_{k\ge1}(3k+1)t^k<1/8,\qquad
  \sum_{k\ge2}(3k+1)k^2t^{k-1}<1/6.
\]
Son cotas racionales por derivadas de la
serie geométrica, sin truncación numérica.
Esto prueba que en ese rango un único bloque
clásico permitido no puede anularse sólo por
su cola de enrollamientos. No excluye que
varios bloques, combinados con las ondas
orbifold y las partes cuánticas, se anulen.
Después de la división por tres, las clases
no nulas empiezan con área efectiva
\(1/3\), sin postular un oscilador adicional.

**Qué queda.** Identificar las ondas proyectadas
del [Yukawa físico](MIXED-SIX-GEPNER-FERMAT-TENSOR.md)
en estos rótulos, calcular los factores cuánticos
y comprobar qué combinación de momentos aparece.
No se afirma aquí que el Yukawa total no tenga
ceros, ni que todas las teorías de orden seis
sean geométricas o intrínsecamente 4D.

**Prueba reproducible:** PYTHONPATH=tests python -m unittest
test_mixed_six_gepner_geometric_theta.
