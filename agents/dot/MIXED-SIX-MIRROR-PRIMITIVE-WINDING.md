# Orden 6: un Yukawa con osciladores explícitos \(1/6\) y \(1/2\)

**11 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
Estado: no nulidad por cálculo de esfera de un segundo canal
físico del espejo afín, con pruebas exactas de pesos y fases.
No se calcula la normalización del Yukawa.

## Qué añade

El [primer Yukawa del espejo desplazado](MIXED-SIX-MIRROR-WINDING-YUKAWA.md)
no ocupaba ningún oscilador fraccionario. Ahora se mantienen
los mismos desplazamientos \(c=-p,\ e=p\), el radio
\(R^2=2\alpha'\) en los dos primeros toros, área finita
positiva en el tercero, encaje estándar sin Wilson y
fondo antisimétrico y torsión discreta nulos. Se cambian
dos patas: la de orden seis contiene el modo izquierdo
\(\alpha^{X_3}_{-1/6}\), y la de orden dos, el modo izquierdo
\(\alpha^{\bar X_3}_{-1/2}\). Son excitaciones de la superficie
de la cuerda, **no** espines de partículas en espacio-tiempo.
El sector de orden tres sigue aportando la cuerda enrollada
sin masa, sin un oscilador \(1/3\) adicional en esta terna.

Las tres patas son ahora singletes de \(E_6\), pero no
neutras respecto al \(U(1)\) remanente; sus cargas son
\(-1/2,-1,+3/2\). El cosido bosónico de los dos primeros
toros no cambia. El paso nuevo es calcular la
contracción de los dos osciladores en el tercer toro
y comprobar que sobrevive a la proyección orbital.

## Estados y masas sin oscilación derecha adicional

Sea \(\omega=e^{2\pi i/3}\), \(\zeta=1+\omega\),
\(p=(1-\omega)^{-1}\). En las
[bases locales de las tres patas](MIXED-SIX-MIRROR-WINDING-SEWING.md)
usamos los mismos giros \(v_g\) y pesos derechos NS.
En el lado izquierdo cambiamos los pesos de gauge
desplazados \(P_g\) de \(r,A\):
\[
\begin{array}{c|c|c|c|c}
  g & v_g & P_g & \delta c_g & \text{otro peso izquierdo}\\ \hline
  r &(1/6,-1/3,1/6)&(-5/6,2/3,1/6)&1/4&1/6\\
  B &(-1/3,0,1/3)&(-1/3,0,1/3)&2/9&2/3\\
  A &(0,1/2,-1/2)&(0,1/2,-1/2)&1/4&1/2
\end{array}
\]
Aquí \(\delta c_g\) es el peso del vacío de bosones
rotados. El peso de gauge se añade como \(P_g^2/2\);
los tres valores son \(7/12,1/9,1/4\). La última columna
es el nivel de un oscilador en \(r,A\) y el peso del
momento izquierdo de la cuerda enrollada en \(B\).
Así los tres pesos izquierdos suman 1. Los pesos derechos
siguen saturando \(1/2\) antes del flujo a Ramond y el
momento derecho de \(B\) es cero al radio indicado.

El peso de red sin desplazar \(P_r-v_r=(-1,1,0)\)
es una raíz del \(A_2\) de \(SU(3)\) dentro de \(E_8\).
Los pesos sin desplazar de \(A,B\) son cero. Por tanto
las tres patas pertenecen al módulo vacío de \(E_6\);
la carga bajo \(H=(1,1,-2)\) da la terna indicada.
Los dos osciladores elegidos son los de frecuencia mínima
de sus respectivas componentes: los modos positivos de
Virasoro los aniquilan sobre el fondo, por
\([L_n,\alpha_{-f}]=f\,\alpha_{n-f}\) para \(n\ge1\)
y \(0<f<1\). No se introduce una pata descendiente
espuria de espacio-tiempo.

En el giro propio \(r\) la fase gauge menos la derecha
es \(-1/6\), y el oscilador suma \(+1/6\). En \(A\)
la diferencia es \(1/2\), y el oscilador de media vuelta
suma \(1/2\), dando un entero. La proyección de \(B\)
no cambia. Para el centro, con \(v_z=H/3\), las diferencias
internas sin los osciladores son \((-1/3,-1/3,2/3)\)
para \((r,B,A)\); los dos osciladores suman
\((1/3,0,-1/3)\) a esas fases. Se recupera exactamente
\((0,-1/3,+1/3)\). Los lugares de \(A,B\) se transportan
en órbitas de tres, no se borran las patas al proyectar.
El cálculo está en la misma convención de fases del
[caso sin osciladores](MIXED-SIX-MIRROR-WINDING-PROJECTION.md).

## El bloque gauge de la cubierta tiene una sola excitación

En los dos primeros fermiones gauge la cubierta de
permutación es la esfera \(s=t^2\), con \(r=0\),
\(A=\infty\), y las dos preimágenes de \(B\) en \(+1,-1\).
La suma de los dos pesos de cada punto ramificado es la
carga en la cubierta, por lo que las cargas son
\[
  (Q_r,Q_{B_1},Q_{B_2},Q_A)=(-1/6,-1/3,0,1/2).
\]
Suman cero. Las tres cargas del tercer fermión gauge
\((1/6,1/3,-1/2)\) también suman cero.
La carga diagonal de los tres fermiones es cero en
cada vértice, por lo que no se introduce un bosón
\(U(1)\) extra en el encaje \(SU(3)\). Seguimos la
[descripción de fermiones con monodromía de permutación](https://arxiv.org/abs/1507.08794).

En \(A\) la diferencia de los pesos de la pareja tiene
módulo \(1/2\), y es el exponente primario de cubierta.
En \(r\) la diferencia tiene módulo \(3/2\). Su peso
en la base es \(Q_r^2/4+9/16\), frente a
\(Q_r^2/4+1/16\) para el primario con la misma
carga: hay un exceso de \(1/2\) en la base,
equivalente a un nivel en la cubierta doble.
En el módulo de un solo bosón quiral a carga fija,
el subespacio a nivel uno tiene dimensión uno.
Por tanto se inserta, con coeficiente no nulo, el
descendiente \(J_{-1}\) del exponente de carga \(Q_r\).
No se suma sobre dos descendientes que puedan cancelarse.
Por la identidad de Ward de la corriente \(J\), el
bloque es el de los exponentes multiplicado (hasta
convención de corriente) por
\[
  \frac{-1/3}{0-1}+\frac{0}{0-(-1)}=\frac13 .
\]
La inserción en infinito no contribuye al campo de
corriente en cero. Luego este bloque es no nulo.
El bloque de fermiones derechos, con \(r,A\) en Ramond,
es exactamente el del cálculo anterior y no se anula.

## Contracción de los dos osciladores del tercer toro

Los mapas clásicos con las etiquetas escogidas siguen
siendo los [mapas holomorfos de pendiente \(\lambda\)](MIXED-SIX-MIRROR-WINDING-PROJECTION.md).
Por ser holomorfos, su derivada
\(\partial\bar X_{3,\rm cl}\) se anula. En cada clase
el término con una sola fluctuación también se anula
por centrado de la gaussiana. Queda sólo una
contracción \(\langle\partial X_3\,\partial\bar X_3\rangle\)
de las fluctuaciones, independiente de \(\lambda\).
El método de derivar el Green para osciladores en
giros es el de [Dixon et al.](https://www.physics.rutgers.edu/~friedan/papers/Nucl_Phys_B282_13_1987.pdf);
aquí la monodromía se impone con la cubierta explícita.

En la cubierta regular de grado 18, \(t\) traslada por
\(p\), pero su parte lineal en la tercera coordenada es
uno. Las fluctuaciones de esa coordenada descienden al
toro \(E'=\mathbb C/(\Lambda+\mathbb Z p)\), de la misma
forma equilátera. \(r\) actúa allí por \(\zeta\); el
punto de \(r\) está en \(u=0\), y el de \(A\) en
\(a=1/2\), porque \(u_A=p+1/2\). En \(E'\), \(a\)
es un punto **no nulo** de orden dos: al multiplicar
por \(1-\omega\) corresponde a \((1-\omega)/2\) en
\(\mathbb C/\Lambda\).

Los modos \(-1/6\) y \(-1/2\) son precisamente las
primeras derivadas \(\partial_u X_3(0)\) y
\(\partial_a\bar X_3(a)\) en coordenadas lisas de
cubierta. Por ejemplo, cerca de \(r\) la coordenada
de la base es proporcional a \(u^6\), por lo que
la primera derivada arriba da la potencia \(s^{-5/6}\)
abajo. Cerca de \(A\) se usa una rama cuadrática que
da la potencia \(s^{-1/2}\). Los cambios de coordenadas
y las normalizaciones de los estados son factores
finitos no nulos.

Sea \(Y\) el bosón complejo libre en \(E'\) con el modo
constante quitado. Para imponer \(Y(\zeta u)=\zeta Y(u)\)
proyectamos con
\[
  Y_{\rm eq}(u)=\frac16\sum_{j=0}^5\zeta^{-j} Y(\zeta^j u).
\]
La restricción gaussiana al carácter deseado equivale
a proyectar el Green, pues el laplaciano conmuta con
el giro; el factor global de acción de la cubierta
sólo cambia una constante no nula. En \(u=0\), la
derivada holomorfa de \(Y_{\rm eq}\) vale \(\partial Y(0)\).
En la pata conjugada la derivada aporta los factores
\(\zeta^{2j}\). Para el
[Green libre en un toro](https://arxiv.org/abs/1502.06698),
la doble derivada holomorfa separada tiene la forma
\(C\,\wp(u-v)+C_0\) con \(C\ne0\): es periódica,
meromorfa fuera de la diagonal y tiene allí el polo
doble no nulo del bosón libre. Por ello
\[
 \big\langle \partial Y_{\rm eq}(0)
       \partial\bar Y_{\rm eq}(a)\big\rangle
 =\frac16\sum_{j=0}^5\zeta^{2j}
           \big[C\,\wp(\zeta^j a)+C_0\big]
 = C\,\wp(a).
\]
La constante se cancela y los seis términos con
\(\wp\) se refuerzan, ya que
\(\wp(\zeta^j a)=\zeta^{-2j}\wp(a)\).
El valor no es cero: por simetría equilátera \(g_2=0\),
el discriminante del toro implica \(g_3\ne0\), y en
un punto no nulo de orden dos \(\wp'(a)=0\).
La ecuación \((\wp')^2=4\wp^3-g_2\wp-g_3\) da
\(4\wp(a)^3=g_3\).

## No nulidad después de proyectar

Se multiplica la contracción no nula por el factor
bosónico de los primeros dos toros, que sigue siendo
[el cosido de un único enrollamiento](MIXED-SIX-MIRROR-WINDING-YUKAWA.md).
En la proyección de las etiquetas del tercero no
cambia ninguna fase relativa: las fases de los
osciladores opuestos se compensan globalmente,
la contracción es la misma en toda clase de mapa
y las fases de las patas siguen siendo
\((0,-1/3,+1/3)\). Por tanto el factor del tercero
es la contracción calculada multiplicada por el
[producto no nulo \(\eta(6\tau)\eta(18\tau)\)](MIXED-SIX-MIRROR-WINDING-PROJECTION.md),
con \(e^{2\pi i\tau}=\exp[-{\cal A}_3/(36\pi\alpha')]\).
Junto con los bloques fermiónicos, esto da un Yukawa
proyectado no nulo de tres campos sin masa, con
\(\alpha_{-1/6}^{X_3}\) y
\(\alpha_{-1/2}^{\bar X_3}\) **ocupados**.

**Límite.** El giro de orden tres interviene en la
misma interacción, pero su pata no contiene un
oscilador \(1/3\) ocupado en este rayo. No es una
deducción sin compactificación de las cuatro
dimensiones externas. Tampoco se identifica esta
terna de singletes de \(E_6\) con el Modelo Estándar.
[Pruebas de estados, fases y proyector](../../tests/test_mixed_six_mirror_primitive_winding.py).
