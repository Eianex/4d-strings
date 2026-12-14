# Orden 6: cambiar siete fases sí activa \(1/6\) y \(1/3\) en \(A_{24}\)

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** nuevo desplazamiento modular en la misma red.
El recuento de orden seis se reproduce por proyección
toral y por traza modular. Existe un Yukawa físico con
dos osciladores marcados, \(1/6\) y \(1/3\), en la
Cartan que admite los seis radios grandes. La pata
de orden dos del testigo no tiene el modo \(1/2\),
que en esa Cartan no cabe a nivel sin masa.
No se ha calculado un vacío que cancele FI en la
variante nueva.

En el [desplazamiento anterior](MIXED-SIX-A24-CARTAN-VACUA.md)
cambiar de Cartan nunca excitaba la pata primitiva.
La conclusión dependía de los momentos de los estados,
no sólo del giro. Conservamos la red, el giro derecho y
la acción lineal de la Cartan de seis radios, pero cambiamos
las fases en los siete sitios espectadores. El presupuesto
de peso cambia: ahora sí hay patas de orden seis que
gastan \(1/6\) en una vibración real de la cuerda.

## 1. Nuevo desplazamiento y proyección

En la notación de la
[capa original](MIXED-SIX-A24-COLOUR-SHELL.md)
se conservan los dos bloques
\((0,1,2,-3,-2,-1)\) y las tres parejas \((0,3)\).
El vector de enteros \(b'\) para \(V'=b'/6\) cambia sólo
los siete valores exteriores:
\[
 (0,2,-2,1,-3,-1,0)\quad\longmapsto\quad
 (-2,-1,-1,1,0,0,0).
\]
La suma total sigue siendo cero y las tres sumas por
pares son iguales; \(b'\in L\). Su norma es 72,
así que \((V')^2=2\). Las congruencias de peso
para las potencias de órdenes \(6,3,2\) no cambian:
\(nk^2(V')^2/2\) es entero para \(k=1,2,3\) y
\(n=6/k\). En la
[descripción toral derecha](MIXED-SIX-A24-TORAL-YUKAWA.md)
son además \(6(V',W)\in\Gamma\), \(6v\) perteneciente a la red raíz
de la red de espín y
\(6((V')^2-W^2-v^2)=6\) par.
La acción de Weyl derecha sobre las clases pegadas
y su levantamiento se mantienen; no se añade un
nuevo cociclo al giro.

El algoritmo enumera los vectores \(p_L\) de norma
cuadrada dos con el nuevo desplazamiento y los
conserva si el momento derecho y su espín pasan la
proyección. En \(g^{-1}\), el cálculo toral y la
traza modular con el nuevo índice \(V'^2\) dan
**96** vectores de la misma helicidad, uno por
momento izquierdo. Ambas cuentas concuerdan
momento por momento. En la Cartan de los dos
ciclos y dos intercambios, el suelo izquierdo
sigue siendo \(11/18\), pero ahora al restar
además el peso de los momentos fijos quedan
64 estados con grado cero y **32 con grado \(1/6\)**.
El grado \(1/6\) sólo puede ser un cuanto del
modo de frecuencia \(1/6\).

La misma gráfica de isometría de
[los dos límites de radio grande](MIXED-SIX-A24-CUSP.md)
sigue siendo equivariante: sólo usan los bloques
cuyas fases quedaron fijas y el giro derecho.
La parte de calibre genérica incluye ahora
\(SU(3)\) sobre los tres sitios espectadores que
comparten fase cero; también conserva los dos
\(SU(2)\), uno diagonal de nivel seis y otro por
las dos fases \(-1\) repetidas. Los 96 estados
del sector primitivo son singletes de ese
\(SU(3)\) (sus tres cargas allí son iguales y
el sector no contiene pesos de sus raíces).
No se demuestra materia del color de los quarks
ni se repite el cálculo del vacío FI para este
desplazamiento.

## 2. Un Yukawa con dos cuantos, no sólo dos fases

En el marco toral, el cálculo de las tres piezas
bosónicas y fermiónicas se hace como en el
[Yukawa de la primera variante](MIXED-SIX-A24-TORAL-YUKAWA.md).
Con \(g^{-1},g^{-2},g^{-3}\) de una misma helicidad
hay 96 ternas neutras en ambos momentos;
40 tienen la pata primitiva de grado \(1/6\).
Las cargas fermiónicas internas son las mismas
del cálculo anterior y se neutralizan al tomar
la tercera pata como escalar. Las tres
exponenciales de cada terna son invariantes
y su correlador es no nulo.

Hay un testigo que además permite fijar el
grado de oscilador de la segunda pata en la
**misma** Cartan de ciclos. En unidades de
\(1/60\), sus momentos izquierdos son
(anotamos los dos bloques de seis, el de
siete y los tres pares sucesivos):
\[
\begin{array}{c|l}
g^{-1} &
 (-12,-22,28,18,8,-2);\ (-12,38,-32,18,8,-2);\
 (8,-2,-2,-22,-12,-12,-12);\ (-12,18)^3\\
g^{-2} &
 (0,40,-40,0,-20,20);\ (0,-20,20,0,-20,20);\
 (-20,20,20,-20,0,0,0);\ (0,0)^3\\
g^{-3} &
 (12,-18,12,-18,12,-18)^2;\
 (12,-18,-18,42,12,12,12);\ (12,-18)^3 .
\end{array}
\]
Los momentos derechos en unidades de \(1/6\)
son \((0,-2,2;0,-1,-2,3)\),
\((0,2,-2;0,-2,2,0)\) y
\((0,0,0;0,3,0,-3)\).

En \(g^{-2}\) los dos ciclos de seis dan cuatro
ciclos de longitud tres. Sus corrientes de
promedio son las de paridad par e impar
en cada ciclo de la nueva Cartan. En la
Cartan inicial, sus diferencias se escriben
como la tercera potencia de las matrices
cíclicas, es decir, como intercambios de
pares opuestos. Rotando cada par opuesto
con la matriz de Hadamard, las dos cargas
se vuelven las sumas sobre los dos tríos
de índices originales de cada bloque.
Los dos únicos dobletes activos de esta
pata están en el primer bloque: sus
diferencias iniciales son \(+1,-1\).
Al proyectar a la suma de carga cero en
el eje rotado, quedan dos asignaciones,
intercambiadas una con otra. En **ambas**,
restar los cuatro suelos de \(1/9\) y los
pesos de los momentos promediados deja
exactamente \(1/3\). En estos sectores
los modos no enteros son de frecuencia
mínima \(1/3\). Por tanto la segunda pata
proyectada tiene un solo cuanto \(1/3\),
no una combinación de cuantos \(1/6\).
Su proyección tiene solapamiento no nulo
con el momento original (norma al cuadrado \(1/2\)).
El giro invierte la corriente del boost;
el proyector de carga cero conmuta con él.

La tercera pata es singlete en las cuatro
ternas que diagonalizan el boost de \(g^{-3}\):
sus valores son constantes por paridad.
No tiene un momento fijo en la dirección
deformada. Así las tres patas siguen sin
masa al deformar el radio, y el correlador
en el punto inicial sigue siendo no nulo
con la segunda pata proyectada. La
neutralidad del momento izquierdo admite
sólo su componente inicial para estas
otras dos patas. Por continuidad se
obtiene el Yukawa no nulo al iniciar
cualquiera de los dos caminos de radio.
No se da un resultado para todo radio
ni después de condensar otros campos.

## 3. El \(1/2\) de la tercera pata sigue excluido

En esta Cartan \(g^{-3}\) intercambia ocho
pares (tres por ciclo de seis y \(P,Q\)).
El suelo izquierdo es \(8/16=1/2\).
Un cuanto adicional \(1/2\) consumiría
todo el peso requerido y obligaría a que
el momento en **todas** las corrientes fijas
fuera cero. Pero la diferencia entre los
sitios 12 y 13, fuera de los ciclos, es
una corriente fija con carga
\(3(b'_{12}-b'_{13})/6=1/2\bmod1\)
en este sector: el residuo común de la
red de Niemeier se cancela en la
diferencia. Así no se puede poner
ese cuanto en una pata sin masa en
la Cartan de ocho intercambios.
No se extiende esta conclusión a
Cartan con otra acción lineal.

Es un ejemplo \(6,3,2\) que usa dos de las
frecuencias pedidas y conserva una
trayectoria con radios grandes. Ni la
ocupación de \(1/2\) ni una dimensión
cuatro intrínseca se siguen del resultado.
Para la interacción marcada completa se
necesita liberar peso en la pata de orden
dos, en lugar de limitarse a reproducir
\(1/6+1/3=1/2\) en una tabla.

**Reproducción:** PYTHONPATH=tests python -m unittest
test_mixed_six_a24_spectator_shift.
