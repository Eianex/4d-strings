# Orden 6: seis términos del Yukawa de Fermat y una selección para Hesse

**12 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** tensor físico de las tres marcas derechas fijadas,
rangos exactos y regla de selección local por simetría. No
es el tensor de todos los singletes del modelo, ni se afirma
que los estados sin masa persistan a lo largo de Hesse.

El [Yukawa de Fermat](MIXED-SIX-GEPNER-FERMAT-YUKAWA.md)
exhibía una terna con un solo cuanto \(1/2\). Ahora se fijan
los tres compañeros derechos y las mismas imágenes de flujo,
pero se dejan variar **todos** los momentos y excitaciones
izquierdos que dan singletes de \(E_6\) de peso uno en
esas marcas. Esto permite preguntar qué parte del cálculo
depende de una elección de base y qué parte se puede seguir
cuando vuelve a encenderse la deformación.

## 1. Espacios de patas y forma del tensor

Usamos los momentos doblados del cálculo anterior: en el
nivel de \(A\), los índices de cubiertas \(0,1,2,3,4\)
indican \((14),(25),(36),(78),(9)\). En \(B\) se numeran
las nueve coordenadas de 0 a 8.
Los pesos y cargas de las patas fijan tres espacios:

* \(R_0,R_2,R_3\) tienen \(X_r\) con un signo negativo
  en la posición indicada de \((3,-1,3,3,-2)\). Ya se
  comprobó que son los [tres reemplazos](MIXED-SIX-GEPNER-FERMAT-R.md).
* \(B_2,B_6,B_8\) cambian un único \(X_B=2\) a \(-4\)
  (en \(W_1,X_7,X_9\), respectivamente), a partir del
  primario de referencia. Este tiene tres entradas de
  unidad de momento y peso \(1/2\). Hacer \(q_L=0\)
  consume todo el medio peso restante; no caben
  osciladores de la parte izquierda. El desplazamiento no cambia
  los módulos de fase cúbica.
* \(J_0,J_1,J_2,J_3\) tienen \(X_A=(-3,1,1,1,0)\)
  y un único cuanto de corriente \(1/2\) en la cubierta
  indicada. Este vector de momentos tiene peso \(1/2\)
  y carga cero; no cabe otro tipo de oscilador en el
  medio peso restante. Los tres \(V_1,V_2,V_3\)
  conservan \(X_A=3\) en la primera cubierta y
  cambian la entrada 1 indicada por \(-5\). Su peso
  es uno y no llevan osciladores. Para ver que no
  faltan soluciones, cambiar otra entrada que no sea
  el signo del 3 cuesta al menos \(1/2\); el primer
  cambio posible entre las tres entradas +1 es hacia
  \(-5\), y cualquier cambio en la copia fija de momento
  cero cuesta \(3/2\).

En \(B\), aplicar \(G^-\) en la coordenada elegida
preserva las fases del centralizador. En \(A\), los
\(V_i\) se obtienen directamente del quiral \(X_A=Y_A\)
mediante \(G^-\) en la cubierta indicada: la paridad
impar y el aumento \(1/2\) se compensan en la
rotación; en los \(J_i\) la paridad de \(G^-_0\)
en la primera cubierta se compensa con el signo
del oscilador. El medio peso y la paridad compensan
el paso al vacío de Spin(10) en ambos casos. Los
proyectores diagonales no cambian porque las
variaciones de momento son múltiplos de tres.
Todos tienen \(q_L=0\), sin oscilación del bosón U(1)
diagonal, de modo que siguen siendo singletes.

Imponiendo neutralidad en las cinco componentes
como en el cálculo anterior, quedan seis entradas no
nulas. Con \(d_1,d_2,c_1,c_2\ne0\), y una elección
de signo fija para cada coordenada de cubierta y estado
de corriente, el tensor se puede escribir
\[
 W_{\rm marcado}= d_1R_0B_2V_3+d_2R_0B_6V_2
            +c_1R_3B_2(-2J_2+J_3)
            +c_2R_2B_6(J_2-2J_3).
\]
Los \(d_i\) son correladores de exponenciales sin
oscilador y de momento neutro. En las otras dos
filas el residuo es proporcional a la diferencia
de los momentos de las dos preimágenes de \(B\)
en la cubierta del oscilador. Elegimos \(u=+1\)
en la primera hoja de cada par. Como el correlador
de exponentes es el mismo para las dos columnas de
una fila, las fases de cociclos y la normalización
de los exponenciales aparecen en \(c_i\), no dentro
del cociente de residuos \(-2:1\) o \(1:-2\).
Otra normalización de \(J_i\) sólo reescala una
columna. El promedio orbifold se hace sobre una
órbita de ternas, como en el
[cálculo con un oscilador](MIXED-SIX-GEPNER-FERMAT-YUKAWA.md#2-la-amplitud-en-las-cinco-componentes);
no añade una suma entre las dos hojas con marcas
distintas. Para \(J_0,J_1\) no hay carga izquierda
en las dos preimágenes de \(B\): su residuo es cero
aunque puedan satisfacerse las sumas de momento.

El menor de los dos acoplamientos de corriente tiene
determinante \(3 c_1c_2\) en esa base. Los rangos
de los tres aplanamientos, una medida independiente
de la elección de base, son
\[
                        (3,2,4)
\]
en los espacios de dimensiones \(3,3,7\). La tercera
pata sólo entra por cuatro direcciones independientes:
los dos \(V_i\) y las dos combinaciones de \(J_i\).
En el tensor marcado no participa \(B_8\).

## 2. Qué permite comparar los dos extremos

La deformación de Hesse cambia sólo los dos primeros
tríos. En el tercer trío sobreviven exactamente las
mismas cargas del par \((78)\), de la copia \(9\)
y sus módulos de corriente. El operador de deformación
actúa como la identidad en esos factores antes de la
proyección; el grupo actúa sobre ellos de la misma
forma para cualquier \(\lambda\). En particular, el
oscilador de la cubierta \((78)\) distingue el módulo
espectador de la pata \(A\), sin necesidad de suponer
que los modos de los otros tríos sobrevivan.

El trío de Hesse con tres osciladores comparte con
**una sola** terna en este tensor de Fermat los tres
factores espectadores completos: en \(r\),
\(X_{(78),9}=(-3,-2)\); en \(B\),
\(X_{7,8,9}=(2,0,2)\); en \(A\), \(X_{(78),9}=(1,0)\)
y el cuanto en \((78)\). Es \(R_3 B_2 J_3\),
precisamente el término no nulo calculado antes.
Esto fija un candidato para el extremo sin elegirlo
por el valor del Yukawa. Sigue pendiente demostrar
que hay una sección física sin masa que lo conecte
con la terna inicial, o identificar la mezcla con
otros sectores no incluidos en estas marcas.

## 3. Selección de la perturbación cerca de Fermat

En \(\lambda=0\) la fase
\(k=(1,0,0;\,1,0,0;\,0,0,1)\) en exponentes de
\(\omega\) tiene determinante uno, conmuta con \(A\)
y con \(H\), y conserva el flujo total. Su carácter
en un estado se calcula con el mismo desplazamiento
nulo que en el
[espejo de red](MIXED-SIX-GEPNER-SPIN-MIRROR.md):
\(\exp[-2\pi i\sum k_i(x_i+y_i)/3]\), usando una
entrada por ciclo al levantar la fase temporal.
Todos los estados de \(R,B,A\) de este tensor
tienen, respectivamente, los caracteres
\(\omega^2,\omega,1\). El paso a los fermiones
no altera estos caracteres: el medio flujo añade
el mismo factor por coordenada y \(\sum_i k_i=0\bmod3\)
para ese levantamiento de orden tres. El producto
de los tres caracteres vale uno.

El monomio mixto de cada uno de los dos tríos
de Hesse tiene carácter \(\omega\) (su conjugado,
\(\omega^{-1}\)). Las supercorrientes que dan
el operador marginal integrado no cambian ese
carácter. En perturbación conforme, al expandir
un correlador del tensor en \(\lambda,\bar\lambda\),
la identidad de Ward discreta de Fermat exige
\[
                   n-m=0\bmod3
             \qquad\text{para el coeficiente de }
                   \lambda^n\bar\lambda^m .
\]
Se trata de una selección de coeficientes del
tensor transportado de modo covariante por \(k\)
o, sin suponer existencia de secciones exactas,
de la perturbación formal con los operadores
marcados en Fermat y sustracciones covariantes.
**No hay corrección lineal** en ese sentido.
Se permiten \(\lambda\bar\lambda\) y los términos
cúbicos puros; no se ha calculado su valor y no
se presupone holomorfía de amplitudes normalizadas.
Tampoco se deduce que el tensor conserve su rango
a lo largo de todo el camino ni que la construcción
sea intrínsecamente cuatridimensional.

**Prueba reproducible:** PYTHONPATH=tests python -m unittest
test_mixed_six_gepner_fermat_tensor.
