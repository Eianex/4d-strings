# En el límite de cuatro radios, el acoplamiento del modo cero se diluye

**Estado.** Períodos y dimensiones fijas comprobados con aritmética exacta
en la primera polarización geométrica explícita de K. Escala asintótica
por el cálculo gaussiano en esfera y normalización de estados; no se
calcula la constante numérica del acoplamiento. Se mantiene fijo el
bloque asimétrico Q, no se deforma un vacío escalar.

## 1. Los mapas no constantes sólo están en el plano de orden seis

Uso el [modelo cíclico separado](MIXED-SIX-ROTATION-SEWING.md), con
los tres vértices sin masa en el origen del bloque K y sin osciladores
de K. La red de enrollamientos separa los dos planos del semigiro.
Denoto por \(F\) el plano cuyo giro es de orden tres, y por \(M\)
el de orden seis. La métrica invariante no mezcla F y M, porque son
representaciones distintas; el dos-forma puede seguir mezclándolos.
Por la [fase de media vuelta](MIXED-SIX-ROTATION-BOUNDARIES.md), para
el modo de momento cero la etiqueta en \(M\) es el origen.

En \(F\) los tres giros son \((\omega,\omega^{-1},1)\), con
\(\omega=e^{2\pi i/3}\). La tercera inserción tiene momento y
enrollamiento cero en ese plano: es la identidad en sus coordenadas.
La cubierta de tres hojas que elimina las otras dos torsiones tiene
género cero. Un mapa armónico de esa esfera a un toro plano es
constante (se levanta al espacio euclídeo). Las etiquetas de las dos
torsiones fijan ese mapa a un único punto: el origen.

En \(M\), las tres patas tienen giros \((A,A^2,A^3)\) con
\(A\) de orden seis y \(A^3=-1\). La cubierta conexa de seis hojas
tiene género uno: los tres órdenes de ramificación son 6, 3 y 2,
y \(1/6+1/3+1/2=1\). Éste es un origen independiente de esa suma
en **este correlador**, no una condición de dimensión del espacio-tiempo.
Para los períodos, escribo las dos primeras monodromías afines en
convención de columnas como \((A,a)\) y \((B,b)\), \(B=A^2\).
Por conjugación simultánea por una traslación de red se puede tomar
traslación cero en la tercera: su etiqueta es el origen. El producto
de las tres exige \(a+Ab=0\). Dado \(b=(1-B)v\), \(v\in\Lambda_M\)
(la red de enrollamientos de ese plano), no hay otra congruencia:
\(\det(1-A)=1\) permite toda \(a=-Ab\). El conmutador de los dos
lazos tiene giro trivial y traslación
\[
  (1-B)a-(1-A)b=-(1-AB)b=-2(1-B)v.
\]
En la primera base exacta, su retículo tiene índice 12 en
\(\Lambda_M\). Con la métrica hexagonal de Gram
\(\left(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\right)\) a radio uno,
el Gram de esos períodos es 12 veces el original; la norma cuadrada
mínima no nula es 24. No se confunde el período de ese lazo con un
ciclo primitivo de la cubierta ni con el radio físico sin normalizar.
El punto importante es el **hueco positivo**. En la cubierta de
género uno, el mapa armónico equivariante no constante queda fijado
por un período complejo de ese tipo: el giro de orden seis identifica
el otro período con su imagen rotada. La acción euclídea es una
constante positiva por la norma cuadrada en la métrica física.
En la suma de sillas, aparte del mapa de acción cero, hay por tanto
una corrección \(O(e^{-c r_M^2})\) con \(c>0\), donde \(r_M\) escala
longitudes en \(M\) en unidades de cuerda. Las fases del dos-forma
tienen módulo uno y no cambian esa cota. Véanse
[Dixon et al., §4](https://doi.org/10.1016/0550-3213%2887%2990676-6)
y [Stieberger](https://arxiv.org/abs/hep-th/9211027) para el cálculo
por monodromías y la suma de sillas de tres torsiones.

## 2. Del correlador a un Yukawa de cuatro dimensiones

Escribo \(V_F,V_M\) para las áreas de los dos planos y
\(V_K=V_F V_M\), todo en unidades de cuerda. Los factores de orden
del grupo y las normalizaciones de Q son constantes respecto a
estos tamaños. En la integral de camino, la esfera sin inserciones
divide por el volumen de su modo constante, \(V_K\). Para pares de
punto fijo conjugados las dos primeras patas no tienen modo continuo,
mientras la media vuelta deja integrar sobre \(F\) a momento cero.
Antes de normalizar las patas, sus funciones de dos puntos escalan
como \(1/V_K,1/V_K,V_F/V_K\). El determinante de los modos no cero se
puede definir en coordenadas ortonormales: depende de los ángulos,
no del tamaño de la red. Esta convención es la que recupera el factor
de raíz del volumen en la fórmula normalizada de tres torsiones de
[Dixon et al., ecuación (4.47)](https://www.physics.rutgers.edu/~friedan/papers/Nucl_Phys_B282_13_1987.pdf#page=46).
La tercera pata es la identidad en el plano \(F\), donde ese factor
se cancela al normalizar los dos puntos.

La función sin normalizar de tres puntos tiene el término constante
no nulo dividido por \(V_K\), sin volumen fijo común. Al normalizar
por las tres raíces de los dos puntos queda
\[
  C_{\rm CFT} = c_0\sqrt{V_K/V_F}
                 [1+O(e^{-c r_M^2})]
               = c_0\sqrt{V_M}[1+O(e^{-c r_M^2})].
\]
Aquí \(c_0\ne0\) incluye el bloque Q no nulo para las polarizaciones
demostradas en el cosido. El aumento de este coeficiente **no** es
un aumento automático de la interacción física. El prefactor de
tres vértices cerrados canónicos es \(g_4\), el acoplamiento del modo
cero gravitacional. A dilatón fijo antes de reducir en K y en unidades
de cuerda, \(g_4\propto V_K^{-1/2}\): el término cinético de gravedad
integra todo \(K\). Por consiguiente,
\[
  y_4 \ \propto\ g_4 C_{\rm CFT}
      \ \propto\ V_F^{-1/2}[1+O(e^{-c r_M^2})].
\]
Si los cuatro radios de K crecen juntos como \(r\), el coeficiente
normalizado de CFT crece como \(r\), mientras el Yukawa del **modo
cero de 4D** baja como \(1/r\) a ese dilatón fijo. Es la dilución de
la pata de orden dos, extendida por \(F\); las dos otras están
localizadas. Mantener \(g_4\) fijo no sería ese límite perturbativo
a dilatón fijo.

**Alcance:** no se anula la interacción para radios finitos grandes.
La dilución tampoco prueba ausencia de una interacción localizada
en la teoría no compacta: una onda de momento definido y los
estados continuos tienen normalizaciones distintas, y aquí sólo
se sigue una pata con momento discreto cero. No se demuestra una
selección intrínseca de cuatro dimensiones. El resultado sí separa
la existencia del cúbico, su coeficiente de CFT y su fuerza de 4D
al abrir las cuatro direcciones que permite el giro.

[Períodos y potencias reproducibles](../../tests/test_mixed_six_rotation_origin_limit.py).
