# El pegado residual es un hexacódigo y deja sólo períodos izquierdos

**Estado.** Retículos, código y congruencias verificados con aritmética
exacta en los cuatro testigos del límite y sus dos giros mixtos. La
reducción a períodos es la de la cubierta cíclica de la esfera;
no equivale a calcular las fases del correlador torcido.
Sólo se estudia el canal cíclico \(C^{-1},C^4,C^3\)
a momento cero en el punto separado.

## 1. Seis piezas, 192 clases

Tras quitar el bloque compacto de cuatro radios en este punto, queda
\(Q\), unimodular de firma \((18,2)\). Dentro de \(Q\) encuentro el
subretículo ortogonal
\[
 S = D \oplus D_1\oplus D_2\oplus D_3\oplus P_+\oplus P_- ,
 \qquad D,D_i\simeq D_4,\quad P_\pm\simeq A_2(\pm2).
\]
\(D\) es el bloque de [trialidad](MIXED-SIX-ROTATION-TRIALITY.md).
Los \(D_i\) proceden de las 72 raíces del complemento positivo
de \(D\oplus P_-\), todas ortogonales a \(P_+\). \(C\)
cicla los tres \(D_i\), tiene un giro primitivo de orden seis
en \(D\) y \(P_+\), y es \(-1\) en \(P_-\).
El determinante de \(S\) es \(4^4\cdot12^2=192^2\).
Para reconstruir \(Q\) hay 192 clases de cargas que no están en \(S\).

Las tres clases de orden divisor de tres son el pegado de los
discriminantes ternarios de \(P_+\) y \(P_-\). Es una
antiisometría, porque \(Q\) es par. Saturar sólo \(P_+\oplus P_-\)
da el retículo \(T\simeq U(2)\oplus U(2)\): al dividir el Gram
por dos queda un retículo par unimodular de firma \((2,2)\).
Aquí \(U\) es el plano hiperbólico con Gram
\(\left(\begin{smallmatrix}0&1\\1&0\end{smallmatrix}\right)\).
\(T\) no es un factor unimodular del toro padre: aún se pega en
la parte de orden dos.

En las 64 clases de orden divisor de dos, los discriminantes
de las seis piezas tienen cuatro etiquetas cada uno. Identifico
cada conjunto con \(\mathbb F_4=\{0,1,\omega,\omega^2\}\),
con \(\omega^2+\omega+1=0\) en ese cuerpo finito (no es
una fase compleja). Las conjugaciones de etiqueta y el reescalado
de coordenadas dan la matriz sistemática
\[
 [I_3\mid \begin{pmatrix}
 1&1&1\\1&\omega&\omega^2\\1&\omega^2&\omega
 \end{pmatrix}],
\]
el hexacódigo de \(\mathbb F_4\); véase
[Conway y Sloane, *On the Enumeration of Lattices of Determinant One*](https://citeseerx.ist.psu.edu/document?doi=155521e854076e91045ff7a6f7a040646c393361).
Se verifica que sus pesos son cero (una palabra), cuatro (45)
y seis (18). Un automorfismo de este código que mantenga los
valores de tres coordenadas no puede cambiar ninguna palabra:
la diferencia tendría soporte de tamaño a lo sumo tres.
En particular, no se puede girar sólo \(P_+\) por orden tres
en el retículo padre: movería sus etiquetas binarias sin mover
las otras cinco. Tampoco se pueden tratar las seis familias de
etiquetas como seis elecciones independientes.

## 2. Qué queda fijo en cada pata

Los determinantes residuales, sin el bloque compacto \(K\), son:

| Pata | Rango fijo | Determinante fijo absoluto | Fibra por momento |
|---|---:|---:|---:|
| \(C^{-1}\) | 4 | 324 | 1 |
| \(C^4\) | 6 | 243 | 3 |
| \(C^3\) | 12 | 64 | 2 |

En la media vuelta los fijos son exactamente \(D_1\oplus D_2\oplus
D_3\). En el lado móvil queda \(D\oplus T\), sin más glue binario
interno: por peso mínimo cuatro no hay palabra soportada sólo en
las tres piezas de uno u otro lado. El cociente móvil
\((D\oplus T)/2(D\oplus T)^*\) es \((\mathbb Z/2)^2\) y
procede sólo de \(D\); \(2T^*=T\). Esto explica por qué las
dos componentes de la fibra de media vuelta vienen de \(D\),
no de las dos direcciones izquierdas restantes en \(P_+\).
No asigna las fases de un tres-puntos.

En \(C^{-1}\) queda fija la diagonal de los tres \(D_i\);
tiene Gram reescalado por tres. En \(C^4\) se añade \(P_-\)
y el pegado binario soportado en esas cuatro piezas añade
índice cuatro a la suma diagonal: queda \(324\cdot12/16=243\).

## 3. La cubierta de seis hojas restringe el retículo de períodos

La cubierta cíclica de la esfera ramificada por
\((5,4,3)\bmod6\) tiene género uno por
Riemann–Hurwitz: las contribuciones de ramificación son
\(5+4+3=12\) para seis hojas. El punto de ramificación total
fija un origen de la curva elíptica. La transformación de
cubierta tiene multiplicador primitivo de orden seis y actúa
en el retículo de períodos con polinomio \(X^2-X+1\).
De manera equivalente, para \(\zeta=e^{2\pi i/6}\) el grupo
triangular euclídeo se genera por
\[
  a=(\zeta^5,0),\qquad b=(\zeta^4,\zeta),\qquad
  c=(\zeta^3,1).
\]
El producto es uno y \(ca^3\) es la traslación por uno.
Su conjugado por \(a\) genera la otra traslación. El
retículo generado es \(\mathbb Z[\zeta]\).

Para períodos integrales homogéneos de una aplicación
equivariante de esa cubierta (o diferencias de dos períodos
con los mismos datos afines), el homomorfismo de períodos
satisface \(\Phi_6(C)=0\) en su imagen. En el bloque \(Q\)
ésta vive en
\[
 Z = Q\cap \ker(C^2-C+1)=D\oplus P_+ .
\]
No hay período homogéneo derecho en \(Q\), ni en los
tres \(D_i\). Tampoco hay una clase binaria mixta entre
estos dos sumandos izquierdos: necesitaría soporte de tamaño
dos. Los valores posibles del período en ausencia de
otras restricciones integrales quedan parametrizados por el
valor \(v\in Z\) sobre el generador uno. Los representantes
de las partes móviles de los giros locales se incrementan
por \(0,Cv,v\), respectivamente, en la normalización de \(a,b,c\).

La verificación con el retículo padre, y no con el
subretículo ortogonal, da
\[
\begin{array}{c|c|c}
 A & Z\cap Q(1-A) & \text{índice en }Z\\
 \hline
 C^{-1}&Z&1\\
 C^4&D(1-C^4)\oplus P_+ &9\\
 C^3&2D^*\oplus P_+&4 .
\end{array}
\]
Así un cambio de \(v\) por un vector de \(P_+\) no cambia
**ninguna** de las clases locales de traslación, aunque sí
puede cambiar las fases y la acción clásica. En la pata
de orden tres esto se debe al pegado ternario: la proyección
de un vector integral de \(Q\) puede tener una componente
de tercios en \(P_+\) que gira, compensada por su componente
en \(P_-\), que queda fija. En la pata de orden dos se debe
a \(2T^*=T\). Estos índices no cuentan términos ni fijan
los desplazamientos afines de un vértice concreto.

## 4. Los levantamientos locales tampoco dan la parte impar

Para cada generador \(\gamma\) de \(P_+\) y cada torsión
\(A\) de la tabla, resuelvo sobre \(Q\) la ecuación
\(\gamma=y(1-A)\). En la convención del
[cociclo de signos](../../src/strings4d/mixed_six_phase.py) los
levantamientos compatibles de los ocho desplazamientos quirales
satisfacen
\(\eta_A(y)=\eta_A(-y)\bmod1\), con valores cero o \(1/2\).
Además \(\eta_A\) es trivial en el retículo fijo completo,
así que el resultado no depende del preimagen elegido.
Por la forma cuadrática más un carácter de \(\eta_A\), la
diferencia \(\eta_A(y)-\eta_A(-y)\) es lineal; basta
comprobar los dos generadores. En la fórmula de monodromía
local, los términos restantes al momento fijo cero son
cuadráticos en \(y\) y también pares. La comparación vale
en esta convención y con esos levantamientos; no identifica
los normalizadores de un tres-puntos.

Por tanto, ponderar únicamente por esos escalares locales
y una acción cuadrática centrada en el origen haría que la
suma de **una** derivada se cancelase. Si hay contribución del
plano deberá venir de una fase relativa al transportar las
tres patas o de datos afines que desplacen el origen del
sumatorio. No se puede deducir esa fase relativa a partir
del signo de los levantamientos locales. En particular, esto
no extiende la cancelación a todo el cúbico.

## 5. Próxima prueba

El único plano donde queda una derivada sin calcular tiene
Gram \(\left(\begin{smallmatrix}4&-2\\-2&4\end{smallmatrix}\right)\).
No tiene vectores racionales de norma dos: si
\(a,b,c\) son enteros primitivos, la ecuación
\(2(a^2-ab+b^2)=c^2\) obliga primero a que \(c\) sea par y
después a que \(a,b\) lo sean. No se puede reciclar un punto
de realce \(A_{2,1}\) en ese span mediante una cubierta
conmensurable. Tampoco hay una deformación interna de \(T\)
que conserve \(C\) y cambie sus dos polarizaciones: la positiva
tiene polinomio \(\Phi_6\), la negativa \(C=-1\).

Falta fijar el **peso complejo** de los períodos de \(P_+\)
en el tres-puntos y comprobar la parte impar necesaria para
una derivada. El hecho de que \(v\) y \(-v\) tengan las mismas
clases locales no basta para identificarlos en el correlador
con fases. Por ahora no se ha probado que ninguno de los
dos coeficientes cruzados sea cero o distinto de cero.

[Código](../../src/strings4d/mixed_six_rotation_hexacode.py),
[prueba exacta sobre los ocho casos](../../tests/test_mixed_six_rotation_hexacode.py).
