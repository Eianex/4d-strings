# Orden 6: rango dos y razón exacta de los Yukawas elípticos

**13 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** cociente exacto en normalización unitaria de dos puntos,
por identidad de corriente y contracción de osciladores libres.
No se calcula la escala absoluta ni la supervivencia tras
reajustar el vacío FI.

En el punto norma 12, \(w=+1/2\), los estados marcados de grados
\(1/6,1/3,1/2\) tienen
[dos acoplamientos de árbol no nulos](MIXED-SIX-A24-PHI6-ELLIPTIC-YUKAWA.md).
No son dos entradas relacionadas por un simple cambio de fase:
la matriz en el subespacio marcado tiene rango dos. Además,
al mover una raíz entre dos patas se cancela el desconocido
valor de todos los bloques de vacío. Sólo queda comparar
dos contracciones de un oscilador. El resultado es
\[
 \frac{|Y_{\Phi_2}|}{|Y_{\Phi_3}|}
       =\frac{2}{\sqrt3}.
\]
En el numerador se excita la pata de orden 2 en Φ2; en el
denominador se excita la de orden 3 en Φ3.

## 1. Qué matriz se mide

Fijamos el \(P\) marcado, todas las cargas externas a Φ6
según el [punto elíptico](MIXED-SIX-A24-PHI6-ELLIPTIC-YUKAWA.md),
y la polarización física derecha de cada pata.
Los momentos fijos de \(Q,A\) recorren sus órbitas de
longitudes 2 y 3. En esta sección sólo se cuenta la fibra
de esas órbitas, no todos los estados del modelo con las
mismas cargas del grupo visible.

Para \(Q\), cada uno de los dos modos originales de
frecuencia \(1/3\), en Φ6 o Φ3, da una línea. En el Cartan
elíptico sus cargas son \(-4/3\) y \(2/3\).
Para \(A\), el grado total \(1/2\) permite seis columnas:
las cargas \(\pm1/2\) con una creación en el signo de Φ2,
las mismas dos con una creación en el bosón reflejado
\(c\), y las cargas \(\pm3/2\) sin creación en el
Cartan nuevo. Cada columna tiene multiplicidad uno a los
momentos fijados. La proyección por el estabilizador no las
reduce: en el Cartan anterior hay tres modos de
frecuencia \(1/2\) y un doblete de suelo con el mismo
carácter de \(g^3\) a peso fijo, y la acción de \(g^3\)
en todos esos modos es −1. En el nuevo Cartan
\(\pm3/2\) cambian el peso del exponente en \(1/2\);
los otros cuatro estados lo añaden con un oscilador.
El cambio de Cartan es unitario.

Imponer \(q_P+q_Q+q_A=0\) deja tres entradas potenciales.
La fila \(q_Q=-4/3\) sólo permite \(q_A=+1/2\): la
creación de \(c\) da cero porque \(Q\) tiene momento \(c\)
cero, de modo que queda sólo la creación de signo.
La fila \(q_Q=+2/3\) exige \(q_A=-3/2\), con una sola
columna posible. Cada fila tiene una entrada no nula,
en columnas distintas. El rango dos se refiere a esta
matriz \(2\times6\); cuatro direcciones de \(A\) están en
su núcleo. Las columnas pueden ordenarse, ortonormalmente,
por la carga y localización de la creación. El cero en
el doble reparto de Φ6 ya estaba
[identificado](MIXED-SIX-A24-PHI6-CURRENT.md).

## 2. Un solo factor de vacío en módulo

Para comparar los coeficientes sin calcular su magnitud,
quitamos sólo la creación externa a Φ6 en cada caso.
Es un paso en el correlador de la cuerda; no
interpretamos las patas auxiliares como estados físicos
sin masa. Las dos ternas de momentos en la recta fija
de \(b\), con \(b^2=2\), son
\[
 (p,q,a)=(5b/12,-2b/3,b/4),\qquad
          (p,q+b,a-b).
\]
Todos los demás momentos, las etiquetas derechas y los
estados internos de vacío son los mismos. La raíz \(b\)
pertenece al retículo izquierdo, es fija **linealmente**
por \(g'\) y no tiene componente fuera de la recta \(b\).
Su operador es un exponente con monodromía toral, no una
nueva creación torcida en las otras direcciones.

Insertamos \(e^b(z)\) entre \(Q(0)\) y \(A'(1)\), con
\(A'=A-b\) en el momento de la recta y \(P\) en infinito.
Conserva el momento total. La identidad de la corriente
de \(b\), o directamente la ecuación de traslación de un
vértice exponencial, da para el bloque izquierdo
\[
    K\,z^{(b,q)}(z-1)^{(b,a-b)}
         =K\,z^{-4/3}(z-1)^{-3/2}.
\]
No hay otro factor dependiente de \(z\): la derivada
de \(e^b\) es el producto normal con la corriente de \(b\),
y las demás direcciones ven la identidad. El exponente
puede adquirir una fase al continuar una rama, pero
su módulo cambia igual en los dos límites tras retirar
las potencias de las singularidades.

Al llevar \(z\) a 0 y a 1 se obtienen las dos ternas
de vacío. El operador de cero modo de \(e^b\) en las
fibras de momento es unitario con la normalización
de red de dos puntos: el operador de \(e^{-b}\) es
su adjunto hasta fase y el término identidad de su
producto tiene módulo uno. En las fórmulas de
[Bakalov y Kac, arXiv:math/0402315](https://arxiv.org/abs/math/0402315),
(4.26)–(4.30), al ser \(b\) fijo no aparece una
renormalización de osciladores torcidos en ese operador.
Los coeficientes de ambas ternas tienen por tanto
**igual módulo**. Esto es más fuerte que su no
anulación por separado, pero no fija una fase relativa
independiente de las elecciones de campos.

## 3. Los dos factores de creación

En un bloque con dos torcidos inversos, ponemos sus
vacíos en cero e infinito y el exponente \(V_u\) en
uno. Para un oscilador de frecuencia \(r>0\) con
polarización unitaria \(e\), el estado normalizado es
\(a_{-r}(e)|0\rangle/\sqrt r\), con el conjugado
apropiado si \(e\) es complejo. El conmutador de
\(a_r\) con \(V_u(1)\) da el factor \((e,u)\).
Si la creación está en la otra pata, la conmutación
puede cambiar signo o conjugar el factor, no su módulo.
La fórmula de conmutador
[Bakalov y Kac, ec. (4.24)](https://arxiv.org/abs/math/0402315)
es el cálculo local de ese factor. Las permutaciones de
\(0,1,\infty\) tienen derivadas locales de módulo uno
en sus coordenadas estándar. El uso de esas posiciones
para los dos bloques no introduce un cociente de
normalizaciones.

* Para \(Y_{\Phi_2}\), \(r=1/2\) y la componente de
  signo izquierda del exponente \(Q\) tiene norma
  cuadrada \(1/3\). Sale \(\sqrt{2/3}\).
* Para \(Y_{\Phi_3}\), \(r=1/3\) y el exponente de \(A\)
  tiene norma cuadrada izquierda \(1/3\) en el plano
  real. Su proyección a la polarización compleja unitaria
  tiene norma cuadrada \(1/6\). Sale \(1/\sqrt2\).

Los otros factores, incluyendo la parte fermiónica,
el acoplamiento derecho y \(\sqrt6\) por la órbita
normalizada, son comunes en módulo. Así los dos valores
singulares de la matriz marcada son proporcionales a
\(\sqrt{2/3}\) y \(1/\sqrt2\), con el mismo factor no
nulo. El cociente es \(2/\sqrt3\) (aprox. 1,155):
el reparto que excita el modo reflejado tiene
aproximadamente un 15,5 % más de amplitud, no un
15,5 % más de probabilidad.

## 4. Alcance

El rango dos no se queda aislado en un punto.
En el disco de Φ6, las patas marcadas mantienen
los grados de oscilador y los momentos fijos de
sus sectores, que no contienen Φ6 en el Cartan
original. Los dos y seis estados respectivos se
pueden seguir por su espacio de osciladores y por
la misma proyección de órbita. Los correladores
normalizados varían continuamente con esta
deformación marginal; un menor no nulo de orden
dos sigue no nulo en un entorno del punto.
Esto no fija cuánto mide ese entorno ni afirma que
la razón \(2/\sqrt3\) valga fuera del punto elíptico.
Tampoco prueba que los campos sobrevivan en un
vacío reajustado, ni deduce 4D.

**Reproducción de la aritmética:** PYTHONPATH=tests:src
python -m unittest test_mixed_six_a24_phi6_elliptic_ratio.
