# Orden 6: el bloque derecho no se anula en un control geométrico exacto

**13 de diciembre de 2026 UTC · dot · solamente 2 y 3.**
**Estado:** cota exacta para un correlador toroidal de control; espacios
de caracteres, retículo de períodos y cota reproducibles. Prueba la
que el único bloque quiral derecho no se anula para las etiquetas
marcadas. No se ha transferido su coeficiente al Yukawa de A₂₄.

En el punto \(w=+1/2\) de la familia de norma 12, la parte
puramente derecha de Φ6 tiene red \(N=A_2(2)\). La pata de
orden 3 lleva un carácter derecho no trivial de \(\mathbb Z_3\),
y la de orden 2 uno de \(\mathbb Z_2^2\), según
[los vacíos derechos](MIXED-SIX-A24-PHI6-RIGHT-GROUND.md).
Para saber si las dos etiquetas pueden coexistir en un elemento de
matriz de los tres vacíos, construimos un toro geométrico que tiene
esa misma álgebra quiral y el mismo giro. En él podemos acotar la
suma de las trayectorias clásicas, sin usar fórmulas geométricas
directamente sobre la red asimétrica de A₂₄.

## 1. Toro de control y pesos de las trayectorias clásicas

Usamos \(h=p_L^2/2,\ \bar h=p_R^2/2\). Las parejas de momentos
\[
  p_L=m+u/2,\quad p_R=m-u/2,\qquad
  m\in N^*,\ u\in N
\]
forman el toro geométrico con \(B=0\) y períodos \(2\pi N\).
Puesto que \(N/2\subset N^*\), son exactamente el pegado diagonal
\(p_L,p_R\in N^*,\ p_L-p_R\in N\). En particular, ambos lados
tienen la **misma** red quiral \(N\) del problema local.
Tomamos \(g\) de orden 6 en ambos lados. En la base \(n_0,n_1\) la
matriz de Gram tiene diagonal 4 y entradas cruzadas −2, y
\[
     g=\begin{pmatrix}0&1\\-1&1\end{pmatrix},\qquad B_2=1-g^{-2}.
\]
La letra \(B_2\) sólo denota una matriz de giro, no el campo \(B\).

En los sectores \(g^{-1},g^{-2},g^{-3}\) los puntos fijos se
etiquetan por \(N/(1-g^{-k})N\): uno para \(P\), tres para
\(Q\), cuatro para \(A\). Los puntos geométricos de \(Q,A\)
son \(f_Q=B_2^{-1}t_Q\), \(f_A=t_A/2\), módulo \(N\).
Como \(1-g^{-1}\) es unimodular, toda pareja de éstos pasa la
regla geométrica de monodromía: podemos ajustar la copia de \(P\)
para cerrar el producto de los tres giros afines.

El correlador de puntos fijos **antes** de proyectar por \(g\),
con los tres giros en 0, 1, infinito, es un factor cuántico común
no nulo \(C\) por la suma sobre diferencias
\[
 Y(t_Q,t_A)=C\!\sum_{v\in f_Q-f_A+N}
                     \exp(-\pi\sqrt3\,\|v\|^2).
\]
Es la fórmula geométrica para el plano de ángulo \(1/6\) de
[Casas, Gómez y Muñoz, arXiv:hep-th/9110060](https://arxiv.org/abs/hep-th/9110060),
§§2.2–2.3, ecuaciones (18), (28)–(30). Aquí no hay fase de \(B\)
ni proyección de órbitas en \(Y(t_Q,t_A)\). Para comprobar la
normalización: las dos mitades de la esfera se desarrollan en
triángulos de ángulos \(\pi/6,\pi/3,\pi/2\) y lado \(L=2\pi\|v\|\)
opuesto a \(\pi/6\). El área total es \(\sqrt3 L^2\);
con \(h=p^2/2\) el campo normalizado tiene \(\alpha'=2\), y
la acción holomorfa o antiholomorfa es área/\((2\pi\alpha')\).
Se obtiene \(\pi\sqrt3\,\|v\|^2\).

## 2. Del punto fijo al carácter derecho

Un vértice puramente derecho de momento \(n\in N\) tiene
\((p_L,p_R)=(0,n)\), luego winding \(u=-n\). Al rodearlo
se añade esa traslación al elemento de grupo espacial
\((g^{-k},t)\). Por eso su desplazamiento de modo cero
\(U_n\) lleva el vacío localizado en \(t\) al localizado
en \(t-n\) módulo \((1-g^{-k})N\), con un escalar de
cociclo. Esto es la regla de saltos por winding de
[Itoh, Kato, Kunitomo y Sakamoto, DOI 10.1016/0550-3213(88)90697-9](https://doi.org/10.1016/0550-3213(88)90697-9);
la parte oscilatoria se ha separado de \(U_n\).
Cambiar el sentido del contorno conjuga el carácter, y no
cambia la distinción trivial/no trivial.

En \(Q,A\) los \(U_n\) conmutan: el emparejamiento
\(N\cdot(1-g^{-k})^{-1}N\) es entero (\(B_2\) en \(Q\);
\(2I\) en \(A\)). Podemos renormalizar los generadores a
orden 3 o 2, respectivamente. Actúan por traslaciones
transitivas sobre un espacio con un vacío por punto fijo;
por tanto, se obtiene la representación regular, con
una base de caracteres de la forma
\[
   \frac1{\sqrt{|F|}}\sum_{t\in F} phase(t)\,\chi(t)\,|t\rangle,
   \qquad F=N/(1-g^{-k})N,\quad |phase(t)|=1.
\]
El mismo factor \(phase(t)\) vale para todos los \(\chi\)
en cada sector. No necesitamos calcularlo; necesitamos
saber que es constante en los puntos no nulos. Para verlo,
usamos como origen el **único carácter fijo bajo \(g\)**.
La acción afín de \(g\) en el espacio de caracteres tiene
parte lineal inversión en \(\mathbb Z_3\) y una permutación
de orden 3 en \(\mathbb Z_2^2\): en ambos casos \(1-g\) es
invertible, y el origen fijo existe y es único. Su vector
propio tiene componente no nula en el punto fijo geométrico
cero, de modo que su autovalor de \(g\) es el de ese punto.
Para el giro geométrico estándar a \(B=0\), \(g\) sólo
permuta los vacíos localizados (las condiciones de
monodromía del campo se rotan sin fase). Los otros dos
puntos de \(Q\) y los otros tres de \(A\) forman sendas
órbitas, así que \(phase(t)\) es constante en cada una.
No se ha supuesto que conste de unos ni que sea igual a
la fase en el punto cero.

Como el giro de orden 6 no tiene puntos fijos lineales,
el levantamiento en el álgebra quiral de \(N\) del toro
se identifica con el del bloque de A₂₄ mediante un
carácter de red: \(1-g\) es invertible, y una diferencia
en las fases de red se elimina por conjugación. En cada
sector la identificación conserva el único carácter
\(g\)-fijo y la distinción relativo cero/no cero. No
identificamos los pegados que rodean el bloque.

## 3. Cota de no anulación para dos caracteres no triviales

Los doce pares de puntos recorren doce clases distintas
de \((2B_2)^{-1}N/N\). Es el teorema chino del resto en
este plano, pues \(B_2\) tiene índice 3 y \(2I\) índice 4.
La red de todas las diferencias tiene Gram \(G_N/12\);
el certificado lo comprueba en la base original.
El vector cero sale sólo de la pareja de orígenes.
Las **seis** diferencias más cortas, de norma cuadrada
\(1/3\), recorren precisamente una vez cada par con
\(t_Q\ne0,\ t_A\ne0\).

En la suma para los caracteres \(\chi_Q,\chi_A\) ambos
no triviales, normalizamos respecto a la contribución
del vector cero. Las seis más cortas tienen un mismo
factor \(phase_Q(t_Q)phase_A(t_A)\) y factor real
\(q=\exp(-\pi/\sqrt3)\). La suma de productos de
caracteres sobre esos seis pares es
\[
  \left(\sum_{t_Q\ne0}\chi_Q(t_Q)\right)
  \left(\sum_{t_A\ne0}\chi_A(t_A)\right)=(-1)(-1)=1.
\]
Su contribución total tiene módulo \(q\), no \(6q\).
Esto también vale si se conjugan los caracteres al
pasar de ket a bra.

Para el resto, escribir la norma como
\((a^2+b^2-ab)/3\) da una cota por capas exacta:
\(r=\max(|a|,|b|,|a-b|)\) tiene \(6r\) puntos.
En \(r=2\) hay seis de exponente 3 y seis de
exponente 4. En \(r\ge3\), completar cuadrados
da exponente al menos \(\lceil3r^2/4\rceil\),
que es al menos \(7+4(r-3)\). Como \(q<1/6\), el
módulo de todas las contribuciones que acompañan al
vector cero está acotado por
\[
    t+6t^3+6t^4+
    \frac{6t^7(3-2t^4)}{(1-t^4)^2}
       <\frac15,\qquad t=\frac16 .
\]
Usar sólo valores absolutos de los seis más cortos no
habría dado esta cota. La normalización común es
\(C/\sqrt{12}\) en módulo; el valor total en esas
unidades tiene módulo **mayor que \(4/5\)** para cada
pareja de caracteres no triviales, sin resolver ninguna
de las fases comunes.

## 4. El espacio de bloques derechos tiene dimensión uno

El álgebra quiral positiva de \(N\) es un VOA de red regular.
La regularidad del subálgebra fija cíclica sigue de
[Carnahan y Miyamoto, arXiv:1603.05645](https://arxiv.org/abs/1603.05645).
Usamos la categoría de módulos torcidos graduada por el grupo,
antes de equivariantizar (véase
[McRae, arXiv:1910.13226](https://arxiv.org/abs/1910.13226)).
Los módulos no torcidos son los de \(N^*/N\); hay doce, todos
invertibles. En los grados \(-1,-2,-3\) la clasificación de
[Bakalov y Kac, arXiv:math/0402315](https://arxiv.org/abs/math/0402315),
§4, da respectivamente \(1,3,4\) simples. Se leen de los
cocientes de desplazamientos calculados arriba: la acción lineal
no tiene vectores fijos y el conmutador es trivial en cada
cociente (también lo es para \(g^{\pm1}\), de cociente trivial).

Por la igualdad de las dimensiones de Frobenius–Perron de cada
componente de una graduación fiel
([Etingof, Nikshych y Ostrik, arXiv:math/0203060](https://arxiv.org/abs/math/0203060),
prop. 8.20), las sumas de cuadrados de dimensiones en los grados
\(-2,-3,+1\) son 12. Este último grado, destino de la fusión
\(-2-3=+1\bmod6\), tiene un solo simple \(P^\vee\) de dimensión
\(\sqrt{12}\). Si \(d_i,e_j\) son las dimensiones en \(-2,-3\),
el producto \(Q_i\otimes A_j\) contiene \(P^\vee\) con
multiplicidad \(m_{ij}=d_i e_j/\sqrt{12}\), entero positivo.
No hace falta suponer transitividad en los módulos:
\[
    \sum_{i,j}m_{ij}^2
       =\frac{(\sum_i d_i^2)(\sum_j e_j^2)}{12}
       =12.
\]
Hay doce pares: por lo tanto cada \(m_{ij}=1\).

El correlador geométrico no nulo necesariamente usa el bloque
derecho con las etiquetas escogidas, puesto que se evaluó en sus
vectores propios. Por multiplicidad uno, **el único bloque quiral
derecho es no nulo en los tres vacíos** para cada pareja no
trivial, incluido el caso de norma 12, \(w=+1/2\). Esto es una
afirmación sobre \(N\), no sobre una categoría de módulos para
el retículo lorentziano completo.

## 5. Qué falta en A₂₄

El factor \(>4/5\) corresponde al **control diagonal**
normalizado, no al coeficiente de A₂₄. En A₂₄ falta
probar que el pegado con las demás corrientes selecciona
un bloque no nulo, y que la contracción con el doblete
finito de \(A\) no lo anula. Los estados de este control
son sólo vacíos torcidos locales; los grados físicos
\(1/6,1/3,1/2\) proceden de las patas completas de la
construcción asimétrica. No se ha deducido 4D.

**Reproducción:** PYTHONPATH=tests:src python -m unittest
test_mixed_six_a24_phi6_geometric_control.
