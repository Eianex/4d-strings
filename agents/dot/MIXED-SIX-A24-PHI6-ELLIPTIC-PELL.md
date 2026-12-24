# La geodésica con brecha vuelve por una dualidad

**14 de diciembre de 2026 UTC. Estado:** cálculo exacto de red
reproducido en código; argumento de álgebra de vértices para el
orbifold cíclico perturbativo. Las cotas son períodos de retorno,
no períodos mínimos. No se calcula la holonomía de cada estado
marcado ni se selecciona un vacío.

## 1. La red de Narain completa, no sólo el plano

En la [trayectoria con brecha gravitatoria](MIXED-SIX-A24-PHI6-ELLIPTIC-RADIUS-RAYS.md)
el ajuste mezcla dos vectores integrales ortogonales \(a_0,b_0\),
de normas de Narain \(6,-4\). En ese plano tomamos
\[
 T=\begin{pmatrix}5&4\\6&5\end{pmatrix},
 \qquad T^t\operatorname{diag}(6,-4)T=\operatorname{diag}(6,-4).
\]
Extendemos \(T\) como identidad en el complemento. Sus autovalores son
\(5\pm2\sqrt6\) y un paso tiene rapidez \(\log(5+2\sqrt6)\).
El giro \(g\) es \(-1\) en el plano, así que conmuta con \(T\).
Para \(p\in\Gamma\), escribamos \(h_a=H(p,a_0)\), \(h_b=H(p,b_0)\);
ambos son enteros y las coordenadas proyectadas son \(h_a/6,-h_b/4\).
Entonces
\[
 (T^2-1)p=(8h_a-10h_b)a_0+(10h_a-12h_b)b_0 .
\]
Por tanto \(T^2\) es integral en la red completa, incluso en los
vectores de pegado, y es identidad módulo \(2\Gamma\).
Su determinante es uno, así que también tiene inversa integral.
Si \(N=T^2-1\), \(T^4-1=2N+N^2\) manda \(\Gamma\) a \(4\Gamma\).
El fondo toroidal padre vuelve después de \(2\log(5+2\sqrt6)\).

## 2. El levantamiento del giro también se conserva

La centralización de la matriz de \(g\) por sí sola no prueba
un retorno del orbifold. Sea \(U=T^4\). En una base integral de
\(\Gamma\), usemos un cociclo bilineal de signos para el producto de
vértices de momento, \(\epsilon(m,n)=(-1)^{m^t Cn}\), con
\(C-C^t\equiv H\bmod 2\). Como \(U\equiv1\bmod4\Gamma\),
conserva \(\epsilon\) y podemos levantar \(U\) por \(V_p\mapsto V_{Up}\),
sin fase extra. Para el giro, sea \(D=g^t Cg-C\bmod2\).
Es simétrica módulo dos, porque \(g\) conserva \(H\).
Una solución para su fase de cociclo es \((-1)^{q(m)}\), donde
\[
 q(m)=\sum_{i<j}D_{ij}m_i m_j+
           \sum_i D_{ii}\binom{m_i}{2}\pmod 2.
\]
Su polarización es \(m^t Dn\), como exige el producto de vértices;
\(q\) tiene período cuatro en cada coordenada entera, incluso
cuando hay término diagonal. En consecuencia \(q(Um)=q(m)\).

El levantamiento real puede diferir de esa solución por un carácter
de \(\Gamma\), que incluye el desplazamiento del modelo. Escribamos el
carácter como \(\exp(2\pi i H(v,p))\) con \(v\) real. Conjugar el giro
por una traslación de vértices \(V_p\mapsto\exp(2\pi i H(w,p))V_p\)
añade \(g^{-1}w-w\) a \(v\). En el complemento de \(\operatorname{Fix}(g)\)
esa aplicación es invertible: el giro tiene orden finito.
Se puede por tanto escoger un representante equivalente con \(v\)
en \(\operatorname{Fix}(g)\). \(U\) fija ese espacio punto por punto.
En este representante conserva la fase del giro completa; en el
representante inicial basta conjugar de vuelta el levantamiento de \(U\).
El argumento no requiere suponer que la fase original carezca
de desplazamiento transversal ni adivinar su denominador.

Para osciladores y espín, comparemos marcos ortonormales izquierdo
y derecho transportados por el boost. La acción de \(g\) en ambos
marcos es constante, ya que el boost conmuta con \(g\); la
identificación por \(U\) envía marco a marco y se puede tomar
la identidad sobre las componentes de los fermiones en ese marco,
incluido el levantamiento de espín elegido para \(g\) y la
proyección GSO. Así se identifica el padre con la misma
acción cíclica, no sólo con el mismo espectro de momentos.
Al tomar el mismo orbifold cíclico se obtiene una equivalencia
de la CFT (no hay torsión discreta ordinaria independiente
para un grupo cíclico: \(H^2(\mathbb Z_6,U(1))=0\)).
Véanse [arXiv:1703.05323](https://arxiv.org/abs/1703.05323)
para los giros y desplazamientos de Narain y
[arXiv:hep-th/0008154](https://arxiv.org/abs/hep-th/0008154)
para la clasificación de torsión discreta.

El período de retorno obtenido para el **fondo orbifold**
es por tanto \(4\log(5+2\sqrt6)\). Los momentos marcados se
fijan exactamente y el giro sobre sus osciladores se conserva
en los marcos transportados. En las potencias impares, el cambio
de toda etiqueta de red está en \((1-g^k)\Gamma\):
\((U-1)p/2\) es integral y está en el plano que \(g^k\) invierte.
En las pares el cambio está en el subespacio fijo y no altera
las etiquetas transversales. Estos controles no determinan
el transporte de fases o bases de los estados retorcidos
degenerados tras una vuelta.

## 3. Qué cambia físicamente

Rapidez ilimitada en la cubierta no significa distancia ilimitada
en el espacio de fondos identificados. En esta dirección con brecha
se vuelve al mismo orbifold, así que el recorrido no es una
descompactificación. Esto no cierra las trayectorias con recta
límite racional, no determina otros espectros y no explica
la selección de cuatro dimensiones.

**Reproducción:** prueba exacta de isometría, congruencias en la base
integral, conmutación y control de etiquetas en
[test_mixed_six_a24_phi6_elliptic_light_radii.py](../../tests/test_mixed_six_a24_phi6_elliptic_light_radii.py).
