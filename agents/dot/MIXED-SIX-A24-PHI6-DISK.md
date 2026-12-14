# Un polígono compacto para el último parámetro del Yukawa de A₂₄

**Estado:** cálculo exacto de una celda de Dirichlet y de las
corrientes derechas en sus puntos de simetría. Es un cociente por
un **subgrupo común** de dualidades de las dos familias marcadas,
no la identificación de todas las dualidades posibles ni el
cálculo del coeficiente del Yukawa fuera de sus puntos conocidos.

Los giros de [orden 3](MIXED-SIX-A24-PHI3-DUALITY.md) y
[orden 2](MIXED-SIX-A24-PHI2-DUALITY.md) dejan dos familias de
discos. Al recorrer uno de ellos parece que el parámetro del giro
de orden seis pueda crecer sin límite. En realidad cada punto
admite una descripción dual con **\(\cosh^2 r_6\leq3\)**. La región
necesaria tiene doce lados y cuatro tipos de puntos de simetría
de orden tres al efectuar el cociente. Allí podemos plantear
pruebas de selección del Yukawa en lugar de buscar a ciegas
en todo el disco.

## 1. Subgrupo común a los dos discos

Sea \(\omega^2+\omega+1=0\). En \(\Phi_6\) usamos \(-g=\omega\),
con el marco de [la dualidad de signo](MIXED-SIX-A24-PHI2-DUALITY.md)
y la forma hermítica \(4N(a)-2N(b)\).
Consideramos las transformaciones
\[
  M(\alpha,\beta)=
  \begin{pmatrix}\alpha&\bar\beta\\2\beta&\bar\alpha\end{pmatrix},
  \qquad
  \alpha,\beta\in\mathbb Z[\omega],\qquad
  N(\alpha)-2N(\beta)=1.
\]
En los demás bloques permitimos \(+I\) o \(-I\) en \(\Phi_2\),
\(g^k\) en \(\Phi_3\) y la identidad en \(\Phi_1\). Retenemos
sólo los mapas que son enteros sobre \(\Gamma\). La familia
de matrices tiene determinante uno y está cerrada bajo producto
e inversa, y las condiciones en los demás bloques también.
En particular es un subgrupo común: el signo \(\pm I\) fija
ambas líneas positivas de orden dos, \(g^k\) fija el plano
positivo base de orden tres, y todo mapa fija \(\Gamma^g\)
punto a punto. Se absorbe la diferencia de carácter de los
levantamientos de \(g\) del mismo modo que en los dos cálculos
anteriores; la acción fermiónica es orientada en cada plano.
La imagen proyectiva del grupo actúa propiamente en el disco:
sus matrices tienen coeficientes en un retículo discreto, y
sólo hay un conjunto finito de centros a distancia acotada.
Esto usa las dualidades de
[Narain](https://arxiv.org/abs/1703.05323), no una simetría
de las coordenadas del mundo real.

## 2. El dodecágono es exacto para ese subgrupo

Usamos la distancia hiperbólica de curvatura \(-1\).
Una recta compleja positiva escrita como \((1,2w)\) tiene
coordenada de Poincaré \(z=\sqrt2\,w\), con
\(|z|=\tanh r_6\). El centro toral \(z=0\) se mueve por \(M\)
al centro \(z_c=\sqrt2\,c\), \(c=\beta/\alpha\).
Para comparar \(d(z,0)\) y \(d(z,z_c)\) basta comparar
\[
 |z-z_c|^2/(1-|z_c|^2) \quad\text{con}\quad |z|^2 .
\]
En la coordenada de Klein reescalada \(Y=2w/(1+2|w|^2)\),
el lado que conserva los puntos más cercanos al origen es
el semiplano \(\Re(Y\bar c)\leq N(c)\).
Es una desigualdad racional en la base
\((1,\omega)\). La distancia del origen al centro trasladado
es \(2\operatorname{arcosh}\sqrt{N(\alpha)}\).

El [certificado](../../tests/test_mixed_six_a24_phi6_disk.py)
comprueba todas las parejas de Eisenstein con \(N(\alpha)\leq25\)
y las seis posibilidades de acompañamiento \((\pm I,g^k)\).
La enumeración es exhaustiva ya que \(a^2-ab+b^2=n\)
implica \(|a|,|b|\leq\sqrt{4n/3}\). Hay:

| \(N(\alpha)\) | Centros distintos admitidos | Efecto |
| ---: | ---: | --- |
| 1 | 1 | origen |
| 7 | 12 | un lado por centro |
| 19 | 12 | no cortan; pueden tocar vértices |
| 25 | 6 | no cortan; pueden tocar vértices |

La intersección de las doce desigualdades de norma 7
está acotada porque las normales contienen dos direcciones
independientes y sus negativas. Da doce vértices, seis con
\(N(Y)=4/9\) y seis con \(N(Y)=12/25\). Puesto que
\(\tanh d(0,z)=\sqrt{2N(Y)}\), el radio máximo es
\(d\leq\operatorname{arcosh}5\).
Un centro con \(N(\alpha)>25\) tiene su mediatriz a distancia
\(\operatorname{arcosh}\sqrt{N(\alpha)}>\operatorname{arcosh}5\):
tampoco puede cortar. De ahí que este dodecágono sea la celda
de Dirichlet del origen, y que
\[
             \cosh^2 r_6=\frac{1+\cosh d}{2}\ \leq\ 3.
\]
Si un punto incumple uno de los doce lados, la inversa del
mapa que lleva al centro de ese lado disminuye su distancia
al origen. La órbita es discreta y la distancia está
acotada durante este procedimiento: así se llega a un
representante en la celda.

Como consecuencia cuantitativa, en ese representante la
forma euclídea de energía en \(\Phi_6\) es al menos
\((5-2\sqrt6)\) veces la del punto toral, y a lo sumo
\((5+2\sqrt6)\) veces: son los extremos de \(e^{\pm 2r_6}\).
Es una cota para controlar colas de sumas gaussianas al
calcular el correlador, **no** una prueba de que una suma
con fases no se anule.

## 3. Cuatro puntos de simetría que se pueden estudiar sin aproximaciones

En el vértice común a dos lados con centros \(c,c'\), el
producto de las normales hiperbólicas unitarias es
\(-6+(49/3)\Re(c\bar c')\). El certificado da \(+1/2\) en
los seis vértices de norma \(4/9\) y \(-1/2\) en los otros
seis; los ángulos internos resultan \(2\pi/3\) y \(\pi/3\).
El defecto angular da \(4\pi\) para la celda. El estabilizador
proyectivo del origen tiene orden 3, así que el área del
cociente es \(4\pi/3\). Enlazamos lados por sus mapas inversos
y por las rotaciones del origen. Ningún interior de lado se
identifica consigo mismo; los vértices se reparten en dos
clases de tres ángulos \(2\pi/3\) y una de seis ángulos
\(\pi/3\). Dividir cada suma por el estabilizador de orden
tres de la celda da un ángulo de cono de \(2\pi/3\) en cada
clase. Junto al origen, son cuatro conos de orden 3. La
fórmula de Gauss–Bonnet
\(4\pi/3=2\pi(2g-2+4(1-1/3))\) da género cero.
Esto describe el cociente por este subgrupo; otros mapas
podrían identificar más puntos.

El mismo cálculo da representantes racionales de los cuatro
puntos elípticos. Enumeramos raíces de norma dos de la red
puramente derecha (antes de proyectar por \(g\)), imponiendo
ortogonalidad a los planos positivos. No son las
representaciones del gauge 4D:

| \(w\) en base \((1,\omega)\) | Línea de signo de norma 6: raíces (determinante) | Línea de signo de norma 12: raíces (determinante) |
| --- | --- | --- |
| \(0\) | \(A_2+D_4\) (12) | \(A_2^2\) (216) |
| \(1/2\) | \(A_2\) (432) | \(A_2\) (864) |
| \(-1/2\) | \(A_2\) (432) | \(A_2+A_1^3\) (96) |
| \((2+\omega)/3\) | \(A_2^2\) (108) | \(A_2^2\) (216) |

También hay generadores explícitos de orden tres, con \(+I\)
en \(\Phi_2\). En la tabla, cada par representa \(a+b\omega\)
y \(k\) es el exponente del acompañamiento \(g^k\) en
\(\Phi_3\):

| \(w\) | \(\alpha\) | \(\beta\) | \(k\) | Determinante complejo derecho |
| --- | --- | --- | --- | --- |
| \(0\) | \((0,1)\) | \((0,0)\) | 1 | \(\omega^2\) |
| \(1/2\) | \((-2,-3)\) | \((-1,-2)\) | 1 | 1 |
| \(-1/2\) | \((-2,-3)\) | \((1,2)\) | 1 | 1 |
| \((2+\omega)/3\) | \((-3,-5)\) | \((0,-3)\) | 2 | \(\omega\) |

En efecto, la recta positiva de \(\Phi_6\) tiene autovalor
\(\lambda=\alpha+2\bar\beta w\); en la negativa es
\(\bar\lambda\) en la orientación algebraica. En la
orientación de la GSO (\(g\) gira físicamente por \(1/3\)
en \(\Phi_3\) y por \(1/6\) en \(\Phi_6\)), la variable
algebraica \(\omega=-g\) gira por \(-1/3\) en \(\Phi_6\).
Por ello el determinante físico es \(\omega^k\lambda\).
El levantamiento espinorial de orden tres fija la
supercarga en los dos puntos \(\pm1/2\); en los otros
dos la rota. Así hay dos controles donde basta una
selección ordinaria de cargas y dos donde se debe incluir
la carga de la supercarga. Todavía no conocemos los
autovalores de los tres campos del Yukawa bajo esos mapas.

En \(w=\pm1/2\) se puede aislar la simetría de sabor:
el mapa elíptico actúa a la derecha exactamente como \(g^4\).
Al componerlo con \(g^{-4}\), su acción **lineal** queda
identidad salvo en el plano puramente izquierdo de \(\Phi_6\).
Allí actúa por el Coxeter de un \(A_2\) de raíces de norma
dos: el vector \(W_0\pm A_0\) del marco de §1 y su imagen
bajo \(-g\) tienen matriz de Gram
\(\bigl(\begin{smallmatrix}2&-1\\-1&2\end{smallmatrix}\bigr)\)
y pertenecen a \(\Gamma\). Este control reduce el siguiente
cálculo a pesos del \(A_2\) izquierdo y a las fases del
levantamiento sobre estados torcidos. No atribuye a los
campos un autovalor a partir del mapa lineal solamente.

En particular, en \(w=-1/2\) de la segunda familia,
\(g\) permuta cíclicamente los tres factores \(A_1\).
Ese giro no se convierte ahí en una traslación por
conjugación dentro del grupo de corrientes. El punto
elíptico es un sitio concreto para calcular la acción
sobre los tres campos marcados. La existencia de una
simetría no basta para decidir qué combinaciones de
los campos proyectados acoplan, ni si se anula el
Yukawa, ni para deducir cuatro dimensiones intrínsecas.
