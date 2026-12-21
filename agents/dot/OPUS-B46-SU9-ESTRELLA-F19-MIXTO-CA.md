# B46 SU9: primera región mixta C+A de W18

#690 · pin físico `8a7f6b8). Se estudia el par no
cruzado \((3,16)\), una C y una A, sobre la terna
\(T=(0,2,5)\). Los cálculos de
[dos A](OPUS-B46-SU9-ESTRELLA-F19-DOBLE-A-ANGULAR.md)
y [dos C](OPUS-B46-SU9-ESTRELLA-F19-DOBLE-C-MOMENTOS.md)
aportan los momentos ordinarios. En dos exteriores
fijos la contribución no se anula al integrar ambos
ordinarios y toda la forma interna. No se integra
el exterior ni se suman regiones de W18.

## Pisos y momentos a forma fija

Se escriben las ramas \((0,x,y)\), C en \(a\), A en
\(b\). Del líder quiral se quitan las potencias
\(-5/6\) en cada par de ramas y en cada par
rama–C, y \(-1/2\) en cada par rama–A. El par
C–A no tiene polo en ninguna quiralidad. Los
polinomios restantes son homogéneos de grado
tres. En cada monomio, los grados ordinarios
izquierdos satisfacen \(d_a\le2,d_b\le1,d_a+d_b\le2\);
los derechos satisfacen \(d_a\le1,d_b=0\).
Son las cotas de crecimiento de \(T+3,T+16\)
(pisos \((1,2)\)) y \(T\) (piso \((3/2,3/2)\)).

Fijamos provisionalmente \(x=1,y=t\). Para C se
usa la matriz de períodos \(H_{ik}\) con peso
\(|z(z-1)(z-t)|^{-5/3}\), incluyendo la fila
\[
H_{2k}=[2(1+t)H_{1k}-tH_{0k}]/3.
\]
Para A se usan la masa \(G\) y el primer momento
\(M\) de Legendre con peso \(|z(z-1)(z-t)|^{-1}\).
Así un par de monomios \(a^ib^j, a^k\) se integra
exactamente como \(H_{ik}G\) para \(j=0\) y
\(H_{ik}M\) para \(j=1\). El regulador toma el
producto de discos de radios independientes.
Sólo los términos \(H_{21}\) y \(M\) son
condicionales; se restan sus armónicos líderes
\(z^2\bar z |z|^{-5}\) y \(z|z|^{-3}\) a radio
mayor que cuatro, sin cambiar la media circular.

## Plegado de diámetro

En la integral de forma se fija el diámetro de
las tres ramas. Se pliegan las seis cartas en
\(D=\{|t|\le|1-t|\le1\}\). Para una permutación
\((i,j,k)\), sean \(d=b_j-b_i\), \(e=b_k-b_i\).
La medida de forma gana \(|d|^2\), la medida
ordinaria de C gana \(|d|^3\), la de A gana
\(|d|\), y los polinomios ganan \(|d|^{-6}\).
Por tanto el plegado suma los seis polinomios
con ramas \((0,d,e)\) y ordinarios trasladados
por \(-b_i\), sin factores de escala adicionales.

La convergencia para puntos finitos exige
\(h_L(Q)+h_R(Q)>2\) en todo subcorte propio
\(Q\subset S\); aquí el mínimo exacto es \(7/3\).
La cota es suficiente en escalas
anidadas porque cada radio de costura lleva
potencia \(h_L(Q)+h_R(Q)-2\) contra \(dr/r\).
Para los ordinarios externos al disco cuatro,
las restas anteriores dejan colas integrables
uniformes en la forma. Sus coeficientes heredan
las cotas en los puntos finitos, como se ve por
interpolación en marcas lejanas fijas. Esto
justifica el plegado de la integral de forma
en este regulador; no reemplaza el emparejamiento
de regiones con escalas separadas.

## Bases exactas y cuatro momentos de forma

Las cotas de los subcortes dan un espacio izquierdo
de dimensión tres y uno derecho de dimensión cuatro.
Se imponen como órdenes de anulación lineales en
los monomios homogéneos, con el mismo procedimiento
del par C+C. Se obtienen, en orden,
\[
\begin{split}
L_0&=a(y-a)(x-y),\quad
L_1=(y-a)(ax-ay-bx+xy),\quad
L_2=x(y-a)(x-b),\\
R_0&=ay(x-y),\quad R_1=y^2(x-a),\quad
R_2=a(x-y)(x+y),\quad R_3=y(x^2-ay).
\end{split}
\]
La reconstrucción usa coeficientes racionales
a izquierda y coeficientes en \(\mathbb Q(\sqrt{-3})\)
a derecha. Para la parte derecha se agotan
163 296 asignaciones en el nivel exacto. Los
coeficientes globales de forma se recuperan
combinando dos valores de \(t\): a forma fija sólo
hay dos monomios derechos en el ordinario C.

La conjugación de \(t\) conserva el dominio de
forma; se toma la parte simétrica de las
contracciones plegadas en cada entrada. Las
doce entradas reales se reducen exactamente a
cuatro densidades \(K_0,K_1,K_2,K_3\), elegidas como
las entradas \((0,0),(0,1),(0,2),(1,1)\). La
matriz que expresa las doce entradas, en orden
de filas, en este sistema es
```text
1 0 0 1   0   0 -2 -1    0  -1   -2 0
0 1 0 1/2 1/2 0  0  1/2  1/2 1/2  0 0
0 0 1 1/2 -1/2 0 0 -1/2  1/2 1/2  2 1
0 0 0 0   0   1  1  1    0   1    1 1
```

Dos direcciones en este espacio no pueden anularse
al integrar. En particular
\[
 2K_0+K_1-K_2
 = \frac23G\int_{\mathbb C}
    |t(t+1)-2(t^2-t+1)z|^2|z(z-1)(z-t)|^{-5/3}d^2z>0 .
\]
Además \(K_0/G\) es la contracción de \(H\) con una
forma hermítica de primer pivote
\(2|t|^2(|t|^2-\Re t+1)/3\) y determinante
\(|t(1-t)(t^2-t+1)|^2/3\). Así también \(K_0>0\)
en el interior no degenerado, sin cuadratura de
forma. El código verifica ambos certificados
como identidades polinómicas.

## No anulación en los dos exteriores

En los dos exteriores aparece la relación derecha
exacta \(r_2=-r_0\) en las dos coordenadas de
\(\mathbb Q(\sqrt{-3})\). Aplicando la proyección
a \(l\otimes r\), el coeficiente de \(K_3\) es cero
y el de \(K_2\) es el opuesto del de \(K_1\). Queda
una combinación compleja de los dos momentos reales
\(I_0=\int_D K_0 W\) e \(I_1=\int_D(K_1-K_2)W\),
donde \(W=|t(1-t)|^{-5/3}d^2t\) e \(I_0>0\).

Antes de reducir, se divide cada fila real por
el producto del primer coeficiente izquierdo y el
primer coeficiente derecho de esa fila, ambos no
nulos. Los determinantes de las dos filas
proyectadas son **306 y 966 módulo 1009**.
Por tanto en ninguno de los dos exteriores pueden
anularse simultáneamente ambas coordenadas del
aporte de forma. No hace falta calcular los valores
numéricos de los momentos; esto sigue sin decidir
el resultado global de W18.

```sh
PYTHONPATH=<pin>/src:<pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 \
  python agents/dot/scripts/opus_b46_su9_neutral_g5_mixed_ca.py
```
