# B46 SU9: borde positivo del momento de Cauchy de cuatro ordinarios

#690 · pin físico `8a7f6b8`. En el bloque C+C+A+A,
la forma degenerada \(t\to0\) da un aporte **positivo**
a la proyección par, después de quitar su escalar exterior.
Se obtiene el límite exacto \(j(t)/i(t)\to4/3\), uniforme
en el ángulo de la carta. El valor que permitiría anular
la **integral de toda la forma** es \(J/I=-4/3\), no
\(4/3\). Más abajo sólo damos una cuadratura
exploratoria de \(J/I\), no una cota certificada
de la integral total.

Partimos de la
[reducción de los cuatro ordinarios](OPUS-B46-SU9-ESTRELLA-F19-CUATRO-ORDINARIOS.md).
Denotamos por \(i(t),j(t)\) las densidades internas de
\(I,J\) **sin** el peso de forma \(|t(1-t)|^{-5/3}\).
La parte real normalizada es \(2i/9+j/6\).

## Fórmula explícita de Carlson con la misma hoja en todo el núcleo

En la carta no centrada \(P(z)=z(z-1)(z-t)\), sean
\(U_0,U_1\) las primitivas desde 0 de
\(dz/\sqrt{P(z)}\) y \(z\,dz/\sqrt{P(z)}\).
Parametrizando el segmento por \(w=zv^2\) obtenemos
\[
 \begin{split}
 U_0(z)&=\frac{2z}{\sqrt{zt}}\,
       R_F(1-z,1-z/t,1),\\
 U_1(z)&=\frac{2z^2}{3\sqrt{zt}}\,
       R_D(1-z,1-z/t,1),\\
 \sqrt{P(z)}&=\sqrt{zt}\sqrt{1-z}\sqrt{1-z/t}.
 \end{split}
\]
Las dos últimas raíces del producto empiezan en \(1\)
al comienzo del segmento. Se excluyen sólo los
segmentos que pasan exactamente por otra rama, y
se toman valores laterales coherentes. Las
identidades de \(R_F,R_D\) siguen de
\(u=v^{-2}-1\):
se obtienen los factores
\([(u+1)(u+1-z)(u+1-z/t)]^{-1/2}\) y el mismo
dividido por \(u+1\), respectivamente.
El signo inicial \(\sqrt{zt}\) es común a todo;
el Cauchy físico no depende de ese signo.

Insertando las primitivas en
\[
 F_A(z)=
 \frac{M_A U_0(z)/2-G_A U_1(z)/2-\pi\overline{U_0(z)}}
      {\sqrt{P(z)}}
\]
sólo queda una integral sobre \(z\) por forma fija
para calcular \(B_0,B_1\). El programa contrasta
el núcleo, en cinco geometrías, contra una
cuadratura independiente del Cauchy directo en
el plano, y también contra valores de Carlson
en Arb. Verifica los seis reanclajes afines
del núcleo y dos reanclajes de los momentos.
Una prueba numérica de hoja no es una
certificación de cuadratura. Además se contrasta
el Gram C con el cálculo Arb previo, lo que
detectó una pérdida de precisión del \({}_2F_1\)
complejo en punto flotante cerca del borde curvo.
Para el Gram se usan aquí las funciones
hipergeométricas de Arb y se evalúa la norma
como suma de cuadrados de períodos, sin restar
productos de entradas grandes casi iguales.

## Límite en el borde de dos ramas

Sea \(r=|t|\) y \(h=H_{11}(0)>0\) en la
base **no centrada** \(1,z\). En el anillo
\(2r<|a|<r_0\) el peso A es
\(|a|^{-2}(1+O(r/|a|+|a|))\). Los discos
interior y exterior sólo dan \(O(1)\); por tanto
\[
 G_A=2\pi\log(1/r)+O(1).
\]
Los controles del Gram C dan
\(H_{11}=h+O(r^{2/3})\), \(H_{01}=O(r^{-1/3})\),
\(H_{00}=O(r^{-4/3})\); se obtienen escalando
el disco de las dos ramas y estimando la
diferencia de pesos en el anillo exterior.
En particular \(h=B_{\mathbb C}(1/3,1/6)\),
pues el integrando a \(t=0\) es
\(|z|^{-4/3}|z-1|^{-5/3}\).

Para \(B_1\) con \(\bar z\) no centrada,
añadir y quitar \(-G_A/z\) del Cauchy produce
la fórmula uniforme
\[
 B_1=\frac{G_A}{3}\big[(1+t)H_{11}-2tH_{01}\big]+O(1).
\]
En efecto, la parte explícita es
\(G_A[-H_{21}+(1+t)H_{11}-tH_{01}]\);
se usa la fila \(H_{21}=[2(1+t)H_{11}-tH_{01}]/3\).
La diferencia se integra absolutamente. Para verla,
\[
 F_A(z)+G_A/z
  = \frac1z\int \frac{a}{a-z}|P(a)|^{-1}d^2a .
\]
En \(4r<|z|<r_0\) se parte la integral de \(a\)
en radios menores, comparables y mayores que
\(|z|\). Resulta \(O((1+|\log|z||)/|z|)\):
la integral ponderada \(\int_{|a|<|z|/2}|a|W_A\)
es \(O(|z|)\), el polo local a escala \(|z|\)
es integrable y el tramo exterior A sólo es
logarítmico. Al multiplicar por
\(|P(z)|^{-2/3}|z|\) queda una cota integrable
\(O(|z|^{-4/3}(1+|\log|z||))\).
Para \(|z|\le4r\) se reescalan las dos ramas:
la región \(a=O(r)\) aporta \(O(r^{2/3})\),
y su complemento y el término \(G_A/z\)
dan a lo sumo \(O(G_A r^{2/3})\).
Cerca de la tercera rama sólo hay una
singularidad logarítmica del Cauchy,
por el integrando ponderado con \(a\).
Al infinito, la misma separación de radios
da \(O((1+\log|z|)/|z|^2)\) para
\(F_A+G_A/z\), uniformemente en \(t\).
Combinada con \(|P|^{-2/3}|z|\) es integrable.
Eso justifica la resta también en el límite
de discos, sin cambiar la prescripción circular.

En las coordenadas \(0,1,t\), el perfil \(R_e\)
cerca del borde tiene coeficiente \(1/2+O(r)\)
para \(cd\), \(O(r)\) para \(c,d\), y \(O(r^2)\)
constante. El polinomio del residuo
\(R_{\mathrm{pair},e}\) es \(Dc-t(1+t)/2\);
sus momentos \(F_0,F_1\) cumplen
\(F_0=O(1)\), \(F_1=h+O(r^{2/3})\).
La primera cota usa la cancelación impar
en un disco centrado en \(t/2\), como en el
cálculo anterior, no la cota absoluta de
\(H_{01}\) por separado. \(B_0=O(r^{-1/3})\)
y siempre aparece multiplicado por \(O(r)\)
o más. De aquí
\[
 \frac{i(t)}{G_A^2}=\frac{h^2}4+O(r^{2/3}),\qquad
 \frac{j(t)}{G_A^2}=\frac{h^2}3+
             O\!\left(r^{2/3}+\frac1{\log(1/r)}\right).
\]
El factor \(1/3\) en la segunda expresión
incluye los dos residuos sencillos. En particular
\(2i/9+j/6\) es estrictamente positivo
en una vecindad perforada del borde.

Con el peso de forma incluido, el casquete
\(|t|<\delta\) de \(I\) tiene término principal
\(3\pi^3 h^2\delta^{1/3}\log^2(1/\delta)\).
El casquete de \(J\) es asintóticamente
\(4/3\) veces éste. Esto controla el signo
del borde; no fija todavía un radio **explícito**
para convertirlo en una cota de error certificada.

## Cuadratura exploratoria

Para la integral sobre \(z\) se reparten las celdas
polares de Voronoi de las tres ramas. Se dividen
los ángulos donde cambia el bisector
activo y en el empalme radial de la cola.
Por encima del empalme se usa una variable
inversa; dentro se distribuyen nodos en escala
logarítmica para resolver por separado
las ramas casi coincidentes. Se sustrae
\(-G_A z^2(1+|z|^2)^{-5/2}\) y su producto
por \(\overline{z-o}\); el promedio circular
de ambos es cero y la diferencia es integrable
en valor absoluto. Para la forma se comparan
coordenadas polares del casquete y tiras verticales.

| Cuadratura de forma | Nodos por eje de forma/celda | \(I\) aproximado | \(J\) aproximado | \(J/I\) |
| --- | ---: | ---: | ---: | ---: |
| Polar | 12 / 20 | \(3.756\times 10^6\) | \(2.699\times 10^6\) | 0.71854 |
| Polar | 22 / 28 | \(3.783\times 10^6\) | \(2.733\times 10^6\) | 0.72237 |
| Polar | 28 / 34 | \(3.788\times 10^6\) | \(2.739\times 10^6\) | 0.72310 |
| Vertical | 28 / 34 | \(3.769\times 10^6\) | \(2.717\times 10^6\) | 0.72093 |

Las cinco comparaciones de \(F_A\) con la
convolución directa tienen discrepancia numérica
menor que \(3\times10^{-13}\). También pasan
los reanclajes de \(F_A,B_0,B_1\) y los ceros
de los momentos en las formas simétricas.
No se estiman errores de la cuadratura de forma
a partir de esos controles de punto.

Los valores integrados en punto flotante se
dan sólo como diagnóstico, porque aún faltan
cotas de error de la cuadratura y un radio
efectivo para el borde. Un resultado positivo
en la malla no descarta que queden zonas
sin controlar; tampoco establece la suma
global de W18.

~~~sh
PYTHONPATH=<pin>/src:<pin>/tests OPENBLAS_NUM_THREADS=1 \
  python agents/dot/scripts/opus_b46_su9_neutral_g5_four_cauchy.py --check
OPENBLAS_NUM_THREADS=1 \
  python agents/dot/scripts/opus_b46_su9_neutral_g5_four_cauchy.py \
  --shape 22 --cell 28 --workers 8
~~~
