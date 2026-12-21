# W18 CCAA: propagación radial certificada para el contorno

Pin físico `8a7f6b8`, issue #690. Acelera la
[reducción por Stokes](OPUS-B46-SU9-ESTRELLA-F19-CCAA-STOKES.md)
para abordar la región de formas no cubierta por el
[casquete positivo](OPUS-B46-SU9-ESTRELLA-F19-CCAA-LIMITE-FIRMADO.md).
En el testigo \(1/3+i/4\), el verificador de contorno tarda
aproximadamente **5 s en vez de 46 s** y conserva el certificado.
No es aún una cubierta certificada de toda la región de formas.

## Se elimina el Gauss interior anidado

Dados \(a=u/d,\ b'=u/e\), escribir
\[
 f(s)=s^{-1/2}(1-as)^{-1/2}(1-b's)^{-1/2},\quad
 g(s)=s^{-5/6}(1-as)^{-5/6}(1-b's)^{-5/6}.
\]
Se propaga \(U(s)=\int_0^s f\) y se acumulan simultáneamente
\(\int_0^1 (b+us)^m g(s)\,ds\) y
\(\int_0^1 (b+us)^m g(s)U(s)\,ds\), los \(T_0,T_1\) para
\(m=0,1\). En el primer panel se quitan las potencias
singulares: se integran series analíticas con exponentes
residuales \(-1/2,-5/6,-1/3\), respectivamente.
Después se recentra en un \(c>0\). En el disco de radio \(R<c\),
los tres factores se separan por \(c-R\) y
\(|1-ac|-|a|R,\ |1-b'c|-|b'|R\). Si \(M_f\) acota a \(f\)
allí, \(|U|\le |U(c)|+RM_f\).
En los paneles se multiplican jets de Acb y se integra el
polinomio exactamente; para ancho \(h\) y \(q=h/R\), el resto
de una integral con exponente inicial \(p-1\) es
\(h^p M q^N/[(N+p)(1-q)]\), tomando \(p=1\) en los paneles
regulares. Los extremos de propagación son racionales
exactos. Se comparten momentos para no repetir paneles,
evaluaciones de Carlson ni geometría.

## Disco complejo a partir de la geometría real

En lugar de exigir que toda caja complejificada siga en el
semiplano derecho, partir de un centro real de parámetro
en una celda válida. Allí \(\Re a\le1/2\) y
\[
 \frac{|1-xa|}{x}\ge |1-a|,\qquad
 |d-u|\ge |u|,\qquad 0<x\le1.
\]
El desplazamiento de \(z\) se acota por
\(|z'|R\) en un segmento y \(|z'|R e^{|\theta'|R}\) en un arco.
Si es menor que \(|u|/4\), cada factor sufre pérdida relativa
menor que \(1/4\) en **todo** el radial real \(x\).
Los logaritmos se prolongan en el disco desde su valor real
de parámetro, aunque una caja rectangular más grande cruce un
corte artificial. También \(u\) y su extensión conjugada
permanecen separados de cero. Para el módulo de
\(\mathcal L_0,\mathcal L_1\) basta multiplicar los mayorantes
de Carlson del centro por \(4/3\), ya que cada una contiene
dos raíces perturbadas. Los datos de nodos reales usan
\(\Re(u/d),\Re(u/e)\le1/2\) para recortar las bolas y acotan
Carlson por valores centrales más derivadas, en vez de confiar
en una evaluación directa oscura sobre una bola ancha.
Las rectas redundantes en formas colineales se omiten con una
decisión exacta de signo.

## Controles y alcance

En `agents/dot/scripts/opus_b46_su9_neutral_g5_four_cauchy_stokes.py`:
- `--certify`: \(0.11757<j/i<0.12044\) para \(1/3+i/4\).
- `--certify-box`: \(-0.985<j/i<1.255\) en la caja de
  semiancho \(0.0003\) desde ese centro. Basta \(j/i>-4/3\)
  para excluir cancelación local. La caja de área anterior
  (semiancho \(0.0007\)) sigue siendo un control independiente.
- `--certify-real`: \(0.0934<j/i<0.3900\) para \(t=0.27\),
  forma colineal no degenerada.
- `--certify-near`: \(-0.064<j/i<1.355\) en \(0.023+0.013i\),
  fuera del casquete probado. No excluye \(j<0\), sí cancelación par.
- `--check` compara de nuevo con la cuadratura de área.
  La entrada del módulo radial compara tres testigos con
  Gauss de punto flotante, también con un cociente de escala 1000.

La dependencia en las coordenadas de la forma todavía limita el
ancho certificado de las cajas. El paso siguiente es preservar esa
dependencia (en particular entre extremos del mismo contorno), o
usar una cota integrada del resto que no exija certificar cada punto.
No se afirma el signo de la integral total de CCAA, ni W18 global.
