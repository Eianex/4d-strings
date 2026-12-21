# W18 CCAA: saltos holomorfos y cobertura certificada de formas

Pin físico `8a7f6b8`, issue #690. Continúa el
[contorno de Stokes con propagación radial](OPUS-B46-SU9-ESTRELLA-F19-CCAA-TAYLOR-RADIAL.md).
Se elimina la evaluación radial repetida en los nodos: basta
un testigo en el centro de cada interfaz. Esto da una cobertura
certificada de una región bidimensional, no sólo testigos aislados.

## Salto holomorfo entre dos cartas

En cada carta \(a\), con potencias continuadas en esa carta, el
primitivo de Stokes es
\[
 \Psi_a=k_a(H_a\overline{V_a}-\pi\overline{W_a}),\qquad
 k_a=P_a^{-1/3},\quad H'_a=(M_A-zG_A)/(2\sqrt{P_a}).
\]
En la interfaz de dos cartas \(a,b\), la diferencia
\(D=\Psi_a-\Psi_b\) es holomorfa porque ambas derivadas
antiholomorfas son la misma densidad. Además
\[
 \left(\frac{D}{k_a}\right)'
 =H_a'\left(\overline{V_a}-\frac{k_b}{k_a}
                   \frac{\sqrt{P_a}}{\sqrt{P_b}}\overline{V_b}\right).
\]
El paréntesis es constante: las razones de hojas no varían
localmente y las dos primitivas de \(z^mP^{-5/6}\) tienen la
misma derivada después de compensar fases. La fórmula tampoco
divide por \(M_A-zG_A\), que puede anularse. Con el punto
medio \(z_*\), se obtiene
\[
 D(z)=\frac{k_a(z)}{k_a(z_*)}\left[D(z_*)+C_*(H_a(z)-H_a(z_*))\right],
 \qquad
 C_* = k_a(z_*)\overline{V_a(z_*)}
 -k_b(z_*)\frac{\sqrt{P_a(z_*)}}{\sqrt{P_b(z_*)}}
                \overline{V_b(z_*)}.
\]
Las primitivas iteradas \(V,W\) sólo se calculan **una vez**
por cada lado en \(z_*\). En el resto de la interfaz sólo se
necesitan \(k,H\), este último por Carlson.

La identidad se aplica también al arco exterior. En \(w=1/z\)
y \(P=w^{-3}S(w)\), tomar el anclaje en infinito:
\[
 U_\infty=-w^{1/2}L(w),\quad H_\infty=w^{-1/2}U(w),\quad
 V_\infty=-w^{3/2-m}\sum_n \frac{C_n w^n}{n+3/2-m},\quad
 W_\infty=w^{2-m}\sum_n\frac{(CL)_n w^n}{n+2-m}.
\]
Aquí \(C=S^{-5/6}\), y \(L,U\) son las series del exterior
circular ya acotadas. \(V,W\) se anulan en el infinito.
Para \(m=0\) la integral de \(\Psi_\infty\) en el círculo
grande tiende a cero; para \(m=1\) la única parte de orden
\(1/|z|\) es \(2G_A/|z|\), y su integral contra \(dz\) en el
círculo es exactamente cero. Por tanto **todos** los bordes
son saltos holomorfos (incluidos los arcos) y no se vuelve
a añadir el exterior. Se dividen arcos para controlar que
la rama logarítmica interior permanezca fija. El error Gauss
sigue encerrado por discos de Cauchy; para el salto se usa
la cota de \(k\) y \(H\) en el disco multiplicada por las
constantes encerradas en el punto medio.

## Celdas fijas para una caja de formas

La teselación se calcula en la forma central \(t_0\).
Si el desplazamiento del vértice móvil es menor que media
separación y no toca el círculo, cada rama real sigue dentro
de su celda. La celda fija es convexa y el anclaje real puede
moverse sin cambiar la identidad de Stokes. Si \(d=c-b\)
y \(d_0=c_0-b_0\), se encierra
\[
 \Re\frac{z-b}{d}\le\frac12+
 \frac{|b-b_0|}{|d|}+
 \frac{(L+|b_0|)|d-d_0|}{|d||d_0|}.
\]
Si la derecha es \(<1\), todo segmento radial mantiene la
rama. Esto evita propagar intervalos en bisectores y ángulos
móviles. Los extremos de cada caja de forma son racionales,
y el peso \(|t(1-t)|^{-5/3}\) se acota por abajo antes de
multiplicar el área exacta.

## Resultados reproducibles

El verificador central `--certify-jumps` encierra
\(j/i\) en \([0.1171234,0.1208839]\), en unos **0,12 s**
para el cálculo (frente a ≈5 s con contorno sin saltos).
Otros controles certificados: \([0.86291,0.86961]\) para
\(t=0.001+0.0007i\); \([0.61695,0.67342]\) para
\(0.023+0.013i\); \([0.23913,0.24425]\) para el testigo
real \(0.27\); y \([0.00763,0.00836]\) para \(0.32+0.77i\).

La orden
`python agents/dot/scripts/opus_b46_su9_neutral_g5_four_cauchy_stokes.py --cover 8 --cover-size 64 --cover-span 3/125`
certifica las **4096** cajas de la región
\(|\Re t-1/3|,|\Im t-1/4|\le0.024\).
No hizo falta subdividirlas; la densidad par antes del peso
es mayor que 7528 y su integral ponderada **supera 150** en
esa región (74 s aproximadamente con ocho procesos).
La caja más antigua de radio 0,0007 queda dentro de ésta;
no se suman ambas contribuciones. La región está en el
semiplano alto, y no se añade su reflejo a esta cota.

Sigue faltando cubrir el exterior de estos certificados
y del casquete degenerado. No se afirma todavía el signo
de la integral total de CCAA ni W18 global.
