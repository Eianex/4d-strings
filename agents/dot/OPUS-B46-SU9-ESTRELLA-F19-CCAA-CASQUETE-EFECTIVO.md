# W18 CCAA: cota efectiva del casquete degenerado

Pin físico `8a7f6b8`, issue #690. Se hace efectivo el
[borde asintótico](OPUS-B46-SU9-ESTRELLA-F19-COLA-CAUCHY.md).
En la normalización \(2I/9+J/6\) usada hasta ahora,
el casquete \(|t|<10^{-12}\) aporta menos de **48677** en
valor absoluto; para \(|t|<10^{-20}\), menos de **203**.
Estas cotas incluyen el peso de forma y son independientes de
cuadratura. Para \(0<|t|\le10^{-55}\), además,
\(j/G_A^2>11\) uniformemente en el ángulo reducido. Este radio
de signo no se supone óptimo. Se puede omitir el casquete al
acotar con error la parte par; todavía queda integrar la región
de formas fuera de él.

## Una sola integral mayorante para el resto de Cauchy

Escribir \(r=|t|\), \(\ell=\log(1/r)\), \(P=z(z-1)(z-t)\),
y sustraer del Cauchy \(-G_A/z\) como antes. El nuevo punto es que
se cancela exactamente el módulo de \(a\) en el resto:
\[
 |F_A(z)+G_A/z|\le \frac{G(t,1,z)}{|z|},\qquad
 G(p,q,s)=\int\frac{d^2a}{|a-p|\,|a-q|\,|a-s|}.
\]
En consecuencia, el error \(E_m\) de \(B_m\) después de la resta se
acota por \(\int |P|^{-2/3}|z|^{m-1}G(t,1,z)\,d^2z\).
No se introduce un corte adicional ni se cambia la prescripción
circular en el infinito.

Para un triángulo con diámetros máximo \(D\) y mínimo \(\epsilon\),
se permutan los vértices para normalizar el lado largo a \([0,1]\)
y el corto a \([0,s]\), \(|s|=\epsilon/D\). Se tiene
\(|1-s|\le1,\ |s|\le|1-s|\), luego
\(|s|^2/2\le\Re s\le1/2\).
La fórmula de Legendre \(G=8\Re[K(s)\overline{K(1-s)}]/D\) da
\[
 G\le(70+22\log(D/\epsilon))/D .
\]
En efecto, \(|K(s)|\le\pi/\sqrt2\); en \(K(1-s)\) se integra
en \(x=\cos\theta\), separando \(x=1/2\). Por debajo, la
cota es \((2/\sqrt3)\operatorname{arsinh}(\sqrt{2/3}/|s|)\);
por encima, \(\log(2+\sqrt3)\).
Para \(G_A=G(0,1,t)\) con \(|t|\le1/8\) se mejora a
\(G_A\le36+10\ell\): usar \(|K(t)|\le\pi/(2\sqrt{7/8})\) y
\(|x^2+t(1-x^2)|\ge (x^2+r(1-x^2))/\sqrt2\); en la
primera cota de \(\operatorname{arsinh}\), \(|s|\) se reemplaza
por \(\sqrt r\) y ambas piezas ganan factor \(2^{1/4}\).
Por abajo, integrar el anillo \(r\le|a|\le1\) y usar
\((1+|a|)^{-1}(1+r/|a|)^{-1}\ge1-|a|-r/|a|\)
da \(G_A\ge2\pi(\ell-2)\).

Para \(r\le1/8\), el triángulo \((t,1,z)\) da:
- si \(|z|\le2\): \(G(t,1,z)\le114+26[\log_+(1/|z-t|)+\log_+(1/|z-1|)]\);
- si \(|z|\ge2\): \(G(t,1,z)\le(90+24\log |z|)/|z|\).

## Integrales elementales y propagación

Para \(E_1\) se separa el disco \(|z-1|<1/4\), el exterior
\(|z|>2\), y el resto. Cerca de 1 y en el exterior se usa
\((32/15)^{2/3}\) para los factores regulares separados.
En el resto,
\(|z(z-t)|^{-2/3}\le(|z|^{-4/3}+|z-t|^{-4/3})/2\).
El producto con \(\log_+(1/|z-t|)\) se acota centrando juntas
las dos funciones decrecientes (por capas, la intersección de
dos discos no supera el mínimo de sus áreas). La integral
radial sin logaritmo se corta en \(17/8\); la que lleva logaritmo,
en 1. Para \(E_0\) se añade el corte \(|z|=2r\). En el disco,
escalar por \(r\) y separar \(|u-t/r|<1/2\); fuera,
\(|z-t|\ge |z|/2\), salvo que no hace falta usar esta cota
en el disco de 1 o el exterior. Se obtienen
\[
 |E_1|<7719.688,\qquad
 |E_0|<r^{-1/3}(17131.818+2930.338\ell).
\]

Para la propagación se vuelve a la base \(1,z\). Los dos
vectores de períodos C son el singular
\((O(r^{-2/3}),O(r^{1/3}))\) y el regular
\((O(1),\sqrt h+O(r))\), \(h=B_{\mathbb C}(1/3,1/6)\).
El segundo exponente singular resulta de la anulación exacta
\(4/3+2(-2/3)=0\) en su segundo componente. Las constantes se
calculan con \(|{}_2F_1(a,b;c;t)|\le(1-r)^{-a}\) y
\(|{}_2F_1'|\le(ab/c)(1-r)^{-a-1}\), por Euler con \(c>b>0\).
Esto da \(H_{00}\le c_{00}r^{-4/3}\),
\(|H_{10}|\le c_{10}r^{-1/3}\), \(H_{11}\le c_{11}\),
y cota explícita para \(|H_{11}-h|\).
En \(B_0\) se usa \(|H_{20}|\le H_{11}\);
en \(B_1/G_A\), la parte sin error es
\(((1+t)H_{11}-2tH_{01})/3\), por la recurrencia de momentos.
El script propaga estas cantidades al polinomio \(R_e\) y al
residuo \(j=2G_A\Re(F^TW^\ast B)\). En particular, el coeficiente
de \(B_0\) es \(O(G_A r)\), no agrava la singularidad.
Para signo se comparan los factores de \(B_1\) con \(h/3\)
y \(h/2\), respectivamente; \(r^{2/3}(a+b\ell)\) disminuye
hacia el borde para \(\ell>3/2\) y \(a,b>0\).

Por último, se integran polinomios de grado a lo más dos en
\(\ell\) con \(r^{-2/3}dr\), radial que incluye el peso de
forma. Si \(L=\log(1/\delta)\), las tres integrales son
\(3\delta^{1/3}\) veces \(1,L+3,L^2+6L+18\).
Se usa ángulo completo \(2\pi\) como mayorante (también para
la carta reducida reflejada) y \(|1-t|^{-5/3}\le(1-\delta)^{-5/3}\).
Así el límite numérico no se extrapola al borde.

Reproducción: `python agents/dot/scripts/opus_b46_su9_neutral_g5_four_cauchy_cap.py`.
Las comparaciones de constantes se hacen en Arb. Los errores
son deliberadamente conservadores: la cota de signo y el radio
donde conviene truncar la integral son distintos. No se afirma
signo de la integral total de CCAA, ni W18 global.
