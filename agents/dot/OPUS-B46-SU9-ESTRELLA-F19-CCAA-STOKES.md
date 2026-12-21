# W18 CCAA: reducción exacta de área a contorno

Pin físico `8a7f6b8`, issue #690. Continúa el
[certificado de caja interior](OPUS-B46-SU9-ESTRELLA-F19-CCAA-CAJA-POSITIVA.md).
Se elimina la cuadratura de área ordinaria por una suma de
integrales de segmentos y arcos, sin empalmar hojas entre celdas.

## Primitiva por celda

Cortar en el círculo \(|z|=L\), con \(L=5/2\) en los controles,
y repartir el disco en las celdas de Voronoi de \(0,1,t\).
Para la celda de \(b\), sea \(u=z-b,\ d=c-b,\ e=f-b,\ S_0=de\)
y \(Q_x=(1-xu/d)(1-xu/e)\). Para \(0\le x\le1\) los factores
de \(Q_x\) tienen parte real \(\ge1/2\); sus potencias se
toman **por separado**. Definir
\[
 \mathcal L_j(u)=\int_0^1 x^{j-1/2} Q_x^{-1/2}\,dx,\quad
 T_0=\int_0^1(b+xu)^m x^{-5/6} Q_x^{-5/6}\,dx,\quad
 T_1=\int_0^1(b+xu)^m x^{-1/3} Q_x^{-5/6}
      \mathcal L_0(xu)\,dx .
\]
Los cambios \(x=y^2,y^6,y^3\) quitan los exponentes negativos
en los extremos. En una hoja de la celda, con primitivas
ancladas en \(b\), se escribe
\(U_0=u^{1/2}S_0^{-1/2}\mathcal L_0\) y
\(H=(M_A-bG_A)U_0/2-G_Au^{3/2}S_0^{-1/2}\mathcal L_1/2\).
La densidad en \(z\) de \(B_m\) es
\(P^{-1/3}H\,\overline{z^mP^{-5/6}}
-\pi P^{-1/3}\overline{z^mP^{-5/6}U_0}\).
Las primitivas antiholomorfas conjugadas se obtienen de
\(V_0=u^{1/6}S_0^{-5/6}T_0\) y
\(V_1=u^{2/3}S_0^{-4/3}T_1\).
En cada producto \(P^{-1/3}H\bar V_0\) o \(P^{-1/3}\bar V_1\)
las fases de los dos factores coinciden antes de la conjugación.
Por eso se cancela el corte radial de la celda y el pequeño
círculo alrededor de \(b\) contribuye \(O(\rho^{4/3})\).
Explícitamente,
\[
 \Psi_b=\frac{|u|^{1/3}}{|S_0|^{5/3}}Q_1^{-1/3}
 \left[\frac{(M_A-bG_A)\mathcal L_0-G_Au\mathcal L_1}{2}\bar T_0
 -\pi\,\frac{S_0}{|S_0|}\frac{\bar u}{|u|}\bar T_1\right].
\]
Luego \(B_m\) dentro del círculo es
\((2i)^{-1}\sum_b\int_{\partial\mathrm{celda}_b}\Psi_b\,dz\)
con orientación positiva. Sobre un bisector común se resta
la primitiva de la otra celda, **no** se presupone que sus valores
coincidan. El exterior se añade con la serie circular Arb
anterior. La reducción admite celdas collineales: basta recortar
cada bisector por semiplanos, sin calcular un circuncentro.

## Controles de cuadratura

`python agents/dot/scripts/opus_b46_su9_neutral_g5_four_cauchy_stokes.py --check`
compara los dos momentos no centrados contra la cuadratura
de área anterior. Cuatro testigos concuerdan a \(3\times10^{-12}\)
o mejor, incluido \(t=0.27\) real. En \(0.023+0.013i\)
la diferencia es \(2.2\times10^{-7}\), no una cota certificada.
`--scan` toma 272 formas interiores con \(|t|\ge0.045\):
ninguna muestra \(j<0\), el cociente mínimo es \(1.50\times10^{-4}\)
cerca del vértice equilátero donde el residuo se anula.
Ese muestreo **no** excluye una región negativa entre puntos.

## Gauss certificado

Para una función holomorfa en un disco de radio \(2h\) y módulo
a lo sumo \(M\), el error en el panel central de ancho \(2h\),
con \(n\) nodos de Gauss, es \(\le8hM\,2^{-2n}\).
Se prueba expandiendo hasta grado \(2n-1\); la norma de la cola
se acota por suma geométrica, y tanto la suma positiva de pesos
como la integral de la norma pesan \(2h\). Se subdivide si
la cota falla. En el contorno se continúa por separado \(z(s)\)
y la extensión holomorfa de su conjugada (no se conjuga el
parámetro complejo \(s\)). \(|u|\) se prolonga como
\((u u^\#)^{1/2}\). La condición de semiplano derecho certifica
las potencias, y las integrales reales de Carlson acotan
\(|R_F|\le\lambda^{-1/2}\), \(|R_D|\le\lambda^{-3/2}\)
si las tres partes reales son al menos \(\lambda>0\).
Los nodos, pesos, extremos y el exterior circular se calculan
en Arb. El procedimiento actual está pensado primero para
formas fijas y geometría no degenerada.

En \(t=1/3+i/4\), `--certify` usa 11 nodos por panel y
encierra \(j/i\) dentro de \([0.115,0.124]\), compatible con
\(0.11900365\) y más estrecho que el certificado de área en ese
punto. Esto no certifica el signo para todas las formas ni W18 global.
Siguiente: acelerar el Gauss interior y cubrir cajas de forma sin
multiplicar las evaluaciones anidadas; aún falta una cota efectiva
del casquete degenerado.
