# W18 CCAA: límite firmado y región positiva de radio finito

Pin físico `8a7f6b8`, issue #690. Mejora el
[casquete efectivo](OPUS-B46-SU9-ESTRELLA-F19-CCAA-CASQUETE-EFECTIVO.md).
La densidad par es positiva para **toda** forma reducida con
\(0<|t|\le0.0005\), no sólo en el límite. La contribución integrada
de ese casquete es **mayor que 170592** en la normalización \(2I/9+J/6\).
Además \(j/G_A^2>64\) cuando \(0<|t|\le0.0001\).
Esto no determina el signo al integrar las formas restantes.

## Serie exacta para \(E_1(0)\)

Escribir \(R_t=F_A+G_A/z\) y \(E_m=\int P_t\bar z^m
|P_t|^{-5/3}R_t\,d^2z\). En \(t=0\) la forma renormalizada tiene
un límite, aunque ambas piezas de \(R_t\) divergen por separado.
En el límite \(M_A\to2\pi\) por la fórmula de períodos A
(\(K(t)\to\pi/2,\ E(1-t)\to1\), y \(K(t)-E(t)=O(t)\)).
Los términos de \(G_A\) se cancelan en la ecuación para
\(\sqrt P R_0\) con \(P=z^2(z-1)\). La constante de integración
en la rama simple \(z=1\) se anula; resulta
\[
 R_0(z)=\frac{\pi(U-\bar U)}{z\sqrt{z-1}},\qquad
 U=2\arctan\sqrt{z-1}.
\]
En particular, \(E_1(0)\) es real y negativo. Con \(z=1+w^2\)
y el Jacobiano dividido por el grado dos,
\[
 -E_1(0)=8\pi\int_{\mathbb C}
 \frac{\Im w\,\Im(\arctan w)}{|w|^{4/3}|1+w^2|^{4/3}}\,d^2w.
\]
El cambio \(v=(w-i)/(w+i)\) transforma
\(\Im w=(1-|v|^2)/|1-v|^2\), \(\Im\arctan w=-\tfrac12\log|v|\).
La inversión reduce el plano a dos copias del disco unidad.
Con \(c_n=\sum_{k=0}^n(-1)^k(2/3)_k/k!\), la media angular de
\(|(1+v)^{-2/3}/(1-v)|^2\) es \(\sum_n c_n^2|v|^{2n}\).
Así, por integración radial de términos no negativos,
\[
 -E_1(0)=2^{10/3}\pi^2
 \sum_{n\ge0}c_n^2\left[(2n+2/3)^{-2}-(2n+8/3)^{-2}\right].
\]
Como \(1/3\le c_n\le1\), el resto se encierra telescópicamente
entre \(1/9\) y 1 veces \(2^{10/3}\pi^2/(2N+2/3)^2\).
A \(N=3000\), Arb certifica
\(-213.527248<E_1(0)<-213.527244\).
La cuadratura exploratoria directa en \(w\) daba −213.52725.

## Continuidad efectiva y signo

Para \(|t|=r\), escribir \(E_1(t)=\int g_t(z)K_t(z)d^2z\),
donde \(g_t=P_t\bar z/(z|P_t|^{5/3})\) y \(K_t=zR_t\).
Se acota la diferencia separando \((g_t-g_0)K_t\) de
\(g_0(K_t-K_0)\).

1. En \(|z|\le2r\) se escalan las dos ramas que se acercan y
   se usa la nueva cota triangular del casquete anterior.
   El logaritmo centrado en \(t/r\) se empareja con el peso
   radial por capas. En \(|z|\ge2r\),
   \(|g_t-g_0|\le(9/5)(r/|z|)|g_0|\): la norma de la derivada
   real de \(v|v|^{-5/3}\) es \(|v|^{-5/3}\), y al integrar
   en el segmento el factor es como máximo \(3(2^{2/3}-1)\).
   Se integra por separado cerca de \(1\), en el exterior, y
   en el resto del anillo.
2. En la convolución se usa
   \(\big||a-t|^{-1}-|a|^{-1}\big|\le r/(|a||a-t|)\).
   Al invertir las integrales se obtiene \(r\int W_A(a)J_0(a)d^2a\),
   con \(W_A=|P_t|^{-1}\) y
   \(J_0(a)=\int |z|^{-4/3}|z-1|^{-2/3}|z-a|^{-1}d^2z\).
   Fuera del disco \(|z-1|<1/2\), la integral beta compleja
   da \(2^{2/3}B_{\mathbb C}(1/3,1/2)|a|^{-1/3}\).
   Dentro, \(|z|\ge1/2\) y la cota restante se obtiene
   centrando juntos los pesos radiales. El mismo corte
   alrededor de \(a=1\) acota el momento de \(W_A\)
   con \(|a|^{-1/3}\) por una beta proporcional a \(r^{-1/3}\)
   más una constante.

Estas cotas justifican el paso \(t\to0\) y producen un
módulo explícito de tipo \(r^{2/3}(a+b\log(1/r))+O(r\log(1/r))\),
creciente en \(r\le1/8\). Se propaga al momento \(B_1/G_A\)
con centro \(h/3\), \(h=H_{11}(0)\); para la parte imaginaria
sólo entra la variación y no la constante real \(E_1(0)\).
En \(i/G_A^2\) se aplica la desigualdad triangular inversa a
la norma del término \(W_{11}cd\) menos los otros tres
términos. La parte par queda \(>1.4G_A^2\) hasta \(r=0.0005\).
La cota integrada de la introducción usa anillos separados:
\(G_A\ge2\pi(\log(1/r)-2)\), peso
\(|1-t|^{-5/3}\ge(1+\delta)^{-5/3}\) y ángulo en la carta
reflejada \(2\arccos(r/2)\ge2\arccos(\delta/2)\).
No se suma una contribución de casquete aparte a la misma región.

Reproducción: `python agents/dot/scripts/opus_b46_su9_neutral_g5_four_cauchy_limit.py`.
Falta certificar la región \(|t|>0.0005\); tampoco se
afirma todavía W18 global.
