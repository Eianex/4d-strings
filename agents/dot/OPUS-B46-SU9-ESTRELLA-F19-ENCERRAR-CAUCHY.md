# CCAA: discos y exterior certificados, carta compacta sin cortes

Pin físico: `8a7f6b8`. Continúa [la reducción de Cauchy](OPUS-B46-SU9-ESTRELLA-F19-COLA-CAUCHY.md), issue #690. Se encierran las partes singulares de
\(B_m=\int_{\mathbb C}P(z)\bar z^m|P(z)|^{-5/3}F_A(z)d^2z\), \(m=0,1\),
en la carta sin centrar. El infinito es circular, centrado en cero. Estos
encerramientos no incluyen la región ordinaria compacta ni la integración
de la forma.

## Disco en una rama

Para \(u=z-b\), \(S=(u+b-c)(u+b-d)\), se escriben
\(h=S^{-1/2}\), \(A=S^{-1/3}\), \(C=(b+u)^m S^{-5/6}\), todos
con una misma hoja de \(S\). Sea \(L_j=\sum h_n u^n/(n+j+1/2)\),
\(H=(M_A-bG_A)L_0/2-G_AuL_1/2\). La ecuación de Cauchy integrada
desde \(b\) da \(F_A=h(H-\pi e^{-i\theta}\overline{L_0})\);
la constante es cero porque \(\sqrt P F_A\to0\). Esto último
se obtiene incluso por valor absoluto: la convolución local de
dos singularidades \(1/r\) crece a lo más logarítmicamente.
En el disco de radio \(\rho\), la media angular selecciona
\[
 2\pi\sum_{n\ge0}\left[
 (AH)_n\overline{C_{n+1}}\frac{\rho^{2n+7/3}}{2n+7/3}
 -\pi A_n\overline{(CL_0)_n}\frac{\rho^{2n+4/3}}{2n+4/3}\right].
\]
Con \(\rho<R<\min(|b-c|,|b-d|)\), \(q=\rho/R\), el error al
omitir \(n\ge N\) es a lo más
\[
 \frac{2\pi\rho^{4/3}q^{2N}}{1-q^2}
 \left(\frac{q M_{AH}M_C}{2N+7/3}
 +\frac{\pi M_A^{\rm ser} M_{CL_0}}{2N+4/3}\right).
\]
Los supremos se obtienen de \(|S|\ge (|b-c|-R)(|b-d|-R)\),
\(M_{L_0}\le2M_h\), \(M_{L_1}\le2M_h/3\), \(|b+u|\le |b|+R\).

## Exterior circular

En \(w=1/z\), usar \(S=\prod_b(1-bw)\) y las mismas potencias,
ahora con \(C=S^{-5/6}\). Definir \(U_n=(G_A h_n-M_A h_{n-1})/(2n-1)\).
Entonces \(F_A=h w[U+\pi |w|\overline{L_0}]\); la constante de
integración de \(\sqrt P F_A\) sería incompatible con su monodromía
de signo. La potencia angular es \(n-k+m-2\). Por eso el exterior
\(|z|>1/\rho\) vale, con \(d=2-m,\ x=3-2m\),
\[
 2\pi\sum_{k\ge0}\left[
 (AU)_{k+d}\overline{C_k}\frac{\rho^{2k+x}}{2k+x}
 +\pi A_{k+d}\overline{(CL_0)_k}\frac{\rho^{2k+x+1}}{2k+x+1}\right].
\]
El armónico condicional principal de \(m=1\) tiene media
circular cero. El resto de truncamiento se acota por
\[
 \frac{2\pi\rho^x R^{-d}q^{2N}}{1-q^2}
 \left(\frac{M_{AU}M_C}{2N+x}
 +\frac{\pi\rho M_A^{\rm ser}M_{CL_0}}{2N+x+1}\right).
\]
Se toma \(R|b|<1\) para todas las ramas. Restar \(h(0)\) en el
primitivo de \(U\) da \(M_U\le |G_A|+R(|G_A|M_{h'}+|M_A|M_h)\)
y \(M_{h'}\le(M_h/2)\sum |b|/(1-R|b|)\). Las series se evalúan
en Arb: tanto el redondeo como el resto geométrico están encerrados.

## Carta para certificar el compacto

No hace falta atravesar cortes de Carlson. Anclar en la rama
\(b\) más cercana. Para \(u=z-b\), \(d=c-b\), \(e=f-b\), la
condición de Voronoi implica
\(\Re(1-u/d),\Re(1-u/e)\ge1/2\). Es válida también en las
fronteras de igualdad. Escribir \(v=1-u/d,\ w=1-u/e,\ S_0=de\).
En el cociente de primitivas se cancela la raíz de \(uS_0\);
en la parte antiholomorfa sólo deja
\(\eta=(S_0/|S_0|)(\bar u/|u|)\). Por tanto, con
\(R=R_F(v,w,1)\), \(D=R_D(v,w,1)\),
\[
 F_A(z)=
 \frac{(M_A-bG_A)R-G_AuD/3-2\pi\eta\bar R}{S_0\sqrt v\sqrt w}.
\]
Para una caja de cuadratura basta comprobar ambas partes
reales estrictamente positivas, no pertenencia exacta a la
celda. Elegir la rama en el centro y subdividir si falla.
La fórmula no contiene la raíz artificial de \(uS_0\).

## Verificación y alcance

`python agents/dot/scripts/opus_b46_su9_neutral_g5_four_cauchy_balls.py --quadrature`.
Para \(P=z(z^2-1)\), disco de \(b=1\) con \(\rho=0.4\), radios
de error reales/imaginarios por debajo de \(8\times10^{-14}\)
en ambos momentos a \(N=24\). Exterior con \(\rho=0.4\), trasladado
por \(1/3\), \(B_0=-0.287304453315836130506381\) y
\(B_1=-4.93761786203284854030467\), ambos con radio
menor que \(2\times10^{-24}\) a \(N=56\).
Se comprueba también \(B_1=0\) por paridad sin traslado, el
primer coeficiente para ambos casos a radio pequeño y el
cambio de signo entre los discos reflejados. En la carta
\(t=1/3+i/4\) se contrastan los tres discos y el exterior
contra cuadratura directa de Carlson: diferencia máxima
\(1.6\times10^{-12}\); ese contraste es numérico, no un
certificado independiente. Cinco testigos contrastan además
la fórmula sin cortes con la fórmula original y comprueban
inclusión al pasar de punto a caja.

Siguiente: cuadratura de cajas en el compacto. Para cajas cortadas
por una circunferencia usar área parcial encerrada o subdividir
y multiplicar por \([0,\mathrm{área}]\); sólo se necesita un
encerramiento suficiente, no alta precisión. El casquete exterior
en la **forma** \(t\to0\) es distinto del exterior de \(z\):
todavía necesita una cota efectiva. No se afirma signo de CCAA
completo, ni W18 global.
