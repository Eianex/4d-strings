# W18 CCAA: certificado de no cancelación en una caja interior de formas

Pin físico `8a7f6b8`; issue #690. Se integra todo el plano de la
coordenada ordinaria \(z\) para \(t=1/3+i/4\) y uniformemente para
\[
 |\Re t-1/3|\le 7/10000,\qquad |\Im t-1/4|\le 7/10000.
\]
En esa caja **la parte par CCAA es estrictamente positiva**:
el encerramiento de \(2i/9+j/6\) antes del peso positivo de la
forma está contenido en \([7416,54073]\). Este es un testigo
fuera de la forma equilátera y lejos de la degeneración.
Aún no fija el signo tras integrar todo \(t\), ni W18 global.

## Cota interior

Se suman las [series de discos y exterior](OPUS-B46-SU9-ESTRELLA-F19-ENCERRAR-CAUCHY.md)
para radios \(13/100\) y \(|z|>5/2\), respectivamente. En el
resto, se integran cajas diádicas. Si una caja corta el borde
de un disco, se encierra la contribución con la caja de valores
multiplicada por \([0,\text{área}]\); si está dentro o fuera,
se usa su área exacta o cero según corresponda. Todos los
predicados se prueban uniformemente en la caja de \(t\), incluso
para el disco que se mueve. Se integra directamente la
combinación lineal real de \(B_0,B_1\) que da \(j\) y se prioriza
la caja con mayor ancho de contribución.

Las dos integrales de Carlson se calculan en los centros
\(v_0,w_0\) de las bolas y se ensanchan por cotas de derivada.
Si \(\lambda=\min(\inf\Re v,\inf\Re w,1)>0\) y
\(\Delta=|v-v_0|+|w-w_0|\), los errores son como máximo
\(\Delta/(6\lambda^{3/2})\) y \(3\Delta/(10\lambda^{5/2})\)
para \(R_F,R_D\). Se obtienen diferenciando las integrales:
cada derivada en \(v,w\) lleva factor \(1/4\) o \(3/4\);
las potencias dominantes son \((s+\lambda)^{-5/2}\)
y \((s+\lambda)^{-7/2}\). La misma estrategia para
\(K,E,{}_2F_1\) usa las integrales de ángulo y Euler:
\(K'\) y \(E'\) se acotan por
\(\pi/(8\lambda^{3/2})\) y \(\pi/(8\sqrt\lambda)\).
Para \({}_2F_1(a,b;c;t)\), aquí \(c>b>0\), se usa la
derivada de su promedio Euler con \(1-\Re(t)x\ge\lambda\),
y para la derivada se acota la de orden dos.
No se interpola entre testigos de \(t\).

## Reproducción

`python agents/dot/scripts/opus_b46_su9_neutral_g5_four_cauchy_compact.py --shape-radius 0.0007 --boxes 140000 --target-ratio=-0.8`.
Con 97369 cajas: \(j\in[-66748,98442]\), \(j/i\in[-0.8000,1.1800]\),
\(2i/9+j/6\in[7416,54073]\), redondeando hacia fuera.
En el centro, con `--boxes 450000 --target-ratio=.01`,
el intervalo certifica además \(j>0\) y contiene
el cociente exploratorio anterior \(j/i\approx0.119004\).
El peso \(|t(1-t)|^{-5/3}\) no se incluye aquí y no cambia
el signo. Esto no es una cota para las regiones de forma no
cubiertas por la caja.

## Coste y siguiente paso

Una malla exterior de cajas minúsculas sería demasiado cara.
Se puede reducir otra dimensión por Stokes: localmente
el integrando complejo de \(B_m\) es
\(P^{-1/3}H\,\overline{z^mP^{-5/6}}
-\pi P^{-1/3}\overline{z^mP^{-5/6}U_0}\), con
\(H=(M_A U_0-G_A U_1)/2\).
Cada término es holomorfo por antiholomorfo en una carta cortada.
La combinación original es de una sola hoja, pero las primitivas
para Stokes no lo son; hay que seguir sus constantes de conexión.
Como primer certificado se puede conservar el corte circular
finito y los discos de rama ya encerrados, sumar ambos lados
de cada corte con sus hojas continuadas y contrastar el
resultado con la caja de este trabajo. También queda hacer
efectivo el casquete de \(t\to0\).
