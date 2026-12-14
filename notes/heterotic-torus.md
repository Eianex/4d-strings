# Las 36 trazas del toro heterótico $T^6/\mathbb Z_{6\text{-I}}$

Estado: `formal` para la aritmética de las fases y `numerical` para las funciones theta de los 36 pares. La deducción por Poisson usa el modelo de [la nota heterótica](heterotic-six-a.md).

## Convenciones y bloques de la literatura

Escribimos $a,b\in\mathbb Z/6$ para giro espacial e inserción temporal. Elegimos el toro factorizado $A_2^3$, los tres ángulos $\xi=(1,1,-2)/6$, $B=0$ y cero líneas de Wilson. La geometría actúa simétricamente sobre las coordenadas compactas. Para la parte derecha de fermiones usamos $v=(0,1,1,-2)/6$, con la primera componente externa. En los dos $E_8$ usamos las bases ortonormales $D_8$ y

$$
6V_1=(3,3,0,0,2,-2,0,0),\qquad 6V_2=(2,-2,0,2,-2,0,0,0),\qquad V=(V_1,V_2).
$$

Se tiene $V^2=7/6$, $v^2=1/6$, $6V\in E_8^2$ y $6v\in D_4$. Para una red positiva par $L$ y un coset $\mu\in L^*/L$, normalizamos

$$
\mathcal Q_{L,\mu}[A,B](\tau,z)
=e^{-\pi i A\cdot B}
\sum_{p\in L+\mu}
e^{\pi i\tau(p+A)^2+2\pi i(p+A)\cdot(B+z)}.
$$

El factor de gauge es $G_{a,b}=\mathcal Q_{E_8^2,0}[aV,bV](\tau,z_L)/\eta^{16}$. Los cuatro bloques de fermiones $F^\mu_{a,b}$ son $\mathcal Q_{D_4,\mu}[av,bv](\tau,z_R)/\eta^4$, en el orden $\mu=O,\mathsf V,\mathsf S,\mathsf C$. Sus representantes son $0$, $e_0$, $(1,1,1,1)/2$ y $(-1,1,1,1)/2$. El GSO firmado de la quiralidad escogida usa $F^{\mathsf V}-F^{\mathsf S}$. La quiralidad opuesta cambia $\mathsf S$ por $\mathsf C$. [Dixon–Harvey–Vafa–Witten, *Strings on orbifolds II*](https://doi.org/10.1016/0550-3213(86)90287-7), [Groot Nibbelink et al., apéndice A](https://arxiv.org/abs/1710.09237).

Por cada plano $i$, pongamos $u=a\xi_i\bmod1,\ w=b\xi_i\bmod1$, con $0\le u,w<1$. Si las dos monodromías son triviales, el bloque es

$$
B_i[0,0](\tau)
=\frac{\sum_{(p_L,p_R)\in\Gamma_{2,2}^{(i)}}
e^{\pi i\tau p_L^2-\pi i\bar\tau p_R^2}}{|\eta|^4}.
$$

En unas unidades Narain $p_{L,R}=e_i^{-T}(n\pm G_i m)/\sqrt2$, donde $n,m\in\mathbb Z^2$, $G_i=e_i^Te_i$ es el Gram del hexágono al radio escogido, y $p_L^2-p_R^2=2n\cdot m$. Si alguna monodromía es distinta de cero, el bloque es

$$
B_i[u,w](\tau)
=n_i(a,b)\left|
\frac{\eta(\tau)}
{\vartheta\left[\begin{smallmatrix}1/2+u\\1/2+w\end{smallmatrix}\right](\tau,0)}
\right|^2,\qquad
n_i(a,b)=\left|\det(1-\theta_i^{\gcd(a,b,N_i)})\right|,
\quad (N_1,N_2,N_3)=(6,6,3).
$$

Para $u\ne0$, la expansión del producto theta da los niveles $u+n$ y $1-u+n$ con caracteres $e^{\pm2\pi i w}$, y el término cero de energía complejo $-1/12+u(1-u)/2$. Los centros clásicos son los puntos que fijan simultáneamente las dos potencias de giro. El subgrupo que generan equivale al giro por $\gcd(a,b,N_i)$. Para $u=0,w\ne0$, el cero de nivel en el producto theta aporta $|1-e^{2\pi i w}|^2$, que cancela el determinante de puntos fijos del numerador. Queda la traza oscilatoria sin momentos ni enrollamientos invariantes en ese plano. [Dixon et al., *Strings on orbifolds II*](https://doi.org/10.1016/0550-3213(86)90287-7), [Groot Nibbelink, ecuaciones (2.46)–(2.48)](https://arxiv.org/abs/2012.02778).

## Las treinta y seis trazas

**`heuristic` (aplicación de los bloques del orbifold a estos datos).**

Las fórmulas anteriores dan cada entrada en

$$
\mathcal Z_{a,b}
=\mathcal E(\tau)\left[\prod_{i=1}^{3}B_i(a\xi_i,b\xi_i)\right]
G_{a,b}(\tau,z_L)
\overline{F^{\mathsf V}_{a,b}(\tau,z_R)-F^{\mathsf S}_{a,b}(\tau,z_R)},\qquad
\mathcal Z_{\rm orb}=\frac16\sum_{a,b=0}^5\mathcal Z_{a,b}.
$$

$\mathcal E=\tau_2^{-1}|\eta|^{-4}$ es el bloque de dos bosones externos de cono de luz sin la normalización común de volumen. Cada entrada de la tabla fija los multiplicadores geométricos. El símbolo $\mathcal L$ indica el bloque Narain del plano 3 en esa entrada, y $\mathcal U$ los tres bloques Narain. Las otras contribuciones geométricas siempre son los cocientes theta y eta de las fórmulas previas.

| $a\backslash b$ | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| 0 | $\mathcal U$ | 3 | 27 | $16\mathcal L$ | 27 | 3 |
| 1 | 3 | 3 | 3 | 3 | 3 | 3 |
| 2 | 27 | 3 | 27 | 3 | 27 | 3 |
| 3 | $16\mathcal L$ | 3 | 3 | $16\mathcal L$ | 3 | 3 |
| 4 | 27 | 3 | 27 | 3 | 27 | 3 |
| 5 | 3 | 3 | 3 | 3 | 3 | 3 |

El cociclo de vacío relativo de la parte gauge y de la derecha conjugada es $e^{-\pi iab(V^2-v^2)}=(-1)^{ab}$. En la traza $(a,b)$, la fase conjunta de los pesos desplazados $P+aV$ y $q+av$, antes del oscilador geométrico, es

$$
\exp\left(2\pi i b\left[(P+aV)\cdot V-(q+av)\cdot v
-\frac a2(V^2-v^2)\right]\right).
$$

Esto recupera la proyección usada para el estado sin masa $a=1,P=0,q=(0,0,0,1)$. Su fase base es $e^{2\pi i b\,5/6}$ y el oscilador de nivel $1/6$ aporta $e^{2\pi i b/6}$. [Cabo Bizet et al., ecuación (2.9)](https://arxiv.org/abs/1301.2322).

## Covarianza exacta

**`heuristic` (deducción analítica por Poisson).**

Con $r=\operatorname{rk}L$, la transformada de Fourier de la gaussiana en el canal $S$ es

$$
\widehat f(k)=(-i\tau)^{r/2}
e^{\pi i\tau(B+z/\tau-k)^2}.
$$

El desplazamiento de la clase $\mu+A$ en la suma de Poisson pesa cada $k$ por $e^{2\pi ik\cdot(\mu+A)}$. Tras $P=-k$, se separa $e^{\pi i z^2/\tau}$ y el término $e^{-2\pi iP\cdot\mu}$ solo depende del coset de $P$. Entonces

$$
\begin{aligned}
\mathcal Q_{L,\mu}[A,B](-1/\tau,z/\tau)
&=\frac{(-i\tau)^{r/2}e^{\pi iz^2/\tau}}{\sqrt{|L^*/L|}}
\sum_{\nu}e^{-2\pi i\mu\cdot\nu}\mathcal Q_{L,\nu}[B,-A](\tau,z),\\
\mathcal Q_{L,\mu}[A,B](\tau+1,z)
&=e^{\pi i\mu^2}\mathcal Q_{L,\mu}[A,A+B](\tau,z).
\end{aligned}
$$

En la segunda igualdad se usa $e^{\pi ip^2}=e^{\pi i\mu^2}$, pues $L$ es par. El factor $e^{-\pi i A\cdot B}$ es precisamente el que convierte el término cuadrático en el nuevo segundo argumento. El cociente geométrico $|\eta/\vartheta|^2$ sigue el mismo cambio de etiquetas de $S,T$. Bajo $S$, el segundo índice de la característica $1/2-u$ es el representante equivalente a aplicar $(u,w)\mapsto(w,-u)$; los multiplicadores complejos se cancelan en módulo cuadrado. Bajo $T$, el segundo índice cambia a $1/2+w+u$. Los números de centros son invariantes porque los pares transformados generan el mismo subgrupo. En el bloque Narain la paridad prueba $T$ y Poisson sobre la red autodual de signatura $(2,2)$ da el peso $(1,1)$, cancelado por las cuatro funciones eta. [Groot Nibbelink, ecuaciones (3.17)–(3.21)](https://arxiv.org/abs/2012.02778).

Las potencias de $\eta$ cancelan los pesos de $S$ de gauge y fermiones. En $T$, el bloque gauge multiplica por $e^{2\pi i/3}$. La matriz quiral de los cosets derechos es

$$
S_{D_4}=\tfrac12\begin{pmatrix}
1&1&1&1\\1&1&-1&-1\\1&-1&1&-1\\1&-1&-1&1
\end{pmatrix},\qquad
T_{D_4}=\operatorname{diag}(e^{-\pi i/3},e^{2\pi i/3},e^{2\pi i/3},e^{2\pi i/3}).
$$

Por tanto, para los cuatro bloques completos con derecha conjugada, la matriz de $S$ es $S_{D_4}$ y la de $T$ es $\operatorname{diag}(-1,1,1,1)$. Las etiquetas se transforman como $S\colon(a,b)\mapsto(b,-a)$ y $T\colon(a,b)\mapsto(a,a+b)$, acompañadas bajo $S$ por el factor común $e^{\pi iz_L^2/\tau-\pi i\bar z_R^2/\bar\tau}$.

Los bloques gauge y fermiónico por separado son cuasiperiódicos. Para $r_0=V$ o $v$, sustituir $a\mapsto a+6$ multiplica por $e^{-\pi i6b r_0^2}$, mientras que $b\mapsto b+6$ da $e^{+\pi i6a r_0^2}$. Los signos de ambos coinciden porque $6V^2=7$ y $6v^2=1$. Al reducir tras $S$ sale $(-1)^b$ solo si $a>0$. Al reducir tras $T$ sale $(-1)^{a\lfloor(a+b)/6\rfloor}$. En ambos casos las dos fases desaparecen en el producto físico. La combinación firmada $\mathsf V-\mathsf S$ tiene autovalor uno de las matrices completas. Las 36 entradas firmadas con fuentes se permutan bajo $S,T$, con el factor común de Jacobi cuando se transforma la fuente.

## GSO, espín fijo y potencial químico

**`heuristic` (aplicación de la biyección de trialidad).**

La reflexión ortogonal en $u_0=(-1,1,1,1)/2$ preserva $D_4$, intercambia sus cosets vectorial y espinorial, y fija $v$ porque $u_0\cdot v=0$. En cada traza cambia de variable $p\mapsto p-2(p\cdot u_0)u_0$. Por eso, $F^{\mathsf V}_{a,b}(\tau,0)=F^{\mathsf S}_{a,b}(\tau,0)$ término a término bajo la biyección. El cero de cada traza firmada aparece después de establecer la covarianza. Es la cancelación por el espinor común a las dos holonomías. [Groot Nibbelink et al., ecuación (15) y apéndice A](https://arxiv.org/abs/1710.09237).

Para comprobar la covarianza sin esa cancelación se puede usar un $z_R$ genérico, o conservar los cuatro bloques con espín y paridad temporal especificados. En la base $(O+\mathsf V,O-\mathsf V,\mathsf S+\mathsf C,\mathsf S-\mathsf C)$, $S$ permuta la segunda y la tercera entradas, y $T$ permuta las dos primeras con signo menos. Las demás entradas quedan fijas en cada matriz respectiva. Son transformaciones de las trazas con su etiqueta de giro, incluyendo el mismo factor de Jacobi para $S$ cuando hay potenciales.

## Comprobación reproducible

**`formal`.** Las pruebas `gso_s_invariant`, `gso_t_cancels_gauge`,
`relative_phase_periodic` y `triality_fixes_twist` verifican las
matrices, la paridad del cociclo y la ortogonalidad de la reflexión.
[Pruebas Lean](../lean/FourDStrings/HeteroticTorusPhases.lean).

**`numerical`.** La prueba usa 63 cifras de trabajo en
$\tau=0.217+1.03i$, un toro hexagonal de radio $1.17$ en unidades
$\alpha'=1$ y potenciales genéricos distintos para gauge y espín.
Verifica $S,T$ en los 36 pares para las sumas completas compactas
y los cuatro cosets de espín, incluidos los factores $\eta$ y el
factor no compacto. La norma del error es menor que $10^{-42}$
por la mayor de una unidad y la magnitud esperada. También verifica
periodicidad de la traza completa con potenciales, la cancelación
a potencial nulo y diferencia firmada no nula a potencial genérico
en todos los pares.
[Test reproducible](../tests/test_heterotic_modularity.py).
