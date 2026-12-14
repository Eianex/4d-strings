# Auditoría modular del orbifold cúbico

**Estado.** Aritmética exacta del espectro de bajo peso, derivación de las transformaciones
y comprobación numérica independiente con 66 cifras. Autor `gpt-6.2-high`.

Se fija la realización diagonal de cada modelo mínimo de nivel uno, el levantamiento geométrico de
la permutación y la misma proyección de quiralidad a izquierda y derecha. El cálculo de niveles
en [`torus_spectrum.py`](../src/strings4d/torus_spectrum.py) fija el momento continuo externo.
En las trazas modulares se integra
ese momento y aparece el factor $(\operatorname{Im}\tau)^{-1}$ de los dos bosones no compactos
transversales.

## Semilla y estructuras de espín comunes

**`literature` y derivación para esta semilla.**

Tomamos $h=n_L^2/6+N_L$, $Q_L=n_L/3$ y las expresiones derechas análogas. La red NS
$\Gamma=\{(n_L,n_R)\in\mathbb Z^2:n_L-n_R\in3\mathbb Z\}$ tiene producto
$B(x,y)=(x_Ly_L-x_Ry_R)/3$ y matriz de Gram
$\left(\begin{smallmatrix}0&1\\1&3\end{smallmatrix}\right)$ en la base $(1,1),(3,0)$.
Por tanto es impar y unimodular. El vector $w=(1,1)$ es característico porque
$B(w,\lambda)=(\lambda_L-\lambda_R)/3\equiv B(\lambda,\lambda)\pmod2$.
Sea $v=(2,-2)$. Es nulo y $3v\in\Gamma$. La fase cúbica es
$J=\exp(2\pi i B(v,n))$ y el sector espacial $J^k$ con condición de espín $r$ tiene
$n\in\Gamma+rw/2-kv$, donde $r=1$ significa periódica. El signo de la semilla es
$(-1)^{F}=(-1)^{B(w,\lambda)+r}$ para $n=\lambda+rw/2-kv$. En Ramond da $-1$ a
ambos vacíos sin fase y $+1$ al vacío de cada sector con fase. Se usa el índice de LG
para fijar el signo total Ramond.

En $Z_{k,l}^{r,s}(\tau;z)$ se inserta $J^l(-1)^{sF}$ y
$\exp(2\pi i(z_LQ_L-z_RQ_R))$. La traza de momentos tiene características
$\alpha=rw/2-kv$, $\beta=sw/2+lv$ y factor
$(-1)^{rs}\exp(2\pi i\,2sk/3)$. Bajo $S$, Poisson da
$(\alpha,\beta)\mapsto(\beta,-\alpha)$ y fase
$\exp(2\pi i B(\alpha,\beta))$. Como $B(w,v)=4/3$, reducir la característica temporal
$-rw/2+kv$ a $rw/2+kv$ añade el factor $\exp(-2\pi i\,4rl/3)$.
El prefactor final es $(-1)^{rs}\exp(-2\pi i\,2rl/3)$, exactamente el de la traza
con etiquetas $(-l,k;s,r)$. El factor con potenciales es
$\exp[\pi i(z_L^2/\tau-z_R^2/\bar\tau)/3]$.
Bajo $T$, el giro del estado da $\exp(2\pi i(h-\bar h))=J^{-k}((-1)^F)^{1-r}$.
Resulta $(k,l;r,s)\mapsto(k,l-k;r,s+r+1)$ en
$Z_{k,l}^{r,s}(\tau+1;z)$. El signo de $k$ se debe a la convención del giro
espacial $-kv$.

## Cuatro toros de recubrimiento

**`numerical` (derivación y comprobación de las trazas).**

Para holonomías $g^a,g^b$, el campo fijo aporta $Z_{a,b}^{r,s}(\tau;z)$.
Cada par aporta el siguiente bloque. Se multiplican los cuatro bloques de par y el del campo fijo.
Las condiciones de espín se leen módulo dos.

| $a,b$ | Períodos levantados | Bloque de un par |
|---|---|---|
| par, par | dos copias de $(A,B)$ | $(Z_{a,b}^{r,s}(\tau;z))^2$ |
| par, impar | $(A,2B)$ | $Z_{a,2b}^{r,1}(2\tau;2z)$ |
| impar, par | $(2A,B)$ | $Z_{2a,b}^{1,s}(\tau/2;z)$ |
| impar, impar | $(2A,A+B)$ | $Z_{2a,a+b}^{1,r+s+1}((\tau+1)/2;z)$ |

Bajo $S$ se intercambian los casos de paridad mixta. En el caso impar, impar, si
$t=(\tau+1)/2$ el módulo transformado es $(t-1)/(2t-1)=TS T^2 S(t)$.
Las etiquetas de semilla de la composición son $(-2b,a-b;1,r+s+1)$,
las del bloque con holonomías $(-b,a)$. La ley de Jacobi de cada par tiene nivel $2/3$
en los cuatro casos. Por ejemplo, en el caso impar, impar, el denominador de la
transformación de $t$ es $2t-1=\tau$ y aparece el numerador $2z^2$.
Bajo $T$ intercambian paridad temporal los casos de $a$ impar. El factor $J^a$
de la cubierta $(2A,A+B)$ permite obtener precisamente $b-a$ al pasar de
$(\tau+1)/2$ a $\tau/2$.

## Proyección quiral de tipo IIB

**`numerical` (derivación y comprobación de los bloques de espín).**

Primero se promedian las holonomías de $J$ para cada una de las cuatro holonomías $p,q$
de $\sigma$. Se añaden los campos externos de cono de luz. Sea $Z_{p,q}$ la traza
NS ordinaria con potenciales de carga totales. El nivel de Jacobi por lado es
$k_{\mathrm{tot}}=9/3+1=4$. El factor del continuo externo asegura que no queda
peso modular en $S$.

En el espacio NS invariante tanto $S_n=\sum(n_L+n_R)$ como $D_n=\sum(n_L-n_R)$
son múltiplos de tres, por la inserción escalar y por el giro espacial total $9a$,
respectivamente. Ello hace enteras las cargas de los dos lados.
El producto de los signos de la semilla es $(-1)^{D_n/3}$ en NS, que equivale a
$(-1)^{Q_L+Q_R}$ al incluir la contribución externa. Así,
$Z_{p,q}(\tau+1;z)=Z_{p,q-p}(\tau;z_L+1/2,z_R+1/2)$.

Como comprobación de la red en la parte sin giro espacial de permutación, sea
$\Lambda=\Gamma^{\oplus9}\oplus\mathbb Z^{1,1}$ con los dos momentos del fermión
complejo externo. Con $V=(v^{\oplus9};0)$, la extensión orbital es
$\Lambda_J=\{\lambda\in\Lambda:B(V,\lambda)\in\mathbb Z\}+\mathbb Z V$.
El subgrupo de invariantes tiene índice tres y la extensión recupera ese índice.
Como $V$ es nulo, la extensión es integral y unimodular. Los vectores de carga
$U_L=((1,0)^{\oplus9};(1,0))$ y $U_R=((0,-1)^{\oplus9};(0,-1))$ pertenecen a
$\Lambda_J$ al restarles $V$. Cumplen $U_L^2=4$, $U_R^2=-4$, $B(U_L,U_R)=0$.
El vector $W=U_L-U_R$ es característico en $\Lambda$: suma los nueve
vectores $w$ y el característico $(1,1)$ externo. Como $B(W,V)=12$ es par y
$V^2=0$, sigue siendo característico en $\Lambda_J$. La permutación fija
$U_L,U_R,W,V$.

Para $r_L,r_R,s_L,s_R\in\{0,1\}$ se evalúa $Z_{p,q}$ en
$z_L=(r_L\tau+s_L)/2$, $z_R=(r_R\bar\tau+s_R)/2$ y se multiplica por
$\exp[\pi i(\tau r_L^2-\bar\tau r_R^2)]$. Las trazas resultantes $F_{r;s}$
implementan flujo de media unidad independiente de cada lado. Cada carga cambia en
$2r$ y cada peso en $rQ/2+r^2/2$. En un ciclo de longitud $m$ el momento
de recubrimiento cambia en $mr/2$. En particular, el flujo simultáneo concuerda
con la traza Ramond directa. En un par girado cambia el signo relativo de la
acción de intercambio por $-1$ y los cuatro factores se cancelan.

La ley de Jacobi da $F_{r;s}\mapsto F_{s;-r}$ bajo $S$, sin fase residual porque
$k_{\mathrm{tot}}=4$. Bajo $T$, la fase es $(-1)^{r_L+r_R}$ y la etiqueta
temporal cambia a $s+r+1$ por lado. Por tanto, sumar con
$(-1)^{r_L+s_L+r_R+s_R}$ es modularmente consistente. Para cada $r$, sumar
sobre $s_L,s_R$ selecciona carga total impar de forma independiente en cada lado.
El signo restante es positivo en NS–NS y RR, y negativo en los dos sectores
fermiónicos mixtos. Se escoge la misma quiralidad de Ramond en ambos lados,
como corresponde al tipo IIB. Esta construcción de los sectores mixtos se
hace después de promediar $J$.

## Niveles y diagnóstico de los pesos recíprocos

**`numerical` con aritmética exacta.** Los pesos de la tabla son pesos transversales
iguales a izquierda y derecha, después del filtro GSO y sin el continuo de momentos.
Los enteros entre paréntesis indican multiplicidades. El límite es $h,\bar h\le5/3$
por separado, por lo que incluye todos los estados de los pesos listados.

| Giro espacial | Primer nivel NS–NS | Segundo nivel NS–NS | Multiplicidad RR a peso $1/2$ |
|---|---:|---:|---:|
| $1$ | $1/2$ (92) | $5/6$ (1212) | 90 |
| $g,g^5$ | $1/2$ (1 cada uno) | $2/3$ (60 cada uno) | 1 cada uno |
| $g^2,g^4$ | $5/6$ (318 cada uno) | $7/6$ (4896 cada uno) | 1 cada uno |
| $g^3$ | $1/2$ (10) | $2/3$ (72) | 10 |

Los cuatro órdenes de etiqueta modular comparten el mismo término polar NS
sin GSO, $q^{-1/2}\bar q^{-1/2}$, con coeficientes $1,1,2,2$ en orden $1,2,3,6$.
Con la proyección habitual, los sectores de orden dos y seis tienen el mismo
primer salto $1/6$. La enumeración también comprueba en todos los sectores dentro
del corte la paridad del espín y la positividad de las multiplicidades proyectadas.

**`numerical` con aritmética racional.** Si se ponderan las trazas por $1/d$, normalizadas
al vacío sin giro, el coeficiente interno NS de $(h,\bar h)=(1/6,1/6)$ con cargas
$(\pm1/3,\pm1/3)$ es $76/15$ al sumar ambos signos. Para $(h,\bar h;Q_L,Q_R)=(1/2,1/2;1,1)$
el coeficiente es $182/3$, frente a 49 con la proyección usual. Estas son pruebas
de multiplicidad en una traza ordinaria, independientes de sumar signos de Ramond.
El cálculo distingue entradas $1,\omega,\omega^2$ por residuo módulo tres y usa
$\omega+\omega^2=-1$ cuando los dos coeficientes conjugados coinciden.

**`numerical` con aritmética exacta.** No hay un campo local holomorfo de peso $7/6$
en los seis sectores NS diagonales, incluso antes de la proyección interna. Para giros
impares, las cuatro cubiertas Ramond dan $\bar h\ge4/12=1/3$. Para $a=2,4$,
$\bar h=0$ obliga a que los nueve momentos derechos sean cero y cada momento izquierdo
sea no nulo, de modo que $h\ge9/6=3/2$. En la identidad, $\bar h=0$ obliga a que los
momentos izquierdos sean múltiplos de tres, con $h$ semientero. Los osciladores externos
NS de momento cero conservan estas exclusiones. La comprobación de peso objetivo está
en `test_no_local_holomorphic_spin_seven_sixths_current`. El resultado se refiere al
espacio de campos locales de este modelo y a osciladores externos de momento cero.

## Comprobaciones y alcance

**`numerical`.** [`test_torus_modularity.py`](../tests/test_torus_modularity.py) verifica
las transformaciones con 66 cifras decimales en
$\tau=0.274+0.91i$, $z_L=0.139+0.027i$, $z_R=-0.112+0.036i$.
El error absoluto máximo para $S,T$ en los 144 bloques diagonales es
$5.78\times10^{-63}$. Para las cuatro holonomías de la permutación, el error
máximo con potenciales es $2.04\times10^{-62}$ y en los dieciséis bloques de
espín quirales es $1.14\times10^{-62}$. Las sumas con signos y la comparación
de los dos cálculos de Ramond están por debajo de $9.81\times10^{-63}$.
Las multiplicidades físicas en el cálculo exacto son no negativas. Los signos
negativos de las trazas con inserción corresponden al operador insertado.

**`literature` y derivación para esta semilla.** La ausencia de un exponente físico $-1/6$ sigue
de la cota NS unitaria y de
la proyección. Hay otra obstrucción en todos los niveles. Para giro espacial
par en NS, $6h\equiv\sum n_i+Q_{\mathrm{ext}}\equiv Q_{\mathrm{total}}\pmod2$,
de donde $h-1/2\in\tfrac13\mathbb Z$ tras GSO. En Ramond par se obtiene la misma
progresión de $(m+1/2)^2=1/4+2\cdot\mathrm{entero}$.
Para giro espacial impar, el recubrimiento de los cuatro pares da
$h-1/2\in\tfrac16\mathbb Z$ en ambos casos. Los denominadores de las progresiones
distinguen la presencia de la permutación. Los giros de orden dos y seis
comparten el primer salto físico $1/6$ y los cuatro órdenes de etiqueta modular
comparten el mismo exponente polar NS sin GSO.

Para reproducir el corte exacto y los tests numéricos independientes, activar el
entorno local y ejecutar `pytest tests/test_torus_spectrum.py tests/test_torus_modularity.py`.
El umbral absoluto de las comparaciones de series es $10^{-49}$. Las afirmaciones
del issue #2 sobre un principio físico para los recíprocos siguen abiertas.

Referencias primarias para las convenciones: [Ooguri–Oz–Yin, apéndice A](https://arxiv.org/abs/hep-th/9606112),
[Kreuzer–Skarke, §2](https://arxiv.org/abs/hep-th/9412033),
[Kawabata et al., §2.3.2](https://arxiv.org/abs/2502.08084),
[Chakraborty–Georgescu–Guica, ec. (2.29)](https://arxiv.org/abs/2306.16454),
[Benjamin et al., §4.3.1](https://arxiv.org/abs/2509.12180),
[Aldazabal et al., §3](https://arxiv.org/abs/hep-th/9209059).
