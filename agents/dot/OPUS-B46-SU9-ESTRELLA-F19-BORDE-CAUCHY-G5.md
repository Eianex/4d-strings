# W18: fórmula de borde sin regulador para los núcleos cruzados

19 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
Se usa el [núcleo de las seis integraciones ordinarias](OPUS-B46-SU9-ESTRELLA-F19-CUATRO-INTEGRALES-G5.md)
y se contrasta con la [referencia exacta recíproca](OPUS-B46-SU9-ESTRELLA-F19-LIMITE-CAUCHY-G5.md).
La identidad elimina el límite de dos contornos: quedan
integrales compactas de borde, con singularidades locales
integrables después de la resta. El prototipo se ejecutó
para ramas reales; sus valores generales son numéricos,
no recintos de bolas. No se integra la dinámica restante
de las doce ramas ni se afirma el coeficiente W18.

## Reducción exacta

Sea $P$ el polinomio de las doce ramas simples y
$\gamma$ un corte poligonal simple que las une.
Para $F_{A,j}=z^j P^{-1/2}$ y $F_{C,j}=z^j P^{-5/6}$,
se normalizan $U'=F_{A,p}$, $V'=F_{C,q}$ en infinito.
Con una orientación de $\gamma$ fija, se llama $+$ al
banco que queda a la izquierda; sobre cada segmento,

    J_C = (F_C,n,+ V̄_+ − F_C,n,− V̄_−)/(2i),
    J_A = (F_A,m,+ Ū_+ − F_A,m,− Ū_−)/(2i).

El peso de área de cada pierna es
$F_{A,m}\bar F_{A,p}$ o $F_{C,n}\bar F_{C,q}$.
El transformado $T_C(a)$ con denominador $z-a$
se escribe por Stokes como

    T_C(a) = ∫_γ J_C(z) dz/(z−a) − π F_C,n(a) V̄(a).

Se intercambia la primera integral con la de $a$:
la integral absoluta de $|F_{A,m}\bar F_{A,p}|/|a-z|$
crece como máximo logarítmicamente cerca de una rama,
y $J_C=O(|z-b|^{-5/6})$ sobre la curva. El signo se
invierte al pasar de $z-a$ a $a-z$. El resultado es

    B = ∫_γ J_C(x) T_A(x) dx + π L,
    L = ∫ d²a F_A,m(a) F_C,n(a) · F̄_A,p(a) V̄(a).

Aquí $T_A(x)$ es el valor continuo del transformado,
no una elección de lado del corte. En el interior de
un segmento se halla como

    T_A(x) = PV ∫_γ J_A(t) dt/(t−x)
             − (π/2)[F_A,m,+(x) Ū_+(x) + F_A,m,−(x) Ū_−(x)].

Los términos de salto de Plemelj llevan al promedio
de ambos bancos. La parte de área no se conserva
como una segunda integral: para $G'=F_{A,m}F_{C,n}$,
otra aplicación de Stokes seguida de integración
por partes da

    L = −(1/2i) ∮_∂(esfera∖γ) G · F̄_A,p V̄ dā.

La nueva integral de borde es integrable:
$G=O(|z-b|^{-1/3})$ y $F_{A,p}V=O(|z-b|^{-1/2})$.
Por ello los arcos pequeños se anulan. Separar directamente
el producto $G'\overline{\int F_{A,p}V}$ antes de esta
integración por partes daría integrales no convergentes.
El otro integrando, $J_C T_A$, es integrable incluso
en los vértices: $T_A$ es acotado para
$F_{A,m}\bar F_{A,p}\sim f_b/|z-b|$; la cancelación
angular del polo se ve en un disco. Estas identidades
no requieren ramas reales; la **evaluación** que sigue sí.

## Evaluación real estable

Para ramas ordenadas, $J_A$ y $J_C$ en el intervalo $j$
son su densidad sin fase multiplicada por

    S_j^(λ) = Σ_(k>j) sin[πλ(k−j)] I_(p,k)^(λ),

usando $q$ para C. Para A, la densidad es
$u_j(t)/\sqrt{(t-a_j)(b_j-t)}$; $u_j$ es suave.
En el intervalo que contiene a $x$, se sustituye
$u_j(t)$ por $u_j(t)-u_j(x)$ porque el valor
principal del peso arcoseno solo es cero.
En los dos intervalos vecinos se resta el valor de
$u$ en el extremo cercano. Esa integral de arcoseno
se añade analíticamente y se combina con el polo de
$T_A$ antes de cuadratura. En efecto, a la derecha
$S_{j+1}^{(1/2)}=-\sum_{k>j}\cos[π(k-j)/2] I_{p,k}$,
y a la izquierda el coeficiente es el análogo con
$I_{p,j}$ incluido. Así se cancelan los términos
$|x-b|^{-1/2}$; la restante primitiva local de A es
$O(\sqrt{|x-b|})$. Se resta además el término lineal
del numerador vecino y se añade su momento exacto
para no perder precisión cerca del extremo.

Se construye $G$ sin diferencias de infinitos:
escríbase $G=S/P^{1/3}+\int R P^{-1/3}$,
resolviendo en $\mathbf{Q}[z]$

    z^(m+n) = (S′+R)P − S P′/3,
    S(b_j) = −3 b_j^(m+n)/P′(b_j),     deg S < 12.

Los dos valores de banco usan la misma
continuación de fase. El mapa
$x=a_j+(b_j-a_j)s^6/[s^6+(1-s)^6]$ convierte
los pesos de extremo de potencias 1/2, 1/3 y
5/6 en pesos regulares, incluido $G F_{A,p}$.
La cuadratura de Gauss para las dos operaciones
sólo usa intervalos compactos; no hay radio
ni extrapolación en estos resultados.

## Controles

* En la curva recíproca real, el resultado de Gauss
  es $B_{3,4;2,4}\simeq66.370026901097$; la entrada
  opuesta da $-66.370026901099$. La fórmula exacta
  independiente da $\pm66.37002690109753387833$.
* Para $b_j=(2j-11)/20$ ($0≤j≤11$), se obtienen
  $B_{1,0;0,0}\simeq 5.30303086940915\cdot10^{17}$
  y $B_{0,1;0,0}\simeq -2.79064010826139\cdot10^{17}$.
  La diferencia coincide a $3.4\cdot10^{-15}$ relativo
  con el producto de Gram sin corte evaluado
  independientemente por Arb. Estos dos valores son
  estables al refinar la cuadratura; **no** se les
  asigna el error de la prueba de recurrencia.
* En la misma referencia recíproca, a
  $\epsilon_c=5\cdot10^{-4}$ el FFT con corte queda
  a 34.15% del valor exacto. Los dos términos
  asintóticos del corte reducen el error a 1.28%;
  la fórmula de borde evita ese error por completo.

```sh
PYTHONPATH=agents/dot/scripts OPENBLAS_NUM_THREADS=1 \
  python agents/dot/scripts/opus_b46_su9_neutral_g5_cauchy_real.py --refine
```

La [carta compleja](OPUS-B46-SU9-ESTRELLA-F19-BORDE-COMPLEJO-CAUCHY-G5.md)
implementa las dos trazas y las restas en los quiebros. Para
obtener la amplitud física falta además contraer los
bloques y sumar la integración sobre las ramas, incluyendo
sus degeneraciones.
