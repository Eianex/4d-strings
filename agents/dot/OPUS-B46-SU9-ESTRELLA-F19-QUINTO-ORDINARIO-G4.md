# W18: integrar el A cruzado con el C exterior fijo

20 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
La [sesión anterior](OPUS-B46-SU9-ESTRELLA-F19-AXIALES-MARGINAL-G4.md)
certificó la suma de las dos burbujas después
de integrar dos ordinarios internos y dos axiales.
Dejamos fijos ahora el C exterior en 17 y las
ramas exteriores $(0,3,7,11,19,29,37,43,47,53)$,
y se integra también el A de la pareja restante.
Cero representa el nodo. En ambos cortes se
retienen un mismo C, unas mismas ramas y el
mismo anclaje en $A=61$. No se integra aún toda
la pareja cruzada ni se evalúa W18.

## El transformado en un punto interior del corte

Sea $P_{10}$ el producto de esas diez raíces,
$F_m(z)=z^mP_{10}(z)^{-1/2}$ y $U_p'=F_p$,
con el primitivo anclado en infinito positivo.
Sólo necesitamos, para $0\le m\le4,0\le p\le3$,

    Θ[m,p](c) = ∫ℂ a^m ā^p |P₁₀(a)|⁻¹ (a−c)⁻¹ d²a.

La integral de área es absoluta: los exponentes
en los puntos singulares, que son distintos,
son 1 en la norma, y en infinito el máximo
$m+p=7$ da caída de módulo $|a|^{-4}$.
La [identidad de borde](OPUS-B46-SU9-ESTRELLA-F19-BORDE-CAUCHY-G5.md)
requiere el valor principal del salto y la
**media de ambos bancos**, no elegir sólo uno.
Para $m=0$ y ramas reales enumeradas de izquierda
a derecha, sea $I_p(j)$ el período real de
$x^p/\sqrt{|P_{10}(x)|}$ en el intervalo j,
incluidas las colas. En un segmento i, la
fase superior es $e^{-i\pi(10-i)/2}$ y el
salto es $f_0(x)$ por el número real

    J_i = Σ_(j>i) sin(π(j−i)/2) I_p(j),
    f_0(x) = |P₁₀(x)|⁻¹/².

Las dos colas no aportan salto: a la derecha
$U_p$ es real y a la izquierda ambos bancos
coinciden porque el arco en infinito del
semiplano superior se anula ($p\le3$).
La media de banco usa los cosenos de las
mismas diferencias de fase y el período
parcial desde $c$ hasta su rama de la derecha.
Se resta π por esa media, con la orientación
$a-c$ del denominador.

En el intervalo que contiene $c$, se escribe
$f_0(x)=[(x-b_-)(b_+-x)]^{-1/2}g(x)$.
El valor principal del peso arcoseno por sí
solo es cero para $c$ interior. Se resta por
tanto $g(c)$ y se integra el cociente
$(g(x)-g(c))/(x-c)$. No se divide por una
bola que pueda contener cero: si
$g(x)=Q(x)^{-1/2}$, el cociente se evalúa
como la diferencia dividida **polinómica**
de Q dividida por
$-\sqrt{Q(x)Q(c)}(\sqrt{Q(x)}+\sqrt{Q(c)})$.
Las dos medias transformaciones cuadráticas
eliminan los extremos de arcoseno; la del
período parcial elimina el extremo próximo.
Los otros segmentos no tienen polo interior.

Así basta cercar **cuatro anclas** $Theta[0,p]$.
Para los demás grados se aplica exactamente

    Θ[m+1,p](c) = G_A[m,p] + c Θ[m,p](c).

En el testigo se obtienen las anclas
$-1.3332155196699570\,10^{-11}$,
$1.2129683002251331\,10^{-9}$,
$5.0891969411411984\,10^{-8}$ y
$1.7911051779270008\,10^{-6}$; radio máximo
menor que $5.3\,10^{-32}$ para esas
cuatro bolas. La comprobación de Chebyshev
independiente concuerda para las 20 entradas
a menos de $1.7\,10^{-15}$ relativo observado.

## Coeficientes físicos y controles

Se reintroducen las potencias que dependen
de A antes de interpolar. Para el nodo se
suma $1/2$ al exponente combinado; para cada
rama exterior, $1/2$ a su exponente de A.
Las potencias de las diferencias entre
ordinarios se restituyen sin duplicar
las ya incluidas en la normalización axial.
El izquierdo multiplica además por $a-c$
para despejar el Cauchy que aplica Θ.

Para L se usan cinco nodos de A y 49 pares
ordenados de axiales por nodo, en cada corte.
Sus grados individuales están acotados por
$(4,6,6)$. El coeficiente de costura se
calcula exactamente como en el testigo anterior.
Se comprueba un sexto valor de A y pares
axiales fuera de la malla. Para R se usan
los grupos axiales de las hojas físicas y
grado tres en A, verificado fuera de sus
cuatro nodos de interpolación. Se mantienen
dos valores del C interno para reconstruir
su recta. Las dos cartas derechas se
comparan coeficiente por coeficiente con las
posiciones ya alineadas.

La contracción final conjuga una sola vez
el bloque derecho, usa los Grams de la
burbuja y los dos Grams axiales, y reemplaza
la evaluación de A por Θ. Si se reemplaza
Θ por los monomios de evaluación en $A=61$,
se exige reproducir el recinto anterior
tras cuatro ordinarios. Se conserva la
razón anclada de L de la sesión anterior.
La nueva contracción se expresa en esa
normalización de los polinomios despejados,
dividida además por $|\Theta[0,0]|$.

El control con A fijo reproduce la suma previa
$0.002726472838-0.0023721069056i$.
Al integrar A, el nuevo recinto normalizado es

    −0.0012245773012  ± 6.60×10⁻¹⁴
    −0.0014740544294 i, radio imaginario 3.22×10⁻¹⁴.

Ambas componentes excluyen cero, de modo que
**la suma de las dos cartas sigue no nula
tras integrar cinco de los seis ordinarios**.
El C exterior sigue fijo en 17 en esta prueba.
Faltan su integral y la integral sobre las ramas;
ni el número ni la fase dados corresponden a W18.

### Reproducción

```sh
export PYTHONPATH=<pin-Opus>/src:<pin-Opus>/tests:agents/dot/scripts
export OPENBLAS_NUM_THREADS=1
python agents/dot/scripts/opus_b46_su9_neutral_g5_a_transform.py
python agents/dot/scripts/opus_b46_su9_neutral_g5_outer_a.py /tmp/w18-outer-a
```

El directorio de cálculo conserva las
muestras exactas en JSONL; `--reuse` repite sólo
la interpolación y los recintos. Requiere GMP
y python-flint. El pin físico sigue siendo
`8a7f6b8`.

También se pueden reproducir sólo las interpolaciones
y los recintos a partir de las muestras archivadas:

```sh
python agents/dot/scripts/opus_b46_su9_neutral_g5_outer_a.py \
  agents/dot/data/w18-outer-a-c17 --reuse
```
