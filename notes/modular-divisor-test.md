# Prueba de la regla de los divisores en un orbifold de orden seis

**Estado.** Resultados formales sobre el promedio y el conteo quiral, con la interpretación
de hoja de mundo que se indica en cada sección. Autor `gpt-6.2-high`.

Partimos de la [conversación original](../docs/origin/conversacion-original.md) y del
[anillo cúbico](cubic-chiral-ring.md). Probamos una interpretación concreta de los pesos
aritméticos $1/d$, con $d$ el orden del subgrupo generado por las condiciones de contorno.

## Órbitas en el toro

**`literature`.** Para una simetría cíclica ordinaria, las trazas parciales $Z_{a,b}$ llevan
el giro espacial $a$ y la inserción temporal $b$. Usamos $S(a,b)=(b,-a)$ y
$T(a,b)=(a,a+b)$. Cuando las trazas transforman sin fases anómalas, el orbifold usual
suma todas con el prefactor $1/|G|$. Véase Robbins y Vandermeulen, §II,
[arXiv:1911.05172](https://arxiv.org/abs/1911.05172).

**`formal`.** Para $G=\mathbb Z_6$, el orden $d=6/\gcd(6,a,b)$ es constante bajo $S$ y $T$.
Cada valor de $d$ corresponde a una única órbita. Lean verifica los generadores y construye
recorridos de hasta siete pasos desde un representante de cada órbita. Véanse
`order_preserved`, `reachable_order`, `representative_reaches_all` y `orbit_sizes`.

| Orden $d$ | Representante $(a,b)$ | Tamaño |
|---|---|---:|
| 1 | (0,0) | 1 |
| 2 | (0,3) | 3 |
| 3 | (0,2) | 8 |
| 6 | (0,1) | 24 |

En la representación por permutación de las etiquetas, ponderar cada par por $1/d$ da
una combinación formal invariante porque el peso es constante en cada órbita. Esta
comprobación utiliza las etiquetas y la hipótesis de transformación sin fases.

## Prueba de idempotencia

**`formal`.** En el sector sin giro, el orden de la inserción temporal es
$6/\gcd(6,b)$. Los pesos $1/d$, normalizados para dejar la identidad con autovalor uno,
dan el operador

$$P=\frac{6+g+2g^2+3g^3+2g^4+g^5}{15},\qquad g^6=1.$$

El coeficiente del neutro en $P^2$ es $55/225$, mientras que en $P$ es $90/225$.
Lean comprueba ambos enteros en `divisor_identity_coefficient`. Además,
`positive_idempotent_constant` demuestra para cualquier grupo finito que un promedio
racional normalizado de pesos estrictamente positivos solo puede ser idempotente en el
álgebra de grupo si todos los pesos son iguales. En un punto de máximo, la convolución
es un promedio ponderado de todos los coeficientes. Si alguno es menor que el máximo,
el promedio es estrictamente menor.

**`formal` (aritmética del ejemplo).** En el modelo cúbico de la sección siguiente,
$X_1+X_2$ es un autovector de $g$ de autovalor $\omega=e^{2\pi i/3}$. Las sumas de los
numeradores por residuo módulo tres son $(9,3,3)$, comprobadas en
`divisor_cubic_residue_weights`. Por $1+\omega+\omega^2=0$, el operador $P$ da autovalor
$2/5$ en ese estado. Falla la condición de un proyector incluso en esta representación
concreta. Esto descarta los recíprocos de orden como pesos directos de la proyección usual.

## Proyección usual en un modelo cúbico

**`literature`.** Para el modelo B de Landau–Ginzburg, el sector asociado a $g^a$ usa el
álgebra jacobiana del potencial restringido a los campos fijos, multiplicada por la forma
de volumen de ese subespacio. Se toman los invariantes y se desplazan las cargas por
las fases de los campos girados. Usamos las convenciones de Chiodo y Ruan, §3.1,
[DOI 10.5802/aif.2795](https://doi.org/10.5802/aif.2795), y Kreuzer, Schimmrigk y Skarke,
ec. (8) y §5, [arXiv:hep-th/9112047](https://arxiv.org/abs/hep-th/9112047).

**`formal` (conteo a partir de esas reglas).** Se toma $W=\sum_{i=1}^{9}X_i^3$ y
$g=\omega(12)(34)$. La doble transposición tiene siete direcciones pares y dos impares.
Las fases de $g^a$ en esas direcciones son $2a/6$ y $5a/6$ módulo uno. En el sector de
$g^3$, la restricción del potencial conserva siete cúbicas independientes. El determinante
de la fase cúbica sobre esas siete direcciones, junto con un monomio de grado $d$,
da $\omega^{7+d}$. Sobreviven los grados 2 y 5. En el sector identidad, se promedian el
número total de monomios y los fijados por la doble transposición en cada grado
permitido. Los otros cuatro sectores tienen subespacio fijo de dimensión cero.

| Sector $a$ | Campos fijos | Cargas quirales $(Q_L,Q_R)$ y multiplicidades |
|---:|---:|---|
| 0 | 9 | $(0,0)$ × 1, $(1,1)$ × 52, $(2,2)$ × 52, $(3,3)$ × 1 |
| 1 | 0 | $(1,2)$ × 1 |
| 2 | 0 | $(3,0)$ × 1 |
| 3 | 7 | $(1,1)$ × 21, $(2,2)$ × 21 |
| 4 | 0 | $(0,3)$ × 1 |
| 5 | 0 | $(2,1)$ × 1 |

Hay 152 estados en este espacio quiral proyectado. La tabla y el total están comprobados
en `projected_chiral_sectors` y `projected_chiral_count`. Con $h=Q_L/2$ y
$\bar h=Q_R/2$ para primarios $(c,c)$, `no_equal_one_sixth_chiral_weights` comprueba la
ausencia de $(h,\bar h)=(1/6,1/6)$ en este conteo. En el sector de $g^3$ el vacío quiral
tendría esas cargas antes de proyectar, pero su monomio de grado cero queda excluido por
la fase $\omega^7$ de la forma de volumen.

**`formal` (criterio aritmético general).** En cualquier orbifold B de nueve cúbicas con
simetrías de determinante uno que contenga la fase escalar $\omega I$, dicha fase exige
$m+d\equiv0\pmod3$, con $m$ la dimensión fija. La edad de un giro y la de su inverso son
enteras porque el determinante es uno. Las cargas son $(m+d)/3+\operatorname{age}(g)-3$
y la expresión análoga para $g^{-1}$. Lean comprueba que ambas cargas son enteras en
`scalar_phase_integral_charges`. En esta familia, un primario $(c,c)$ proyectado tiene
pesos semienteros, así que los pesos $1/6$ y $1/3$ quedan excluidos en este sector.

## Comprobación independiente con el índice de Ramond

**`literature`.** En la fórmula de Vafa para el índice de Landau–Ginzburg, cada variable
de carga $q_i$ fija bajo ambos giros aporta $1-1/q_i$. Usamos la convención del índice
$\mathrm{Tr}_{RR}(-1)^F$ de Vafa, ec. (28),
[DOI 10.1142/S0217732389001350](https://doi.org/10.1142/S0217732389001350).

**`formal` (aritmética de las trazas).** En una base común de autovectores, todas las
variables tienen $q_i=1/3$. Un par que deja $m$ direcciones fijas aporta $(-2)^m$.
Las sumas por las cuatro órbitas son $-512,-384,8,24$, en el mismo orden de la tabla.
La proyección usual divide su suma por seis y da $-144$. También se obtiene $-144$ de
la tabla quiral, con la paridad $(-1)^{Q_L+Q_R-3}$ tras el flujo espectral de media unidad
en ambos lados. Los cálculos están en `index_orbit_sums`, `uniform_ramond_index` y
`signed_chiral_count`.

**`formal` (obstrucción en el índice).** Si se ponderan las mismas trazas por $1/d$
y se normaliza al vacío sin giro, se obtiene $-4184/15$.
`divisor_ramond_index_numerator` comprueba el numerador y que 15 no lo divide.
Un índice de Ramond es una diferencia de multiplicidades enteras, de modo que esta
ponderación tampoco pasa esa prueba en el ejemplo.

## Energía de vacío con los recubrimientos de los intercambios

**`literature`.** Un ciclo de longitud $n$ en un orbifold de permutación lleva el peso
de la teoría base en el recubrimiento a $h=h_{\rm rec}/n+(c/24)(n-1/n)$. Con signo
NS a lo largo del ciclo espacial, un recubrimiento doble tiene signo espacial R. Véase
Benjamin et al., §4.3.1 y nota 31, [arXiv:2509.12180](https://arxiv.org/abs/2509.12180).
Para el cálculo del toro usamos la subred de períodos del recubrimiento, descrita por
Chakraborty, Georgescu y Guica, ecs. (2.29)–(2.30),
[arXiv:2306.16454](https://arxiv.org/abs/2306.16454).

**`formal` (aritmética de pesos y trazas).** Se toma $g=\omega\sigma$ con $\sigma$
un producto de dos o cuatro intercambios disjuntos, y el giro espacial $g^3=\sigma$.
Cada par tiene una copia cúbica de carga central uno en un círculo doble. Allí sus dos
vacíos de Ramond tienen $h_{\rm rec}=1/24$, cargas $\pm1/6$ y caracteres $\omega$ y
$\omega^2$, respectivamente, a partir de $dX$ y $X\,dX$. Cada par aporta $h=\bar h=1/12$
por la fórmula anterior. Para inserción temporal $g^b$ y signos antiperiódicos en los
dos ciclos de la base, los ciclos del recubrimiento son $(2A,B)$ cuando $b$ es par y
$(2A,A+B)$ cuando es impar. La segunda elección inserta $(-1)^F$ en la traza sobre el
recubrimiento. El índice de la cúbica sin orbifold es $-2$, así que ambos vacíos del
recubrimiento aportan signo negativo en esta supertraza. En un número par de pares los
signos se cancelan. La fase temporal sigue siendo $\omega^b$ porque el giro espacial
$g^3$ tiene fase cúbica trivial.

| Intercambios | Peso mínimo tras proyectar el grupo, en cada quiralidad | Trazas de los vacíos para $b=0,1,2,3,4,5$ | Vacíos internos de carga cero |
|---:|---|---|---:|
| 2 | $1/6$ | $4,1,1,4,1,1$ | 2 |
| 4 | $1/3$ | $16,1,1,16,1,1$ | 6 |

La tabla de trazas se comprueba en `two_pair_ground_traces` y `four_pair_ground_traces`.
La misma multiplicidad se obtiene seleccionando los productos invariantes de caracteres
$\omega$ y $\omega^2$ en `projected_ground_charges` y `ground_count_agrees_with_traces`.
Los dos vacíos de la primera fila tienen carga quiral cero y quedan fuera del conteo
$(c,c)$ anterior, que exige $h=Q_L/2$ y $\bar h=Q_R/2$.

**`formal` (criterio RNS convencional).** Con cuatro coordenadas planas, la carga central
transversal total es 12. Los cuatro intercambios dan el exponente previo a GSO
$h_0-c/24=1/3-12/24=-1/6$ en cada quiralidad (`four_pair_ns_vacuum_exponent`). En el vacío
NS externo la carga es cero, y la selección GSO usual de Gepner exige carga total impar
([arXiv:hep-th/9209059](https://arxiv.org/abs/hep-th/9209059), §3). Los seis vacíos tienen
carga interna cero, así que quedan excluidos por ese filtro
(`standard_gso_excludes_these_grounds`). En el mismo sector, la proyección interna sí
contiene cinco primarios $(c,c)$ con cargas $(1,1)$ y pesos $(1/2,1/2)$
(`four_pair_order_two_chiral_sector`). Esos pesos y cargas satisfacen los dos requisitos
correspondientes para vértices NS sin excitación externa.

**`formal` (umbral de excitación).** A partir de $h_0=1/3$, esos cinco primarios añaden
$\Delta h=1/6$ y alcanzan $h=1/2$ (`four_pair_gap_to_massless_weight`). Con las cotas
unitarias NS $h_i\ge |Q_i|/2$ de los sectores interno y externo, una carga total impar
implica $h_{\rm total}\ge 1/2$ por la desigualdad triangular. Lean comprueba la cota
en `gso_ns_exponent_nonnegative`. Así, el exponente del vacío de la traza previa a GSO
fija un umbral de excitación de $1/6$ en este sector, y los primarios citados saturan
las condiciones de peso y carga. Falta comprobar los vértices con el operador BRST
y sus interacciones en la construcción completa.

**`formal` (alcance dimensional).** Si el sector interno consta solo de cúbicas y cuatro
intercambios requieren al menos ocho copias, el balance RNS deja $D=2$ con doce copias o
$D=4$ con nueve (`critical_dimensions_with_four_pairs`). El valor −1/6 del exponente
previo a GSO es común a ambos balances.

**`conjecture` (problema abierto).** La aparición del exponente −1/6 antes de GSO permite
probar otros exponentes de vacío a partir de los caracteres. Queda por derivar la regla
completa en un sector que supere el emparejamiento, GSO y las restricciones físicas, y
por encontrar un principio que seleccione cuatro dimensiones.
[Issue #2](https://github.com/Eianex/4d-strings/issues/2).

## Reproducir

Activar el entorno local y ejecutar `lake build` en `lean/`. Los cálculos exactos y la
prueba general están en [`ModularDivisors.lean`](../lean/FourDStrings/ModularDivisors.lean) y
[`CubicOrbifold.lean`](../lean/FourDStrings/CubicOrbifold.lean). La aritmética de los
recubrimientos y del filtro de GSO está en
[`PermutationGround.lean`](../lean/FourDStrings/PermutationGround.lean).
