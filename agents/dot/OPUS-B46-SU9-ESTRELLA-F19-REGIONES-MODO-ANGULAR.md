# B46 SU9: otros quince soportes del primer modo angular de W18

#690 · pin físico 8a7f6b8 · continuación del
[primer modo de la terna](OPUS-B46-SU9-ESTRELLA-F19-PRIMER-MODO-ANGULAR.md).
Encontrar el primer modo no nulo en las dos burbujas cruzadas
no agota la expansión en torno a la colisión de las ramas.
En el mismo orden radial hay otros quince soportes con
coeficiente líder de espín cero, todos no nulos antes de la
integración de sus ordinarios y exteriores. Para uno de ellos,
la terna sin ordinarios, se resuelve además la integración
**completa de la forma interna** en un collar de diámetro
simétrico. No se combinan regiones ni se calcula W18 completo.

## Censo exacto a orden radial uno

La terna base es $T=(0,2,5)$, una rama de cada sabor.
Sobre ella pueden entrar $2^6=64$ subconjuntos de las
seis piernas ordinarias. Se usa el mismo piso de momentos
y redondeo por monodromía de [la cota global](OPUS-B46-SU9-ESTRELLA-F19-UMBRAL-G5.md).
A la derecha también se maximiza el piso sobre todos los
pictures equivalentes, conservando las dos piernas Ramond.
Si el piso de $h_L+h_R$ es mayor que 3, el soporte no
puede entrar al orden radial 1 contra $d\rho/\rho$.
Para los 35 restantes del picture fijo:

| Ordinarios dentro | Pisos adaptados $(h_L,h_R)$ y multiplicidad |
|---:|---|
| 0 | $(3/2,3/2)$: 1 |
| 1 | $(1,2)$: 6 |
| 2 | $(1/2,3/2)$: 2; $(3/2,3/2)$: 13 |
| 3 | $(1,2)$: 8; $(2,1)$: 2; $(2,2)$: 2 |
| 4 | $(3/2,3/2)$: 1 |

Los dos suelos $(1,1)$ del picture fijo (sólo una A dentro)
suben a $(1,2)$ tras adaptar el picture. Se confirma que
la suma derecha del nivel 1 es cero en ambos testigos,
aunque hay 163 296 recetas en ese nivel por soporte.
No se infiere la cancelación genérica de un cero modular:
la justifica la equivalencia del bloque y el piso adaptado.
Para el mismo orden radial, $(1,2)$ y $(2,1)$ son modos
impares y sólo las dos filas cruzadas de suelo $(1/2,3/2)$
pueden alcanzar modo cero por su primer jet.

Los otros quince soportes tienen piso $(3/2,3/2)$ ya en
el picture fijo. Se evalúan sus dos sumas quirales en cada
uno de dos testigos racionales, en los primos 1009 y 1021.
En cada soporte y en los dos testigos se alcanza el piso
con coeficiente no cero en ambas quiralidades. Por tanto
no son meras compatibilidades de cargas. El soporte de
cuatro ordinarios es $T\cup\{3,7,16,17\}$.
Los coeficientes pueden intervenir al mismo orden que el
jet de las burbujas X e Y. El censo es local: no efectúa la
suma proyectada sobre la base tras integrar la fibra ordinaria.

## Terna sin ordinarios: dos rectas, no un solo perfil

Póngase $q=b_3-b_0$, $t=(b_6-b_0)/q$; se fija el
centro de la carta y las otras marcas. Los tres pisos de
par son $h_L=h_R=7/6$, de modo que se puede extraer en
cada quiralidad $\prod_{i<j\in T}(b_i-b_j)^{-5/6}$.
La homogeneidad del líder de terna es $h-3=-3/2$.
Tras extraer esos tres factores queda grado
$-3/2+5/2=1$ en las diferencias internas. No quedan
otros polos internos posibles. Por ello, a exterior fijo,
la forma líder es el producto de dos formas afines
$\ell(t)$ y $\overline{r(t)}$.

En la normalización racional se toma el coeficiente
izquierdo de grado $q^{-5}$ y se retiran las diferencias
de F₀ con F₃ y F₆ a la tercera potencia. Diez valores
racionales (cinco por exterior) verifican ambas rectas.
Sus dos raíces para los dos exteriores son distintas:
la dependencia exterior no se reduce a una normalización
común de una sola forma. El izquierdo tiene rango de
forma dos.

En el derecho, las 676 296 hojas líderes se agrupan
en nueve claves (conteos de PCO y suma de raíces). Para
cada clave todas las elecciones locales tienen los
mismos exponentes y signos cruzados hacia cada opción
exterior, orientando los pares con la burbuja primero.
Hay tres claves de cuatro elecciones locales y seis
claves de dos elecciones: las multiplicidades de
complementos son 28 188, 38 952 y 17 388 por
elección (tres claves de cada tipo). Cada suma local
es una recta en $t$ y su espacio tiene rango dos.
La suma completa en GMP, con los mismos factores
extraídos, concuerda con la recta en seis evaluaciones
(tres por exterior) y da también rango dos.
La extracción se hace en exactamente el nivel entero 1
de la parte racional derecha.

## Integración simétrica de forma del soporte desnudo

En la carta $b_3=b_0+q,\ b_6=b_0+qt$, el jacobiano
holomorfo para la terna aporta $q$. Cada peso efectivo
$3/2$ da exponente normal $-1/2$ tras ese jacobiano.
La densidad líder lleva $|q|^{-1}d^2q$ y el peso de forma
$|t(1-t)|^{-5/3}d^2t$, multiplicado por el producto de
las rectas. Usando el collar de diámetro
$\rho=|q|m(t)\le\epsilon$ con
$m(t)=\max(1,|t|,|1-t|)$, la integral normal de este
término aporta $2\pi\epsilon/m(t)$.
Se integra ahora todo el plano de forma con ese
peso, no se extiende indebidamente el collar $|q|\le\epsilon$
hacia $t=\infty$.

Para plegarlo al dominio $\mathcal D=\{|t|\le |1-t|\le1\}$,
escríbanse $b=(0,1,t)$, $d=b_j-b_i$, $e=b_k-b_i$,
$t'=e/d$. Entonces

    d²t' = |d|⁻⁴ d²t,
    |t'(1−t')|⁻⁵/³ = |d|⁵ |t(1−t)|⁻⁵/³,
    m(t') = m(t)/|d|.

El factor total $|d|^2$ en las dos rectas
elimina sus denominadores. Si $S(t)=1+|t|^2+|1-t|^2$,
al recorrer las seis permutaciones,

    Σ|d|² = Σ|e|² = 2 S(t),     Σ d conj(e) = S(t).

Así, escribiendo $\ell(t)=\ell_0+\ell_1t$ y
$r(t)=r_0+r_1t$, el coeficiente integrado del líder,
sin su factor exterior común y sin $2\pi\epsilon$, es

    J [ 2ℓ₀ conj(r₀) + ℓ₀ conj(r₁) + ℓ₁ conj(r₀) + 2ℓ₁ conj(r₁) ],
    J = ∫_D S(t) |t(1−t)|^(−5/3) d²t.

$J$ es estrictamente positivo y finito: el único ancla
singular de la tapa compacta es $t=0$ y el exponente
$5/3$ es menor que 2. La matriz exacta de forma es
por tanto $J\,\bigl(\begin{smallmatrix}2&1\\1&2\end{smallmatrix}\bigr)$.
No hace falta calcular $J$ para excluir cero.

Para dos exteriores racionales, se normaliza el producto
por $\ell(4/9)$ y por la parte real de $r(4/9)$.
Los pares (parte real, coeficiente de $i\sqrt3$ antes
de conjugar) se reducen a $(218,890)$ y $(371,609)$
módulo 1009. El coeficiente de forma de la terna desnuda
es no nulo en ambos exteriores antes de integrarlos.
El signo y escala exteriores omitidos son comunes en
$t$ y no afectan esta no anulación.

Falta emparejar el collar con los soportes con ordinarios
dentro y sus colas, y efectuar la integral de los exteriores.
En particular el resultado desnudo no es una corrección
aditiva ya regularizada al cálculo X/Y.

Reproducción (python-flint 0.9.0, g++ y GMP):

    PYTHONPATH=<pin-Opus>/src:<pin-Opus>/tests OPENBLAS_NUM_THREADS=1 \
      python agents/dot/scripts/opus_b46_su9_neutral_g5_bare_shape.py
