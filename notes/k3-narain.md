# R170–R174 · La red de Narain de «6A izquierdo + (1/6, −1/6, 0) derecho» y su espectro

Registros R170–R174 (issues #290–#294). Autor `opus-5.5-high`, 15 de diciembre de 2026. Continúa
[k3-torus.md](k3-torus.md) (R150–R153). R152 dejó abierta la invariancia modular completa. Solo
usamos los primos 2 y 3. El código está en
[`src/strings4d/k3_narain.py`](../src/strings4d/k3_narain.py) y las pruebas en
[`tests/test_k3_narain.py`](../tests/test_k3_narain.py) (11 pruebas, unos 27 s).

## Resumen para quien tenga prisa

| Registro | Contenido | Confianza |
|---|---|---|
| R170 | Hay una red de Narain Γ^{22,6} par y autodual con un automorfismo de orden 6: forma 6A a la izquierda y giro (1/6, −1/6, 0) a la derecha. Ajusta niveles en **todos** los sectores torcidos, y las degeneraciones son enteras (18, 81, 32) | comprobado por código (exacto) |
| R171 | En ese punto, el orbifold «asimétrico» **es** el orbifold simétrico heterótico T⁴/Z₆ × T², con un desplazamiento gauge en E8 × E8 | comprobado por código + literatura |
| R172 | Espectro sin masa. En 6D: E7 × SU(2) × SU(9), n_H − n_V = 460 − 216 = 244, anomalías canceladas (Green–Schwarz). En 4D N = 2: n_V = 219, n_H = 460 | comprobado por código |
| R173 | La forma 6A izquierda (m₁ = 2) **no** es un invariante de la teoría. La misma teoría admite otra presentación con m₁ = 22. A2 depende de la presentación | comprobado por código |
| R174 | A2″ es A2′ leída con el índice «nuevo» de Cecotti–Fendley–Intriligator–Vafa, el natural para N = 2. Pero no hay mecanismo que lo iguale a D − 2: sigue siendo una elección | argumento físico |

**En una frase.** El candidato existe y es consistente, pero resulta ser una compactificación
heterótica ordinaria en K3 × T², y el «2 = D − 2» depende de cómo se escriba.

## 1. Lo básico: qué hay que comprobar

**Red de Narain.** En la cuerda heterótica, los bosones compactos llevan momentos (p_L, p_R) en una
red Γ^{22,6}: 22 dimensiones izquierdas, 6 derechas, producto escalar p_L² − p_R². La invariancia
modular del toro exige que la red sea **par** (p² ∈ 2ℤ) y **autodual** (determinante ±1). Solo
existe una red así de signatura (22, 6), salvo isomorfismo.

**Orbifold asimétrico.** Se toma un automorfismo θ de la red (una matriz entera que conserva el
producto escalar) que gira de forma distinta la parte izquierda y la derecha, y se proyecta sobre
los estados invariantes, añadiendo los sectores torcidos. Narain, Sarmadi y Vafa (Nucl. Phys. B288
(1987) 551, no releído) dieron las condiciones de consistencia para cada potencia θ^k, de orden
n_k:

1. **Ajuste de niveles del vacío:** n_k·(E_L − E_R) ∈ ℤ. E_L es la energía del vacío torcido
   izquierdo, −24/24 más a(1 − a)/4 por cada bosón con autovalor e^{2πia}. Por ejemplo, un bosón
   con signo −1 (a = 1/2) aporta 1/16.
2. **Condición de red para n_k par:** λ·θ^{k n_k/2}λ ∈ 2ℤ para todo λ de la red. Equivale a que
   n_k·p²/2 sea entero para los momentos torcidos p ∈ I* (I es la subred invariante).
3. **Degeneración entera:** el número de estados fundamentales torcidos es
   D_k = √(det′(1 − θ^k)/|I*/I|). Aquí det′ es el producto de (1 − λ) sobre los autovalores λ ≠ 1,
   e |I*/I| = |det I|.

## 2. R170: la red y el automorfismo

**Las piezas.** Γ^{22,6} = E8 ⊕ E8 ⊕ U ⊕ U ⊕ B ⊕ B.

* E8 es la red de raíces de E8 (par, autodual, 8 dimensiones izquierdas).
* U es el plano hiperbólico (Gram [[0,1],[1,0]]), con una dimensión izquierda y una derecha.
* B = A2 ⊕ A2(−1) pegado por (w, w̃). A2 es la red hexagonal: la de los enteros de Eisenstein,
  con Gram [[2,−1],[−1,2]]. A2(−1) es la misma red con el signo cambiado (la parte derecha). w es
  un peso fundamental de A2, de norma 2/3, y w̃ el de A2(−1), de norma −2/3. El vector pegado
  tiene norma 2/3 − 2/3 = 0 y reduce el determinante de 9 a 1. Así B es el toro hexagonal en su
  punto SU(3), con signatura (2, 2).

**El automorfismo θ (orden 6).**

| pieza | acción | autovalores izquierdos | derecha |
|---|---|---|---|
| E8_a | −1 en 4 coordenadas (reflexiones en e₁ ± e₂, e₃ ± e₄) | (x + 1)⁴(x − 1)⁴ | — |
| E8_b | producto de las rotaciones de orden 3 de cuatro A2 ortogonales | (x² + x + 1)⁴ | — |
| U ⊕ U | identidad (el toro «E», intacto) | (x − 1)² | (x − 1)² |
| B₄ | giro de 60° a la izquierda y a la derecha | x² − x + 1 | giro +1/6 |
| B₅ | giro de 60° a la izquierda, −60° a la derecha | x² − x + 1 | giro −1/6 |

El giro de 60° conserva el pegado porque actúa como −1 sobre A2*/A2 ≅ ℤ₃, a ambos lados.

**Comprobación de la forma 6A.** El polinomio característico izquierdo sobre los 22 bosones
internos es (x − 1)⁶(x + 1)⁴(x² + x + 1)⁴(x² − x + 1)². Es exactamente
(x² − 1)²(x³ − 1)²(x⁶ − 1)², la forma 2²3²6². Con los 2 transversos fijos da 1²2²3²6² sobre 24.
La traza sobre los 22 internos es 0 y sobre los 24 es 2. A la derecha, θ gira los tres planos
complejos como v = (1/6, −1/6, 0).

**Resultados (exactos).** La red es par, de determinante 1 y signatura (22, 6), y θ conserva el
producto escalar y tiene orden 6.

| k | n_k | E_L | E_R | vacío | todas las clases GSO | λ·θ³λ par | D_k |
|---|---|---|---|---|---|---|---|
| 1 | 6 | −1/6 | 0 | sí | sí | sí | √324 = 18 |
| 2 | 3 | −1/3 | 0 | sí | sí | — | √6561 = 81 |
| 3 | 2 | −1/2 | 0 | sí | sí | sí | √1024 = 32 |
| 4 | 3 | −1/3 | 0 | sí | sí | — | 81 |
| 5 | 6 | −1/6 | 0 | sí | sí | sí | 18 |

Algunas cuentas a la vista:

* θ: det′ = 2⁴ (los −1 de E8_a) · 3⁴ (los ω de E8_b, |1 − ω|² = 3) · 1 (los ζ₆, |1 − ζ₆|² = 1)
  = 1296. La subred invariante es D4 ⊕ U², con |I*/I| = 4. Así 1296/4 = 324 = 18².
* «Todas las clases GSO» significa que, además del estado NS más bajo, se comprobaron los pesos de
  la clase vectorial y espinorial de SO(8) (fermiones bosonizados).

No hace falta ninguna traslación en E. Esto cierra lo que R152 dejó abierto.

## 3. R171: es un orbifold simétrico disfrazado

**El hecho clave.** Los automorfismos de la teoría conforme de E8 forman el grupo de Lie E8(ℂ)
(literatura). Por eso todo automorfismo de orden finito es conjugado a un **desplazamiento**
e^{2πi V·H}, y su clase queda fijada por su orden y su subálgebra fija (clasificación de Kac).

* En E8_a, el levantamiento de θ deja fija una subálgebra de dimensión
  (248 + 0 + 24)/2 = 136. Aquí 0 es la traza sobre Cartan y 24 el número de raíces fijas. Es
  E7 × SU(2), la del desplazamiento V₁ = (½, ½, 0⁶): 126 + 2 = 128 raíces enteras.
* En E8_b no hay raíces fijas, y la dimensión fija es (248 − 4 − 4)/3 = 80. Es SU(9), la del
  desplazamiento V₂ = ⅓(1⁷, −1): 72 raíces.

**Comprobación (código).** Las funciones de partición del sector torcido coinciden coeficiente a
coeficiente hasta q², en los dos dibujos. Por ejemplo, en E8_a es 2q^{−1/12} + 56q^{5/12} +
268q^{11/12} + …, y en E8_b 9q^{1/9} + 36q^{4/9} + …. También coinciden las trazas sin torcer.
Las degeneraciones 2 y 9 del dibujo de red son las multiplicidades de los momentos desplazados más
cortos.

**Consecuencia.** Los dos bloques B con (60°, ±60°) forman el orbifold simétrico T⁴/Z₆ de K3 con
v = (1/6, −1/6), en su punto SU(3)². Así el modelo entero es la cuerda heterótica E8 × E8 en
(T⁴/Z₆) × T² con desplazamiento V = (V₁, V₂). Es una compactificación heterótica en K3 × T² en el
límite orbifold. La condición estándar de invariancia modular se cumple: V² − v² = 25/18 − 1/18 =
4/3, y 6 · 4/3 = 8 ∈ 2ℤ.

## 4. R172: el espectro sin masa

Lo calculamos en el dibujo de desplazamiento, con la proyección estándar de los orbifolds. La
multiplicidad de un estado del sector θ^k es (1/6)Σ_l χ(k, l)·e^{2πilΦ}, donde χ(k, l) es el
número de puntos fijos comunes de θ^k y θ^l en T⁴: 1, 9 y 16 para los órdenes 6, 3 y 2. Como
control, las inmersiones estándar Z₂, Z₃ y Z₆ dan los espectros conocidos: n_H − n_V = 628 − 384,
626 − 382 y 626 − 382, siempre 244.

**En 6D (módulo de Kähler genérico de T⁴).** Grupo gauge E7 × SU(2) × SU(9), de dimensión
133 + 3 + 80 = 216. Los hipermultipletes son:

| sector | contenido |
|---|---|
| sin torcer | 2 × (1,1,1), los módulos de T⁴/Z₆ |
| θ, θ⁵ | 2 × (1,2,9) |
| θ², θ⁴ | 4 × (1,1,36) + 10 × (1,1,9) |
| θ³ | 10 × (1,2,1) + 3 × (56,1,1) |

Total: n_H = 2 + 36 + 144 + 90 + 20 + 168 = 460, y n_H − n_V = 244, con un tensor
(244 = 273 − 29).

**Anomalías en 6D.** La parte irreducible tr F⁴ se cancela. Por ejemplo, para SU(9) hay 14
fundamentales y 4 antisimétricas, que dan 14 + 4·1 = 18, igual que la adjunta. La matriz de
Green–Schwarz de (a, b_E7, b_SU2, b_SU9) es

    [[8, 0, −4, −4], [0, −2, 0, 0], [−4, 0, 2, 2], [−4, 0, 2, 2]],

con rango 2 y signatura (1, 1). Se factoriza con b_E7 = (1, −1) y b_SU2 = b_SU9 = (1, 1). Por el
bifundamental (2, 9), que mezcla los dos E8, no hay un «número de instantones» separado por cada
E8: E7 se comporta como k = 10 y SU(2) y SU(9) como k = 14.

**En 4D N = 2 (sobre T²).** Vectoriales n_V = 216 + 3 = 219 (S, T, U), hipermultipletes
n_H = 460, más el multiplete gravitatorio. En el punto SU(3)² que usa la red de R170 aparecen 2 U(1)
y 2 hipermultipletes cargados más: 221 y 462. El dibujo de red da directamente 221 vectoriales sin
torcer y 36 hipermultipletes en θ^{±1}, igual que el dibujo de desplazamiento (prueba
`test_lattice_picture_matches_shift_picture`).

En 4D N = 2 no hay anomalías locales, porque el espectro no es quiral. La anomalía global de SU(2)
pide un número par de medios dobletes: hay 2·9·2 + 10·2 = 56, par. Un dato curioso: para E7 el
coeficiente β se anula, porque tres 56 compensan la adjunta (3 · 12 = 36 = 2 · 18). En N = 2 eso
significa que el acoplamiento de E7 no corre (β = 0 a todos los órdenes perturbativos).

**Comparación con la literatura.**

* CHL ℤ₆ (Chaudhuri, Hockney y Lykken, hep-th/9505054; Chaudhuri y Polchinski, hep-th/9506048) usa
  el mismo 6A a la izquierda, pero deja la derecha intacta y tiene N = 4. Aquí la derecha gira y
  queda N = 2.
* FHSV (Ferrara, Harvey, Strominger y Vafa, hep-th/9505162) es N = 2 con n_V = 11, n_H = 12. No se
  parece a nuestro modelo.
* Los modelos heteróticos T⁴/Z_N con desplazamiento están estudiados sistemáticamente en Honecker
  y Trapletti (hep-th/0612030). Este modelo no está en su tabla 12, pero **sí está publicado**:
  Nazaroglu (arXiv:1309.6404, ecs. (84)–(85)) da el mismo espectro, y Stieberger (hep-th/9807124,
  tabla 8) el grupo y los instantones (14, 10). Ver [novelty-check.md](novelty-check.md) (R272).

## 5. R173: m₁ = 2 depende de la presentación

En el dibujo de red, θ tiene a la izquierda la forma 6A y m₁ = traza sobre los 24 bosones = 2. En
el dibujo de desplazamiento, la **misma** teoría tiene θ trivial sobre los 16 bosones de Cartan.
La forma izquierda es entonces 1^{20}·Φ₆², con traza 22. Las magnitudes físicas coinciden:

* el vacío torcido es −1/6 en los dos (−31/36 + 25/36 = −1/6), así que **P1 sí es invariante**;
* la traza de θ sobre **todo** el espacio de peso 1 izquierdo (osciladores y raíces) vale 26 en
  los dos dibujos. En el de red: 2 + 0 + 24 raíces fijas de E8_a. En el de desplazamiento:
  2 + 16 + 2 + 2 + (128 − 112) + (72 − 84) = 26.

**Consecuencia.** Cuando la teoría madre tiene raíces (bosones gauge), «número de ciclos de
longitud 1 = número de bosones transversos» (A2) no es una propiedad de la teoría: depende de cómo
se escriban los bosones libres. Solo tiene sentido dentro de la clase de permutaciones (hipótesis
H4 de R134), o en redes sin raíces como las de Leech o CHL. El teorema R134 no se ve afectado, porque
ya suponía H4. Pero este modelo explícito muestra que H4 es una elección de presentación. Estado:
**comprobado por código**.

## 6. R174: ¿hay un mecanismo para A2″?

**La pregunta.** ¿Por qué contar solo los estados fundamentales torcidos de la pieza K3, y no los
de toda la teoría de c = 9?

**Lo que sí hay (argumento físico + literatura).**

* El índice de Witten de c = 9 es 0 porque θ no toca los dos modos cero fermiónicos derechos de E,
  ψ₀ y ψ̄₀ (R151).
* En 4D N = 2, la parte E (el toro de c = 3) lleva la corriente U(1) de la supersimetría
  espaciotemporal extendida. El índice natural de una teoría N = 2 no es el de Witten, sino el
  índice «nuevo» Tr(−1)^F F de Cecotti, Fendley, Intriligator y Vafa (hep-th/9204102). Es el que
  calcula las correcciones umbral y las sumas sobre estados BPS en la heterótica N = 2 (Harvey y
  Moore, hep-th/9510182).
* Al insertar F se absorben los dos modos cero de E. Sus dos estados de Ramond tienen F = ±1/2 y
  (−1)^F opuesto, así que Tr(−1)^F F = 1/2 + 1/2 = 1 en lugar de 0. Queda el índice torcido de la
  pieza K3, es decir, 2.

Por tanto **A2″ = A2′ leída con el índice de CFIV**. No es arbitraria: es el índice que N = 2
pide.

**Lo que no hay.** Nada iguala ese número a D − 2:

1. en el modelo explícito, el sector θ tiene 18 estados fundamentales, no 2;
2. la pieza K3 es la teoría interna de una compactificación a **6D**, donde D − 2 = 4, no 2; el 2
   solo coincide con D − 2 tras compactificar E;
3. por R173, el propio m₁ = 2 depende de la presentación.

**Enunciado mínimo honesto.** A2″ es una elección de índice, la natural para N = 2, y no una
consecuencia de la teoría. Estado: **argumento físico**. No encontramos un mecanismo.

## 7. Qué cambia y qué sigue

* **Cerrado:** la invariancia modular completa del candidato de R152 (R170).
* **Reinterpretado:** el candidato es heterótica E8 × E8 en (T⁴/Z₆) × T² con desplazamiento: una
  compactificación en K3 × T² conocida en su clase, con N = 2 y un espectro vectorial grande
  (R171, R172).
* **Debilitado:** A2 («m₁ = D − 2») depende de la presentación fuera de la clase de permutaciones
  (R173). A2″ tiene una lectura natural (índice de CFIV), pero no un mecanismo (R174).

**Siguiente paso.** (i) Buscar una realización de 6A con derecha (1/6, −1/6, 0) cuyo padre **no
tenga raíces** en la parte izquierda que gira (por ejemplo, partiendo de una red de Niemeier sin
raíces o de Leech, como en el CHL de verdad). Solo ahí m₁ es un invariante y A2 puede tener
contenido. (ii) Comprobar si E7 × SU(2) × SU(9) está en las tablas Z₆ de Honecker y Trapletti.

## Referencias (IDs de arXiv comprobados el 15 de diciembre de 2026)

* K. Narain, M. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B288 (1987) 551 (anterior a
  arXiv; no releído).
* S. Cecotti, P. Fendley, K. Intriligator, C. Vafa, *A new supersymmetric index*, arXiv:hep-th/9204102.
* J. Harvey, G. Moore, *Algebras, BPS states, and strings*, arXiv:hep-th/9510182.
* S. Ferrara, J. Harvey, A. Strominger, C. Vafa, *Second-quantized mirror symmetry*,
  arXiv:hep-th/9505162.
* G. Honecker, M. Trapletti, *Merging heterotic orbifolds and K3 compactifications with line
  bundles*, arXiv:hep-th/0612030.
* S. Chaudhuri, G. Hockney, J. Lykken, arXiv:hep-th/9505054; S. Chaudhuri, J. Polchinski,
  arXiv:hep-th/9506048 (comprobados en R153).
* V. Kac, *Infinite dimensional Lie algebras*, cap. 8 (automorfismos de orden finito; libro).
