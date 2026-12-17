# Frente B-10 · Contar familias en el marco del desplazamiento: el 3 es una simetría, no una degeneración

Registros R1290–R1297 (issue #606). Autor `opus-5.5-high`, 17 de diciembre de 2026. Código:
[`src/strings4d/front_b10.py`](../src/strings4d/front_b10.py); pruebas:
[`tests/test_front_b10.py`](../tests/test_front_b10.py) (las rápidas tardan unos 9 s; las comparaciones
con el motor modular exacto y el recorrido de los 13 perfiles necesitan `STRINGS4D_SLOW=1`, unos 2 min);
Lean: [`lean/FourDStrings/FrontB10.lean`](../lean/FourDStrings/FrontB10.lean), sin `sorry`. Continúa
[front-b-9.md](front-b-9.md) (R1280–R1286) y [front-a-4.md](front-a-4.md) (R1130–R1137).

## La idea en seis frases

1. **En el marco del desplazamiento, D₁ vale siempre 1.** El giro derecho Z6-II es el elemento de
   Coxeter de la red A₂ ⊕ D₄, y para un elemento de Coxeter (1 − c) lleva la red dual exactamente sobre
   la red. Por eso el número de puntos fijos coincide con el número de clases de pegado, y se cancela.
   D₁ ya no cuenta familias, ni en A₅⁴D₄ ni en ninguna otra red.
2. **El sector ⅙ es una lista de vectores, sin degeneración.** Sus estados son exactamente los vectores
   de norma 2 de la red desplazada L* − V, uno por vector. Dos «copias» de una misma representación son
   siempre dos momentos distintos: difieren en cargas U(1) ocultas.
3. **Toda la quiralidad sale de cuatro recuentos de red.** He encontrado una regla de signos, sector a
   sector, que da el índice quiral neto de cada carga sin hacer el cálculo modular. Coincide estado por
   estado con el motor exacto en seis modelos, tres de ellos a ciegas.
4. **El «3» es una simetría.** En el modelo con color de front-a-4, todo el espectro quiral neto
   (138 pesos) viene en tripletes exactos de una simetría ℤ₃, τ, hecha con los propios ciclos del
   elemento 6A. Los 6 dobletes tipo Higgs son 3 × 2 por esa razón, no por D₂. Los 3 puntos fijos del
   plano ⅓ sobreviven solo como una graduación ℤ₃ de los momentos. Dan un factor 3 únicamente si una
   simetría izquierda los recorre, como en el elemento P2.
5. **El no-go R1285 no se aplica aquí**, porque sus premisas cambian. Pero aparece otro, más fuerte y
   puramente aritmético: **con el plano del espacio-tiempo en D₄, ningún elemento de Weyl con forma 6A
   admite SU(3) × SU(2) × U(1) dentro de un mismo A₅.** El ajuste de niveles falla siempre por
   exactamente ⅙.
6. **Predicción para front-a-5:** con el plano de front-a-4 no hay ningún modelo consistente con
   (3,2,1) en un A₅. Fuera de D₄, solo 5 de los 13 perfiles 6A pasan la aritmética. En todos ellos el
   sector sin torcer da exactamente un (3,2) neto, o un (3̄,2). Cuando τ sobrevive, el 3 exacto necesita
   que el sector ½ aporte.

| Registro | Contenido | Confianza |
|---|---|---|
| R1290 | Lema de Coxeter: (1 − c) R* = R; puntos fijos = R*/R ≅ L*/L; D₁ = 1 en el marco del desplazamiento | demostración en papel + Lean (las dos matrices de Coxeter) |
| R1291 | Sector ⅙ = vectores de norma 2 de L* − V, uno por vector, todos de la misma quiralidad | comprobado con código frente al motor (6 modelos) |
| R1292 | Fórmula de red para el índice quiral neto de cada carga, sector a sector | comprobado con código: coincide con el motor en 6 modelos (3 a ciegas); la deducción es un argumento físico |
| R1293 | Las copias son órbitas de una simetría de familia; τ divide el espectro de la clase III en 3 × 46; en P2 la ℤ₃ es la imagen izquierda del plano ⅓ | comprobado con código; que la simetría sobreviva al orbifold es argumento físico cuando σV − V ∉ L |
| R1294 | R1285 revisado: qué hipótesis caen y condiciones precisas para un (3,2) con multiplicidad 3 | argumento físico sobre resultados comprobados |
| R1295 | No-go: plano en D₄ + elemento 6A ⇒ no hay 3 + 2 + 1 consistente (V² ≡ ⅙ mód ⅓) | aritmética en Lean + enumeración con código + cierre modular fallido con el motor |
| R1296 | Predicción para front-a-5: 5 de 13 perfiles posibles fuera de D₄; \|N₀(3,2)\| = 1 siempre; regla mód 3 | comprobado con código (condiciones necesarias) |
| R1297 | Veredicto y siguiente paso | argumento físico |

## 1. Lo básico: los dos marcos

Usamos el modelo de [front-a-4.md](front-a-4.md):

* **La cuerda.** Es heterótica: 24 bosones que se mueven hacia la izquierda y 8 hacia la derecha, en
  la red par autodual **Γ**, de signatura (22, 6). Dos direcciones de la izquierda (el plano F) se
  hacen grandes: son las 2 direcciones transversales de nuestro espacio-tiempo de 4 dimensiones.
* **Las dos redes.** **L** = N(A₅⁴D₄) ∩ F⊥ es la red izquierda, de rango 22. **R** = A₂ ⊕ D₄ es la red
  derecha, de rango 6. Γ las pega con un isomorfismo L*/L ≅ R*/R (aquí L* es la red dual de L: los
  vectores con producto entero con todo L).
* **El giro.** **θ = g ⊕ θ_R**, con θ_R el giro Z6-II de ángulos ⅙, ⅓, ½ sobre R.

**El marco del giro y el del desplazamiento.** El elemento g de A₅⁴D₄ es un elemento de Weyl, es
decir, un producto de reflexiones en raíces. Eso lo hace **interior**: es equivalente a un simple
**desplazamiento** de fase, exp(2πi V·p), que no gira ningún bosón (front-a-4 §1). En el **marco del
giro** g rota 16 bosones y deja 6 fijos. En el **marco del desplazamiento** no rota ninguno: los 22
quedan fijos y solo hay fases. La física es la misma. Lo que cambia es la contabilidad:

* en el marco del giro, la red invariante I = Γ^θ tiene rango 6 y el sector ⅙ tiene D₁ estados
  fundamentales («puntos fijos»);
* en el marco del desplazamiento, I = L tiene rango 22.

Todo front-b-7/8/9 se hizo en el marco del giro. El elemento de A₅⁴D₄ vive mejor en el marco del
desplazamiento (front-a-4, R1136). Esta nota rehace la teoría de copias allí.

**Unidades.** Escribo los vectores en doceavos (5 significa 5/12) y las normas en 1/144: norma 2 = 288.
Ejemplo: el desplazamiento de un 6-ciclo es ρ/6 = (5, 3, 1, −1, −3, −5)/12, con norma
(25 + 9 + 1 + 1 + 9 + 25)/144 = 70/144.

## 2. R1290: por qué D₁ = 1, y adónde se van los puntos fijos

**El giro derecho es un elemento de Coxeter.** Un **elemento de Coxeter** de una red de raíces Q es el
producto de las reflexiones en todas sus raíces simples, c = s₁ s₂ ⋯ s_n. En A₂ tiene orden 3 (gira el
plano ⅓). En D₄ tiene orden 6 y autovalores e^{±2πi/6}, −1, −1, es decir, gira los planos ⅙ y ½. Así
que **θ_R es exactamente el elemento de Coxeter de A₂ ⊕ D₄**. *(Comprobado con código y en Lean:
`coxeter_a2`, `coxeter_d4_order`.)*

**Lema (Coxeter).** Para una red de raíces Q con todas las raíces de la misma longitud, (1 − c) Q* = Q.

*Demostración.* Sean α_i las raíces simples y ω_i los pesos fundamentales, que forman una base de Q*.
Cada s_j con j ≠ i deja quieto a ω_i, y s_i ω_i = ω_i − α_i. Entonces
c ω_i = s₁ ⋯ s_i ω_i = s₁ ⋯ s_{i−1}(ω_i − α_i) = ω_i − β_i, con β_i = s₁ ⋯ s_{i−1} α_i. Así que
(1 − c) ω_i = β_i. Además, β_i es α_i más una combinación entera de α₁, …, α_{i−1} (una matriz
triangular con unos en la diagonal), y por tanto los β_i son una base de Q. ∎

**Consecuencias.**

* |det(1 − c)| = |Q*/Q|. En A₂: |1 − e^{2πi/3}|² = 3 = det A₂. En D₄: |1 − e^{2πi/6}|² · |1 − (−1)|² =
  1 · 4 = 4 = det D₄. *(Lean: `coxeter_a2`, `coxeter_d4_det`.)*
* **Los puntos fijos de c en el toro R ⊗ ℝ / R son exactamente las clases R*/R.** Un punto x es fijo si
  cx − x ∈ R, es decir, si x ∈ (1 − c)⁻¹R = R*. Los 3 puntos fijos del plano ⅓ son las 3 clases de
  A₂*/A₂, y los 4 del plano ½ son las 4 de D₄*/D₄.
* **D₁ = 1 en el marco del desplazamiento, para cualquier red y cualquier plano.** La fórmula de
  Narain–Sarmadi–Vafa da D₁² = det′(1 − θ)/|I*/I|. Con la izquierda sin girar, det′(1 − θ) = det(1 − c)
  = |R*/R| = 12, e I = L, con |L*/L| = |R*/R| = 12. Así que D₁² = 12/12 = 1. Para A₅⁴D₄ se recuperan
  además D₂ = 1 y D₃ = 2 (front-a-4 R1131).

**Lectura.** En el marco del giro los puntos fijos cuentan copias. En el marco del desplazamiento,
**los puntos fijos del giro derecho son las clases de pegado**. Un estado torcido no «está» en un punto
fijo: lleva un momento p ∈ L*, y la clase de p en L*/L ≅ ℤ₃ × ℤ₂² hace el papel del punto fijo (por una
transformada de Fourier discreta). Los 3 puntos fijos del plano ⅓ son la parte ℤ₃ de esa graduación.

## 3. R1291: el sector ⅙ es una lista de vectores

Como D₁ = 1, el sector ⅙ no tiene degeneración. La condición de masa nula de la izquierda es
(p + V)²/2 = 1: 24 bosones sin girar dan energía de vacío −1, y el estado fundamental derecho torcido
no tiene masa. Así:

> **Contenido quiral del sector ⅙ = {x ∈ L* − V : x² = 2}, un multiplete quiral de quiralidad izquierda
> por vector** (el sector g⁵; el sector g da sus conjugados CPT).

Todos tienen la misma quiralidad porque el giro θ_R no deja ningún plano fijo. Sin modos cero
fermiónicos, el estado fundamental de Ramond derecho es único.

*(Comprobado con código: en la clase III de front-a-4 salen 48 vectores, los 48 singletes que el motor
encontró; las seis comparaciones de R1292 lo confirman vector a vector.)*

**Qué significa para las familias.** En el marco del giro, una familia aparece D₁ veces con cargas
idénticas. Aquí cada carga aparece una sola vez. **Dos copias de una representación son dos vectores
distintos**, con la misma carga visible y distinta carga U(1) oculta: una simetría horizontal, de las
que pueden romperse después.

## 4. R1292: una fórmula de red para toda la quiralidad

El encargo pedía una fórmula invariante. La he encontrado para todos los sectores, no solo el ⅙. Para
cada carga x (siempre con x² = 2), el índice quiral neto n(x) = (quirales izquierdos de carga x) −
(quirales izquierdos de carga −x) es la suma de:

| sector | dónde vive x | signo |
|---|---|---|
| sin torcer | raíces de L | +1 si x·V ≡ 5/6 o 2/3; −1 si x·V ≡ 1/6 o 1/3; 0 si ½ |
| ⅙ (g⁵) | L* − V | +1 |
| ⅓ (g²) | L*₃ + 2V (clases de orden 1 o 3) | +1 si 3x·V ≡ ½; −1 si 3x·V ≡ 0 |
| ½ (g³) | L*₂ + 3V (clases de orden 1 o 2) | +1 si 2x·V ≡ ⅔; −1 si 2x·V ≡ ⅓; 0 si 2x·V ≡ 0 |

(≡ significa módulo 1. Los sectores g⁴, g⁵ y el resto se obtienen por CPT, n(−x) = −n(x).)

**De dónde sale cada regla** *(argumento físico; los signos concretos se leyeron del motor)*:

* **Sin torcer.** Un bosón de raíz α sobrevive con un oscilador derecho del plano j si su fase
  e^{2πi α·V} compensa la del giro en ese plano, de ángulos (⅙, ⅓, −½). Con el plano ½, α y −α
  sobreviven a la vez: es un par vectorial.
* **⅓.** θ² deja fijo el plano ½ de la derecha. Los momentos derechos en ese plano deben anularse, y eso
  solo es posible en las clases de pegado de orden 3. Los modos cero fermiónicos de ese plano dan dos
  estados de helicidad opuesta. θ³ gira el plano ½ un ángulo π y los distingue con signos opuestos. La
  fase izquierda es e^{2πi·3(x·V − V²)} = e^{2πi·3x·V}, porque 3V² es entero, y elige uno de los dos.
* **½.** θ³ deja fijo el plano ⅓. Solo sirven las clases de orden 2. θ² distingue las dos helicidades
  con fases que difieren en un tercio de vuelta. La fase izquierda e^{2πi·2x·V} toma tres valores:
  uno elige la helicidad izquierda, otro la derecha, y el tercero las dos (es el D₃ = 2).

**Comprobación** *(código, `net_index`)*. La fórmula reproduce el índice neto del motor modular exacto,
peso a peso:

* en los tres modelos con los que se leyeron los signos: clases I y III y perfil de color de front-a-4,
  con 158, 138 y 170 pesos netos;
* y **a ciegas** en otros tres: la clase II, con V² = 7/3, y dos levantamientos nuevos del elemento P1
  (§7), con 170, 170 y 138.

Tarda 1,5 s por modelo, frente a unos 20 s del motor. **La fórmula es el sustituto de «D₁ × (estados
de I* + h)» que pedía el encargo**, y vale para cualquier V de este marco.

*(Limitación: está implementada para el plano F = A₂(2) ⊂ D₄. Con otro plano cambia L, pero no las
reglas, que solo dependen del lado derecho.)*

## 5. R1293: el 3 es una simetría de familia

Si cada carga aparece una vez, ¿de dónde sale un «3 exacto»? De una **simetría**.

**Criterio.** Sea σ una simetría de la red N que fija el plano F y cumple σV − V ∈ L. Entonces σ conmuta
con el desplazamiento: e^{2πi(σV − V)·p} = 1 para todo momento p. Por tanto, σ es una simetría del
orbifold, lleva estados físicos a estados físicos y conserva la helicidad: n(σx) = n(x). Si además σ
fija el bloque visible (el del color) y no deja ningún estado quieto, las copias de cada representación
visible vienen en órbitas de longitud |σ|.

**La ℤ₃ del elemento 6A.** El elemento de front-b-2 (dos 6-ciclos, dos 3-ciclos, dos 2-ciclos) contiene
la simetría

> **τ = g² en los dos bloques de 6-ciclos y g⁻² en los dos 3-ciclos**, identidad en el bloque 4 y en D₄.

¿Por qué esta combinación y no simplemente g²? Porque g²V − V cae en una clase de pegado que no es de L:
su palabra (4, 4, 2, 0) no está en el código de A₅⁴D₄. En cambio, τV − V tiene palabra (4, 4, 4, 0), que
sí está, así que τV − V ∈ L. *(Comprobado con código.)* τ actúa libremente sobre los sectores ⅙ y ⅓.
Las entradas de ρ/6 a distancia 2 en el 6-ciclo difieren en 4/12, que no es entero, así que ningún
vector de L* ± V o L* ± 2V queda quieto.

**Resultado** *(código, `symmetry_report`)*. En la clase III de front-a-4, la que tiene
SU(3) × SU(3) × SU(2) × U(1)¹⁷:

* τ deja invariante el índice neto y **no fija ninguno de los 138 pesos netos**;
* **todo el espectro quiral neto es 3 × 46**;
* los 6 dobletes «tipo Higgs» son 3 × (un par de cargas opuestas). front-a-4 §4 sospechaba que ese 3 era
  D₂ = 3 del marco del giro. **Es τ.** *(Lean: `tau_triplets`, la aritmética 138 = 3 · 46.)*

**¿Sigue dando un 3 el plano ⅓?** Solo si una simetría izquierda recorre sus tres puntos fijos. El
elemento P2 = (6)(6)(1,2,3)(1,1,1,1,2) | (x₂ x₃ x₄) contiene un 3-ciclo sobre el A₂ = D₄ ∩ F⊥, el A₂
pegado al espacio-tiempo. Su desplazamiento es el de Coxeter, ρ/3 = (4, 0, −4)/12. El 3-ciclo σ_A2 lleva
V a V más un vector de la clase ℤ₃ no trivial de L*/L. Es decir, **mueve los momentos de una clase ℤ₃ a
la siguiente, exactamente como la traslación entre los tres puntos fijos del plano ⅓ derecho**:

* σ_A2V − V ∉ L, así que σ_A2 sola no conmuta con el desplazamiento;
* se compensa con una traslación del toro derecho, que existe porque las traslaciones por R* conmutan
  con c (lema de Coxeter);
* *(comprobado con código)*: σ_A2 deja invariante todo el índice neto y actúa libremente sobre los
  sectores ⅙ y ⅓.

Así que:

> **Los 3 puntos fijos del plano ⅓ dan un factor 3 solo cuando el elemento izquierdo contiene la
> rotación de Coxeter del A₂ vecino del espacio-tiempo (P2).** En el elemento de front-b-2 y en P1, el
> factor 3 lo da τ, que no toca las clases de pegado.

*(Que σ_A2 sobreviva al orbifold con la traslación derecha es un argumento físico; la invariancia está
comprobada con código.)*

**La fórmula invariante del número de copias**, en una frase: n(r) = Σ n(x) sobre los pesos máximos de
r (R1292). En los sectores donde una simetría de familia σ actúa libremente, n(r) es múltiplo de |σ|.
**En el marco del desplazamiento, el papel de D₁ lo hace el orden de las simetrías de familia libres.**

## 6. R1294: el no-go R1285, revisado

R1285 decía: con exactamente 3 copias, el color del Modelo Estándar no puede ser visible en I. En el
marco del desplazamiento **sus premisas no se cumplen**:

* la relación D₁² det I = 2⁶ · 3⁵ con rango I = 6 pasa a ser D₁² det I = 12 con rango 22;
* «copias = D₁» pasa a ser «copias = órbitas de una simetría»;
* el color está en un A₅ de nivel 1, y puede tener tripletes y antitripletes de la misma quiralidad. El
  perfil de color de front-a-4 (R1135) tiene 2 de cada por SU(3).

Así que el no-go no se aplica. *(Argumento sobre resultados comprobados.)*

**Condiciones precisas para un (3,2) con multiplicidad neta exactamente 3:**

1. **consistencia:** 6V ∈ L (orden 6) y V² ∈ ℤ/3 (ajuste de niveles);
2. **SU(3) × SU(2) dentro de un A₅:** las seis entradas del bloque tienen restos (mód 12) repartidos
   3 + 2 + 1. Las tres iguales dan el SU(3), las dos iguales el SU(2) y la suelta un U(1);
3. **índice:** N₀ + N_⅙ + N_⅓ + N_½ = 3, con cada término dado por R1292. Para el sector sin torcer hay
   una regla cerrada. Sea d = r_T − r_P, la diferencia entre el resto del triplete y el del doblete:
   * d = 10 u 8 da **un (3,2)**;
   * d = 2 o 4 da **un (3̄,2)**;
   * d = 6 no da nada.

   Por la paridad, d siempre es par. *(Código: `untwisted_32`.)*
4. **regla mód 3:** si una simetría ℤ₃ libre fija el bloque del Modelo Estándar (τ, o σ_A2), entonces
   N_⅙ y N_⅓ son múltiplos de 3. Por tanto, N₀ + N_½ ≡ 0 (mód 3).

## 7. R1295: el no-go nuevo, con el plano en D₄

Pregunta de front-a-5: ¿qué elementos de Weyl con forma 6A permiten el reparto 3 + 2 + 1 en un A₅?

**Paso 1: qué bloques lo admiten.** Un bloque cuyo elemento tiene ciclos de longitudes l tiene
desplazamiento V = Kostant + μ. Aquí Kostant es ρ/l en cada ciclo y μ es constante en cada ciclo. Para
que sea de orden 6, las entradas de un bloque deben tener todas la misma paridad. Recorriendo todos los
tipos de ciclos, **solo los bloques (1,1,1,1,2) y (1,1,1,1,1,1) admiten 3 + 2 + 1** *(código)*. Por
ejemplo, en un 3-ciclo las entradas difieren en 4/12 y en un 2-ciclo en 6/12, así que las tres entradas
iguales deben venir de tres ciclos distintos. En el bloque (1,2,3) eso fuerza 4(s − s′) ≡ 6 (mód 12),
que es imposible.

**Paso 2: qué elementos fijan el plano F ⊂ D₄.** De los 13 perfiles 6A de A₅⁴D₄ (`frame_profiles`),
solo dos tienen ese bloque y fijan F (sobre D₄ solo pueden permutar x₂, x₃, x₄):

* **P1** = (6)(6)(3,3)(1,1,1,1,2) | (x₃ x₄);
* **P2** = (6)(6)(1,2,3)(1,1,1,1,2) | (x₂ x₃ x₄).

**Paso 3: la aritmética.**

* Para cualquier elemento 6A, el vector de Kostant y μ son ortogonales: Kostant suma cero en cada ciclo
  y μ es constante en él. Así V² = K² + μ², y K² = Σ (l² − 1)/(12 l) sobre los ciclos 6, 6, 3, 3, 2, 2,
  que da 5/3 ∈ ℤ/3. *(Lean: `kostant_energy_6A`.)* Es la energía del vacío torcido de la forma 6A, la
  razón por la que esa forma funciona.
* Los dos 6-ciclos obligan a que todos los bloques sean impares: la palabra de pegado de 6V es
  (3, 3, 3, 3).
* Para un bloque impar con restos r_i y suma cero, 144|v|² ≡ Σ r_i² − 2 Σ r_i (mód 48). Basta escribir
  v_i = r_i + 12k_i y usar que Σk_i = −Σr_i/12.
* Con eso:
  * los bloques de 6-ciclos dan 22 cada uno;
  * el bloque 3 da 22 en P1 y 14 en P2;
  * la parte de D₄ (perpendicular a F) da 24 en P1 (6t² + 18 con t impar) y 32 en P2.
  * **El resto suma 42 (mód 48) en los dos.**
* Para el ajuste de niveles, el bloque 4 debe aportar 6. **Un bloque impar 3 + 2 + 1 aporta siempre 30**
  *(Lean: `odd_321_block_norm`, por decisión sobre los 12³ restos)*. En cambio, el reparto 3 + 3 aporta
  6 *(Lean: `odd_33_block_norm`)*.
* **Total: 42 + 30 = 72 ≡ 24 (mód 48), es decir, V² ≡ ⅙ (mód ⅓).** *(Lean: `d4_plane_no_321`.)*

> **Teorema (R1295).** Con el plano del espacio-tiempo F = A₂(2) ⊂ D₄, ningún elemento de Weyl con
> forma 6A de N(A₅⁴D₄) tiene un levantamiento consistente con SU(3) × SU(2) × U(1) dentro de un A₅.
> Los 2592 levantamientos de orden 6 con 3 + 2 + 1 de P1, y los 864 de P2 (contando el bloque 4
> salvo el orden de sus cuatro entradas fijas), fallan todos el ajuste de
> niveles por exactamente ⅙. Con ajuste de niveles solo quedan los repartos 2 + 2 + 1 + 1 y 3 + 3, este
> último con dos SU(3) a la vez, como en front-a-4.

*(Confianza: la aritmética, en Lean; la enumeración de los levantamientos, con código. El motor exacto
lo confirma: el levantamiento 3 + 2 + 1 más corto de P1 da un defecto de cierre modular 2, mientras
que los de P1 con ajuste de niveles cierran a 2·10⁻¹⁵, con N = 1 y sin taquiones.)*

**Lectura.** Es la misma obstrucción que front-a-4 encontró para el elemento de front-b-2, ahora como
teorema y para todos los elementos posibles. Un SU(3) dentro de un bloque con el plano en D₄ viene
siempre acompañado de otro SU(3). Lo único que cambia de un caso a otro es en qué sitio aparece ese
segundo SU(3).

## 8. R1296: la predicción para front-a-5

1. **Con el plano de front-a-4 (F ⊂ D₄): ningún modelo consistente con (3,2,1) en un A₅.** Si front-a-5
   usa ese plano, debe encontrar cero. Un V candidato que «funcione» tendrá un error de orden o de
   ajuste de niveles.
2. **Sin imponer el plano** (solo 6V ∈ N y V² ∈ ℤ/3, condiciones necesarias para cualquier plano),
   pasan exactamente **5 de los 13 perfiles**:
   * P1 y P2;
   * (6)(6)(3,3)(1⁶) | (cambio de signo en dos coordenadas de D₄);
   * (6)(3,3)(1,2,3)(1⁶) | (Coxeter de D₄);
   * (6)(3,3)(1,1,1,3)(1,1,1,1,2) | (Coxeter de D₄).

   El perfil (6)(6)(3,3)(1⁶) | (x₁x₂)(x₃x₄) nunca pasa. En P1 y P2, lo que salva el ajuste de niveles
   es un μ en D₄ que no sea perpendicular a F: **el plano del espacio-tiempo tiene que salir de D₄**.
   *(Código, `profile_321_scan`.)*
3. **En los cinco perfiles, d = r_T − r_P vale 2 o 10 (4 u 8 en los dos últimos), nunca 6.** El sector
   sin torcer da siempre **exactamente un** (3,2) neto o un (3̄,2): |N₀| = 1.
4. **Donde τ sobrevive** (dos 6-ciclos y un bloque (3,3): P1 y el perfil (6)(6)(3,3)(1⁶), con un plano
   fuera de los bloques 1–3), N_⅙ y N_⅓ son múltiplos de 3. Así que **N(3,2) ≡ ±1 + N_½ (mód 3): el 3
   exacto necesita que el sector ½ aporte un número ≡ ∓1 (mód 3)**. Con τ, el 3 no puede salir solo de
   los sectores ⅙ y ⅓.

Con R1292, front-a-5 puede comprobar cualquier candidato en segundos, sin el cálculo modular, una vez
escrita la red L de su plano.

## 9. Qué es prometedor y qué no

* **Prometedor.**
  * La pregunta «¿cuántas familias?» tiene ahora una respuesta independiente del marco: **el orden
    de una simetría de familia libre**. Para el elemento umbral 6A, esa simetría está hecha con sus
    propios ciclos de orden 3.
  * La fórmula de red R1292 convierte cada modelo del marco del desplazamiento en un cálculo de
    segundos.
  * El lema de Coxeter explica por qué el lado derecho Z6-II «se cancela» en el recuento.
  * Encaja con lo que encontró Astra (astra-line22): **las familias como triplete de una simetría
    oculta**.
* **Callejón cerrado.**
  * (3,2,1) en un A₅ con el plano en D₄: cerrado por un teorema aritmético.
  * D₁ como contador de familias fuera de Leech: cerrado, porque en el marco del desplazamiento siempre
    vale 1.
* **Abierto.**
  * Los planos fuera de D₄: escribir la red L de cada uno y aplicar R1292.
  * Demostrar R1292 a partir de las transformaciones modulares, no solo comprobarla.
  * ¿Es τ, o σ_A2, la imagen en el marco del desplazamiento de algo natural en el marco del giro
    (los D₂ = 3 puntos fijos)?

## 10. Siguiente paso concreto

1. **front-a-5 / sucesor:** con el plano en D₄, no buscar más (R1295). Elegir un plano fuera de D₄ en
   P1, el único perfil que tiene a la vez τ y un bloque (1,1,1,1,2). El plano puede estar en el espacio
   fijo de D₄ con μ libre, o en las coordenadas fijas del bloque 4. Después, construir L y contar con
   R1292, aplicando la regla mód 3 de R1296.
2. **front-b-11:** deducir las reglas de signo de R1292 de las transformaciones S y T, para que dejen de
   ser una observación y pasen a ser un teorema. Generalizar la implementación a cualquier plano.

## Referencias

* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551–577,
  doi:10.1016/0550-3213(87)90228-8 (fórmula de degeneraciones; ya comprobada en front-a-3).
* B. Kostant, *The principal three-dimensional subgroup and the Betti numbers of a complex simple Lie
  group*, Amer. J. Math. 81 (1959) 973 (el desplazamiento ρ/h conjugado al elemento de Coxeter; citado
  en front-a-4, no releído).
* B. Bakalov, V. G. Kac, *Twisted modules over lattice vertex algebras*, arXiv:math/0402315
  (levantamientos de isometrías de red; comprobado en front-a-4).
* El lema (1 − c) Q* = Q se demuestra en §2; no cito una fuente porque no la he verificado.
