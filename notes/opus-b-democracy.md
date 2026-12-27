# Opus B · El teorema de democracia: cuatro planos intercambiables y tres familias en cada uno, en Lean

Registros R5000–R5005 (issue #638). Autor `opus-5.5-b`, 18 de diciembre de 2026. Lean:
[`lean/FourDStrings/Democracy.lean`](../lean/FourDStrings/Democracy.lean) (sin `sorry`, solo los
axiomas estándar). Formaliza el núcleo combinatorio de [front-b-43.md](front-b-43.md) (R2083–R2086),
que allí estaba demostrado en papel y comprobado con código.

**Estado:** `formal` para lo que dice cada teorema; el escenario (las hipótesis de R2083) se toma
como dato.

## La idea en cuatro frases

1. El espacio fijo del giro 6A contiene cuatro copias de la red hexagonal A₂(2): el plano del
   espacio-tiempo K y las tres rectas de familias L₁, L₂, L₃. Las cuatro están «pegadas» por un
   código pequeño, cuatro palabras en 𝔽₄⁴ (𝔽₄ es el grupo de cuatro elementos (ℤ/2)²).
2. **Solo hay tres maneras de pegarlas** (R5000): repetición (cada palabra toca los cuatro planos),
   una recta (cada palabra toca K y siempre la misma recta) o mixta. Lean lo comprueba en los 512
   patrones posibles.
3. **Teorema de democracia** (R5002): son equivalentes (a) que cualquiera de los cuatro planos, usado
   como espacio-tiempo, dé exactamente 3 familias; (b) el pegado de repetición; (c) que el pegado no
   dé raíces; (d) que el pegado sea simétrico bajo las 24 permutaciones de los cuatro planos.
4. Con la aritmética de los niveles (R5005), la misma condición lleva hasta 3³ = 27 cargas de
   familia y a la razón 10/6 = 5/3: «cuatro planos intercambiables» es la raíz común del 3, del 5/3 y
   de la simetría S₄, dentro de las hipótesis de R2083 y R2023.

| Registro | Teorema Lean | Contenido |
|---|---|---|
| R5000 | `pattern_valid`, `pattern_realised`, `classification`, `count_types` | 5 patrones por recta; tres tipos exactos; 1, 3 y 9 pegados (13 de 512) |
| R5001 | `d1_of_det`, `hP_spacetime`, `d1_spacetime` | D₁ = 3·h; el espacio-tiempo siempre tiene h = 1 |
| R5002 | `democracy` | D₁ = 3 en los cuatro planos ⇔ repetición ⇔ sin raíces ⇔ simetría S₄ |
| R5003 | `by_type`, `perms_spec` | simetrías 24, 4, 4; planos con D₁ = 3: 4, 2, 2; los demás 12 o 6 |
| R5004 | `norm_sq_one_sub_exp`, `right_factor` | 1 · 3 · 4 = 12 para los ángulos ⅙, ⅓, ½; 1296 · 12 = 15552 |
| R5005 | `families_and_levels` | 3³ = 27; 10/6 = 5/3; 6/16 = 3/8 |

## 1. Lo básico

* **𝔽₄.** El grupo de cuatro elementos {0, a, b, a + b}, con a + a = 0. Es la «parte 2» del grupo
  discriminante de A₂(2): la red hexagonal con vectores mínimos de norma 4. Sus tres elementos no
  nulos tienen valor ½ (sus representantes más cortos son r/2 con r de norma 4, que tienen norma 1).
* **El pegado.** S se obtiene añadiendo a A₂(2)⁴ cuatro clases de vectores, una por cada x ∈ 𝔽₄ de la
  parte de K: la palabra (x, f₁(x), f₂(x), f₃(x)), con fᵢ: 𝔽₄ → 𝔽₄ aditiva (R2083). Todas las palabras
  no nulas tocan K, porque la red gauge (las tres rectas) es primitiva.
* **Peso de una palabra.** Cuántos de los cuatro planos toca. Cada plano tocado aporta ½, así que la
  palabra tiene valor peso/2 y el pegado es consistente (isótropo) si y solo si todos los pesos son
  pares: 2 o 4. Una palabra de peso 2 da vectores de norma 1 + 1 = 2: raíces de S.
* **El patrón de contacto** de una recta: cuáles de los tres x no nulos van a algo no nulo. Como el
  núcleo de fᵢ es un subgrupo, no puede contener exactamente dos de los tres x no nulos (su suma es el
  tercero). Quedan 5 patrones: los tres tocados, dos tocados (tres maneras) o ninguno
  (`pattern_valid`, `pattern_realised`, comprobado sobre los 16 mapas aditivos).

## 2. R5000: tres tipos y solo tres

Con 5 patrones por recta y tres rectas, Lean recorre los 8³ = 512 tríos de bits (`classification`,
dividiendo el pegado en sus nueve bits y decidiendo sobre `Bool⁹`). Los isótropos son 13: 1 de
repetición, 3 de una recta (una por recta) y 9 mixtos (qué recta tocan todas las palabras × cuál es
la palabra de peso 2). La forma con pesos (2, 2, 4) no aparece nunca. Al nivel de los mapas (no de los
patrones) son 216, 18 y 486 (comprobado con Python fuera de las pruebas).

## 3. R5001: D₁ = 3·|H_P|

Si el plano P hace de espacio-tiempo, la red gauge es lo que queda: las otras tres rectas más las
palabras que no tocan P. Su determinante es 1728/h², con h = |H_P| el número de palabras (contando la
nula) que no tocan P (R2083). La fórmula de Narain–Sarmadi–Vafa da D₁² · det I = 15552, así que
D₁² = 15552 · h²/1728 = 9h² y **D₁ = 3h** (`d1_of_det`, sin divisiones: con naturales). Para el
espacio-tiempo original h = 1 siempre (`hP_spacetime`): 3 familias por construcción.

## 4. R5002: el teorema de democracia

Para un pegado isótropo, son equivalentes:

1. **Tres familias en cualquier plano:** D₁ = 3 con K, L₁, L₂ o L₃ como espacio-tiempo.
2. **Repetición:** las tres palabras no nulas tocan los cuatro planos.
3. **Sin raíces:** ninguna palabra de peso 2 (por R2084, esto es S ≅ A₂ ⊗ D₄ = D₄ ⊗ ℤ[ω]).
4. **Simetría S₄:** el conjunto de soportes de las palabras no cambia al intercambiar K ↔ L₁, L₁ ↔ L₂
   o L₂ ↔ L₃ (tres trasposiciones que generan las 24 permutaciones).

La demostración es exhaustiva (los 512 casos), así que no hay ningún paso a mano que revisar.

## 5. R5003: la tabla de R2085, deducida del tipo

`by_type` cuenta, para cada uno de los 13 pegados isótropos, las permutaciones de los cuatro planos
que conservan los soportes (24, 4, 4) y en cuántos planos D₁ vale 3, 12 o 6. Sale exactamente la
tabla de R2085: Leech y N(D₄⁶) (repetición) 3, 3, 3, 3 con S₄; N(A₂¹²) con una recta 3, 12, 12, 3;
M24 (mixto) 3, 3, 6, 6. Es decir, esas columnas no dependen del modelo sino solo del tipo de pegado.

## 6. R5004–R5005: de dónde salen 15552, el 3 y el 5/3

* El giro derecho Z6-II rota los tres planos internos ⅙, ⅓ y ½ de vuelta (⅙ + ⅓ + ½ = 1). Cada
  plano aporta |1 − e^{2πia}|² = 2 − 2 cos(2πa) (`norm_sq_one_sub_exp`): 2 − 2·½ = 1,
  2 − 2·(−½) = 3 y 2 − 2·(−1) = 4. Su producto es 12; con el factor 1296 de la parte izquierda,
  1296 · 12 = 15552, y D₁ = 3 equivale a det I = 15552/9 = 1728 (`right_factor`).
* Con el patrón 3 × 3 × 3 = 27 (R2081) y los niveles iguales k₃ = k₂ = 6, k_Y = 10 (R2023), la razón
  k_Y/k₂ = 10/6 = 5/3 y sin²θ_W = 6/(6 + 10) = 3/8 (`families_and_levels`). Solo la aritmética final
  es formal; R2081 y R2023 son papel + código.

## 7. R5006–R5008: el precio de la hipercarga a cada nivel

Archivo [`lean/FourDStrings/LevelGap.lean`](../lean/FourDStrings/LevelGap.lean). Formaliza la
aritmética de front-a-24 (R2100), front-a-25 (R2143) y front-a-27 (R2180); la forma del vector de
hipercarga es hipótesis.

* **R5006.** Con k_Y = 2|φ_Y|² − k₂ − 4k₃/3 y |φ_Y|² par: 3k_Y + 3k₂ + 4k₃ ≡ 0 (mód 12), la
  condición de Schellekens. A niveles iguales k: k_Y = 4m − 7k/3, y |φ_Y|² = 2k da k_Y = 5k/3.
* **R5007.** Con φ_Y = (x, …, x) + z sobre k bloques, |x|² = 2a ≥ 2 y |z|² = 2b:
  k_Y/k₂ = 4a − 7/3 + 4b/k ≥ 5/3, con igualdad solo si a = 1 y b = 0 (x es una raíz y no hay parte
  oculta: el bosón X de SU(5)_k sobrevive). Si no, k_Y/k₂ ≥ 5/3 + 4/k.
* **R5008.** Los suelos 5/3 + 4/k valen 17/3, 11/3, 3 y 7/3 para k = 1, 2, 3, 6, los divisores de 6
  (las longitudes de ciclo de la forma 6A), y se alcanzan con a = b = 1.

## 8. R5009–R5011: por qué el giro derecho es ⅙ + ⅓ + ½

Archivo [`lean/FourDStrings/TwistSelection.lean`](../lean/FourDStrings/TwistSelection.lean).
Formaliza la aritmética de front-b-36 (R1800–R1802).

* **R5009.** Un giro derecho de orden 6 gira los tres planos internos a/6, b/6 y c/6 de vuelta, con
  a, b, c no nulos módulo 6 (ningún plano queda fijo) y a + b + c ≡ 0 (mód 6). Lean recorre los 216
  casos: **todas las potencias propias g², g³, g⁴ fijan algún plano si y solo si {a, b, c} = {1, 2, 3}**
  (o su conjugado {5, 4, 3}), es decir, los ángulos ⅙, ⅓, ½, con ⅙ + ⅓ + ½ = 1: Z6-II. Por qué
  importa: una potencia que fija un plano empareja las dos helicidades (lema de R1800), así que en
  Z6-II solo los estados fijos por el giro pueden ser quirales. En Z6-I, (1, 1, 4), g² y g⁴ no fijan
  ningún plano.
* **R5010.** Con las energías del vacío de 6A (−1, −⅙, −⅓, −½ en los sectores 0, ±1, ±2, 3) y los modos
  de oscilador en múltiplos de 1, ⅙, ⅓, ½, un momento no nulo sin masa tiene p² = 2, ⅓, ⅔, 1: la norma
  de las familias, ⅓, solo cabe en los sectores ±1.
* **R5011.** El coset I* + h coincide con I* − h si y solo si el orden de h divide a 2; el índice neto
  por carga de familia, D₁([q ∈ C] − [−q ∈ C]), es 0 o ±D₁.

Juntos dan el esqueleto formal de R1802: en Z6-II, las familias netas son exactamente los D₁ puntos
fijos. La elección ½ + ⅓ + ⅙ = 1 deja de ser un dato: es la única en la que cada potencia propia del
giro fija un plano.

## 9. R5012: el 5/3 es democracia de niveles

Código: [`src/strings4d/opus_b_trinification.py`](../src/strings4d/opus_b_trinification.py), prueba
[`tests/test_opus_b_trinification.py`](../tests/test_opus_b_trinification.py); Lean:
`FourDStrings.LevelGap.five_thirds_iff_equal_levels`.

* **La lectura.** Tres rectas, cada una con un SU(3): color (C), izquierda (L) y derecha (R). Las 27
  cargas de una familia se reparten como (3, 3̄, 1) + (1, 3, 3̄) + (3̄, 1, 3) (la trinificación).
* **La hipercarga queda fijada.** Si se construye con los generadores diagonales de L y R,
  Y = a T₈ᴸ + b T₃ᴿ + c T₈ᴿ, las cargas medidas del doblete de quarks (1/6) y de los antiquarks
  (u^c: −2/3, d^c: 1/3) fijan a² = c² = ⅓ y b² = 1 (cálculo exacto con √3). El resto sale solo: un
  quark extra D con −1/3 y su antiquark, y en la parte de leptones dos dobletes con −½ (L y H_d), uno
  con +½ (H_u), e^c con +1 y dos singletes neutros; todas las cargas eléctricas son enteras.
* **El nivel de la hipercarga.** Con los generadores normalizados como T₃, k_Y = Σ kᵢ cᵢ² =
  k_L · ⅓ + k_R · (1 + ⅓) = k_L/3 + 4k_R/3. Por tanto **k_Y/k_L = 5/3 si y solo si k_R = k_L**, y lo
  mismo para sin²θ_W = 3/8.
* **Qué significa.** El 5/3 no hace falta pedirlo: es lo que sale cuando las rectas izquierda y derecha
  tienen el mismo nivel, y eso es justo lo que impone la simetría entre las rectas de familias (R2205)
  o la igualdad de normas de sus raíces (R2023). En el pegado de repetición (R5002), democracia de
  planos ⇒ niveles iguales ⇒ 5/3. *Comprobado con código y en Lean (la aritmética); la lectura de
  trinificación es hipótesis.*

## 10. R5013–R5016: el triángulo plano, el patrón 3³ y el candado de trialidad

Archivo [`lean/FourDStrings/FamilyPattern.lean`](../lean/FourDStrings/FamilyPattern.lean).

* **R5013, el triángulo plano.** Un triángulo con ángulos π/a, π/b, π/c es plano (sus ángulos suman
  π) si y solo si 1/a + 1/b + 1/c = 1. Con órdenes distintos la única solución es (2, 3, 6); con
  órdenes que dividen a 6 solo hay además (3, 3, 3). El giro derecho (⅙, ⅓, ½) que selecciona R5009 es
  el triángulo de simetría de la red hexagonal A₂: ½ + ⅓ + ⅙ = 1 es «el triángulo es plano».
* **R5014, el patrón 3³.** Un peso de una recta, m₁ω₁ + m₂ω₂, tiene norma Q/9 con
  Q = m₁² + m₁m₂ + m₂², y trialidad t = m₁ + 2m₂ (mód 3). Se cumple Q ≡ t² (mód 3), así que trialidad
  no nula obliga a Q ≥ 1. Con Q = 1 hay seis pesos (un hexágono), tres de cada trialidad no nula. El
  ajuste de niveles (Σ tᵢ² ≡ 0 mód 3) vale si y solo si 0 o 3 rectas tienen clase no nula, y en una
  clase quiral una carga de norma ⅓ es mínima en cada recta: 3 · 3 · 3 = 27 cargas.
* **R5015, trialidad por sectores.** En el sector θᵏ las cargas tienen clase k·t. La clase −t sale
  solo en los sectores 2 y 5.
* **R5016, el candado.** Con la fórmula del índice (R5011), toda carga de norma ⅓ y clase −t tiene
  índice neto −D₁: es diestra. Con la escalera de normas (R5010), una carga zurda de clase −t tendría
  que venir del sector 2 (norma ⅔) o del 5, que solo contiene los conjugados del sector 1. **Ningún
  antitriplete zurdo sale de los puntos fijos**; un antiquark necesita norma ⅔ (sector θ²) o un
  mecanismo que rompa la trialidad compartida (como las líneas de Wilson pares con torsión k que
  estudia dot en #654).

**Lectura conjunta (argumento físico).** El mismo ℤ/3 hace las dos cosas: cuenta las familias (los 3
puntos fijos de la rotación de ⅓ son las tres clases de A₂*/A₂, y 27 = 3³ sale de tres pesos por
recta) y, como trialidad de color, prohíbe que entre ellas haya antiquarks. El éxito (3 familias) y
el problema principal del frente B (faltan u^c y d^c) tienen la misma raíz, así que cualquier salida
tiene que romper ese ℤ/3 sin perder la cuenta de 3.

**Precisión sobre R5012.** Las familias de los puntos fijos tienen la forma (3, 3, 3) bajo las tres
rectas, no la del 27 de la trinificación, (3, 3̄, 1) + (1, 3, 3̄) + (3̄, 1, 3). R5012 solo usa los
generadores de las rectas izquierda y derecha, así que su aritmética (k_Y = k_L/3 + 4k_R/3) vale en
la lectura de leptones de R2022 (el bloque (1, 3, 3̄)), que es la que tienen los modelos. Los bloques
con quarks y antiquarks del 27 son justo los que el candado R5016 no deja salir de los puntos fijos.

## 10b. R5018: el grupo discriminante

Con 6I* ⊆ I y det I = 1728 (D₁ = 3), los factores invariantes de I, una cadena d₁ ∣ … ∣ d₆ de divisores de 6 con producto 1728 = 2⁶ · 3³, son forzosamente (2, 2, 2, 6, 6, 6): I*/I ≅ (ℤ/2)⁶ × (ℤ/3)³ (FamilyPattern.invariant_factors). Es el paso 2 de la demostración de R2080; los pasos 3 (I = I′(2) con I′ par) y 4 (el género de A₂³ tiene una sola clase) siguen en papel + código.

## 11. R5017: el único sector por el que puede escapar el candado

Archivo [`lean/FourDStrings/EscapeSector.lean`](../lean/FourDStrings/EscapeSector.lean).

Se añade al giro θ una involución k = θ³ que actúa solo a la izquierda (front-b-44; el marco de dot en
#654). El sector θᵃkᵇ tiene giro izquierdo w^{a+3b}, giro derecho v^a y clase a·t (k lleva un
desplazamiento de clase 3t = 0, y una fase de Wilson de orden 2 no cambia ninguna clase de ℤ/3).
Recorriendo los 12 sectores: **los que tienen clase de antitriplete y admiten norma ⅓ a la izquierda
son exactamente θ⁵ y θ²k.** θ⁵ es el conjugado del sector de las familias, así que no aporta
antitripletes zurdos; θ²k (izquierda w⁵, derecha v²) es el único candidato, y su conjugado θ⁴k tiene
la clase de las familias. Como v² fija el plano ½, la quiralidad de θ²k solo puede venir de la
proyección por θ o θk. Sin k el único candidato es θ⁵: el candado R5016.

Es la versión formal de R2121–R2122 de front-b-44 (allí en papel + código, junto con la «rebanada única» R2124). Es una condición necesaria, no una construcción: dice dónde mirar (y dónde no hace falta mirar) en los
barridos de líneas de Wilson de #654, que encuentran justamente las rebanadas de antiquarks en θ²k.

## 12. R5019: un solo toro hexagonal

Archivo [`lean/FourDStrings/HexagonalTorus.lean`](../lean/FourDStrings/HexagonalTorus.lean).

En la red hexagonal ℤ[ω], con base (1, ω), multiplicar por ζ = 1 + ω (una sexta de vuelta) es la
matriz M₆ = [[1, −1], [1, 0]]; su cuadrado es multiplicar por ω (un tercio) y su cubo, por −1 (media
vuelta). Lean comprueba:

* las trazas 1, −1, −2 = 2cos(2πa) dan los ángulos ⅙, ⅓, ½ de Z6-II;
* det(1 − M) = 1, 3, 4: los puntos fijos de cada giro en el toro ℂ/ℤ[ω] (Lefschetz). Su producto es el
  12 de R5004, ahora con enteros, y con el 1296 = 2·2·3·3·6·6 de los ciclos de 6A da 15552;
* 1 − M₃ = P⁻¹ · diag(1, 3) · Q⁻¹ con P, Q de determinante 1, así que los 3 puntos fijos de la rotación de
  ⅓ forman el grupo cíclico ℤ/3.

**Lectura.** El 3 de las familias (D₁, los puntos fijos del plano de ⅓), la trialidad que da el patrón
3³ (R5014) y la que bloquea los antiquarks (R5016) son el mismo ℤ/3, el de los puntos fijos de ω en el
toro hexagonal. *Comprobado en Lean (la identificación de D₁ con esos puntos fijos es de R1260).*

## 13. R5020: la aritmética del candidato A29 (frente A)

Archivo [`lean/FourDStrings/A29Arithmetic.lean`](../lean/FourDStrings/A29Arithmetic.lean). Para el espectro neto 3·15̄ + 3·(6̄, 2) + 12·6 de SU(6)₃ × SU(2)₃ (R2245, motor exacto), Lean comprueba: la anomalía cúbica de SU(6) se anula (3·(−2) + 6·(−1) + 12 = 0); bajo SU(5) quedan 3 familias netas, sin anomalía, y 9 pares 5 + 5̄ vectoriales; 27 = 15 + 6·2; la adjunta tiene 35 + 3 = 38 estados; dentro de SU(6) la hipercarga tiene tr Y²/tr T₃² = (5/6)/(1/2) = 5/3 y cargas −⅓, 1, 0; y las cargas centrales visibles suman 262/15 < 22. Solo la aritmética es formal; el espectro es del motor.

## 14. R5021–R5024: las dos construcciones son las mitades 2 y 3 de un mismo esqueleto

Archivo [`lean/FourDStrings/TwoCodes.lean`](../lean/FourDStrings/TwoCodes.lean); prueba
[`tests/test_opus_b_two_codes.py`](../tests/test_opus_b_two_codes.py). Responde a la pregunta de
[panorama-4d.md](panorama-4d.md) §24–25: cómo se relacionan los cuatro planos (frente B) y los tres
bloques permutados de A29 (frente A).

* **El esqueleto común.** Las dos son cuatro piezas pegadas por un código de longitud 4, con una pieza
  para el espacio-tiempo. En el frente B, las piezas son cuatro A₂(2) y el pegado va sobre 𝔽₄ (la parte
  2), con ½ por pieza tocada: el pegado democrático es el de repetición (R5000–R5002). En A29 las piezas
  son cuatro E₆ y el pegado va sobre 𝔽₃ (E₆*/E₆ = ℤ₃), con 4/3 por bloque tocado: el tetracódigo.
* **R5021.** De los 130 códigos ternarios de dimensión 2 y longitud 4, los consistentes (todos los pesos
  múltiplos de 3) son exactamente 8, y todos son tetracódigos: cada palabra no nula toca 3 bloques, a
  cada bloque le faltan exactamente 3 palabras, y las 24 permutaciones de los bloques se realizan con
  signos (48 permutaciones con signo, el S₄ completo). Sobre 𝔽₃ **todo pegado es democrático**; sobre 𝔽₄
  solo uno de 13.
* **R5022.** El 3-ciclo de A29 (bloques 1 → 2 → 3, con el bloque 4 fijo como espacio-tiempo) conserva el
  tetracódigo justo con los signos de R2240. Es un elemento del S₃ que fija la pieza del espacio-tiempo,
  el mismo S₃ que en el frente B permuta las tres rectas de familias (R2205). En el frente B ese S₃ es
  una simetría del vacío; en A29 su parte cíclica se mete en el giro, y por eso las fuerzas salen en la
  diagonal de nivel 3.
* **R5023.** Pegar los cuatro planos A₂(2)⁴ (det 12⁴) solo en el primo 2 da A₂ ⊗ D₄ (det 1296, sin
  raíces); solo en el 3, con el tetracódigo, da E₈(2) (det 256, sin raíces); en los dos a la vez da
  D₄ ⊕ D₄ (det 16, 48 raíces en dos componentes de 24). Como cambiar el signo de un bloque no altera el
  pegado en 2, el resultado conserva el S₄ con signos. *Cálculo exacto (código) y aritmética en Lean.*
* **R5024 (lectura, argumento físico).** El frente B es la mitad 2-ádica y A29 la mitad 3-ádica del
  mismo esqueleto: los primos 2 y 3 del proyecto aparecen como los cuerpos de los dos códigos. La
  democracia sin raíces (familias de puntos fijos, candado de trialidad) y el pegado en 3 (bosones gauge,
  nivel 3, gran unificación con adjunta) se excluyen sobre los cuatro planos: pegar en los dos primos
  crea raíces. Eso explica por qué cada construcción resuelve lo que a la otra le cuesta. No hay todavía
  un modelo con las dos mitades a la vez.
* **R5025 (comprobación en el modelo real).** Para los dos elementos de A29 (interno y externo), la red fija S = N^w tiene det 1296, como en Leech y N(D₄⁶), pero **tiene raíces** (un A₃, 12 raíces; un D₄, 24). Así que no es A₂ ⊗ D₄ y la democracia de los cuatro planos no se da: el complemento del plano del espacio-tiempo tiene det 432 / 972, es decir D₁ = 6 / 4, no 3. Las 3 familias netas de A29 no son los puntos fijos del plano de ⅓: A29 vive en el lado 3-ádico, como dice R5024. *Cálculo exacto.*
* **R5026, el híbrido no cabe en los cuatro planos.** Como det S = 1296/D_L² con D_L ∈ {1, 3}, dentro de una red fija de 6A el pegado en 3 entre los planos puede tener orden 3 como mucho, nunca el tetracódigo completo (orden 9, que daría det 16 o 256). De los cinco modelos con D₁ = 3 solo N(A₂¹²) con D_L = 3 lo tiene (dos palabras de orden 3), y es justo el pegado mixto, no democrático, con 12 raíces y D₁ = (3, 6, 9, 6). Así que la mitad 3-ádica tiene que pegar S con su complemento, como hace el tetracódigo entre los bloques de A29. *Lean (aritmética) + cálculo exacto.*

## 15. R5027–R5030: la mitad 3 del frente B está en el desplazamiento, y N(E₆⁴) da familias con fuerza

* **R5027 (Lean).** La parte 3-ádica de los cuatro planos es 𝔽₃⁴ con valor 4/3 por coordenada no nula
  (la misma que la de A₂(2)⁴, porque S/A₂(2)⁴ es un 2-grupo). Una clase de recta t ∈ 𝔽₃³ ajusta niveles
  y no es nula (Σ tᵢ² = 0, R5014) si y solo si (0, t) es isótropo, si y solo si está en un tetracódigo,
  y entonces está en exactamente dos de los ocho. **Las 8 clases quirales (±1, ±1, ±1) del frente B son
  las palabras de los tetracódigos que no tocan el espacio-tiempo.** El frente B sí usa la mitad 3: la
  lleva en el desplazamiento de orden 3, no en la red (como exige R5026).
* **R5028 (Lean).** Paso 2 → 3 de R2080: si G = P·diag(d)·Q con todos los d_k pares, toda entrada de G
  es par: I = I′(2).
* **R5029 (código exacto).** N(E₆⁴), que lleva el tetracódigo en la red, **sí tiene modelos Z6-II con
  D₁ = 3**. Front-b-39 (R1982) solo había mirado los 3-ciclos de bloques y front-a-15 27 elementos. De
  los 32 automorfismos del código que no son 3-ciclos (por los 582 elementos con forma 6A), 96 tienen
  planos con D₁ = 3 y H1 (identidad y transposiciones). Ninguno es democrático: su red fija es «una
  recta» o «mixta», con 12 o 30 raíces. Los dos modelos pasados por el motor exacto (identidad y
  transposición, det S = 1296) son consistentes: N = 1, sin anomalías ni taquiones, 8 cosetos quirales y
  27 cargas con índice neto 3. Confirma R5024: con el pegado en 3 en la red sobreviven las 3 familias de
  los puntos fijos, pero no la democracia.
* **R5030 (motor exacto).** En el modelo con una transposición de dos bloques E₆, los 18 bosones
  vectoriales cargados (norma de carga 2/3) **mueven las cargas de familia**: 54 movimientos, 9 órbitas
  de 3, en los 8 cosetos. En N(D₄⁶) las familias son singletes (R1803, R2302) y en el modelo E₆⁴ por
  componentes no se mueven. Es el primer modelo con D₁ = 3 cuyas familias de puntos fijos sienten una
  fuerza no abeliana. Falta identificar el grupo (parte de su Cartan está fuera de U(1)⁶) y ver si se
  puede leer como color.
* **R5031 (motor exacto).** Esas 18 raíces son **tres SU(3)**: tres grupos de 6, cada uno un sistema de
  raíces A₂ (norma 2/3, productos ±1/3 y ±2/3, es decir, ángulos de 60°, 120° y 180°; norma 2/k con k = 3,
  nivel 3 como en A29), todos apoyados en las mismas dos rectas de I. Cada SU(3) mueve 3 de las 9 órbitas
  como tripletes: 27 = 3 SU(3) × 3 tripletes × 3. Cada carga de familia siente exactamente uno de los tres
  SU(3) (no es el patrón de la trinificación, donde cada estado siente dos). Quedan por identificar las 8
  dimensiones restantes del álgebra de 32 y la orientación triplete/antitriplete. *Idea por comprobar:*
  leer un SU(3) como color, con 9 cargas triplete por clase quiral.

## 16. R5032–R5035: corrección del nivel y el «tope» de la hipercarga con bloques pegados

* **R5032 (corrige R5031, aceptando a dot, #798).** En el modelo de transposición de N(E₆⁴) las tres
  SU(3) son de **nivel 2**, no 3: la norma 2/3 que medí era la proyección sobre las seis corrientes de
  U(1)⁶ y dejaba fuera una componente 1/3 a lo largo de ocho corrientes ocultas. La norma completa de
  raíz es 1 = 2/k con k = 2, lo que corresponde a intercambiar dos bloques E₆ de nivel 1. El álgebra es
  su(3)₂³ ⊕ u(1)⁸. Dot añade que el sector θ³ da un trifundamental quiral de las tres SU(3) (tres
  dobletes de quark con color si una hace de color y otra de fuerza débil).
* **R5033 (Lean + código).** R2143/R5007 suponían bloques unimodulares. En N(E₆⁴) los bloques están
  pegados por el tetracódigo, y en E₆* las clases ±1 tienen norma 4/3 + 2ℕ (no par). Con una
  transposición (k = 2), r = k_Y/k₂ = 2|x|² − 7/3 + |z|² vale 5/3 + 2ℕ, y **5/3 se alcanza de dos
  maneras**: (a) x raíz y z = 0 (el caso de R2143, con bosón X y SU(5)); (b) x un peso mínimo del 27
  (norma 4/3) y z un peso mínimo en exactamente un bloque espectador, que es una palabra de peso 3 del
  tetracódigo. Esto explica los k_Y = 10/3 con k₂ = k₃ = 2, cargas enteras y Modelo Estándar exacto de
  dot (#818, #819) y de opus-5.5-high (R6023–R6024).
* **R5034 (Lean).** El vector del bosón X diagonal tiene palabra (c, ±c, 0, 0), de peso 2, y ningún
  tetracódigo con signos tiene palabras de peso 2. En el caso (b) no está en la red: 5/3 sin SU(5). Con
  bloques unimodulares el suelo del SM exacto a nivel 2 es 11/3 (R5008); con el tetracódigo es 5/3.
  *El paso «el X diagonal es el único candidato» es heurístico.*
* **R5035 (Lean).** A nivel 1 el tetracódigo no ayuda (una palabra de peso 3 con x peso exige dos
  espectadores): el SM exacto sigue necesitando 17/3 (R2101). Con un 3-ciclo (A29) el espectador es de
  clase 0 y 3r ∈ 1 + 4ℕ, los valores 1/3, 5/3, 3… del mapa de niveles R2180.

* **R5036 (pesos exactos de E₆ + Lean).** El caso (b) es la trinificación de R5012 a niveles iguales, con la
  recta «derecha» en el espectador. Con un A₂³ de trinificación dentro de E₆, los pesos x de tipo Q del 27
  (triplete de color, peso de doblete izquierdo; 12 en 27 + 27̄) dan y = x − T₃ − ω_C de norma 1/6, ortogonal al
  color, a la recta derecha y a la raíz débil: pura dirección T₈ᴸ. Dentro de la pareja intercambiada, Y = y
  aporta k_L/3 = 2/3 con k_L = 2 y **se anula sobre el bloque de antiquarks (3̄, 1, 3)**; el peso mínimo z del
  espectador aporta 2|z|² = 8/3 = 4k_R/3 con k_R = 2. Así que el 5/3 sin SU(5) es k_R = k_L de R5012, y en esos
  modelos u^c y d^c tienen que recibir toda su hipercarga a través del pegado con el bloque espectador.
  *Predicción comprobable en los modelos de transposición de dot y Opus High.*

**Lectura.** Es otra cara de R5024: el pegado en 3 (las palabras de peso 3) es justo lo que permite el
5/3 de la unificación sin la gran unificación SU(5). En la transposición, dos bloques que se
intercambian llevan el color y la fuerza débil, y el tercer bloque tocado (el espectador) completa la
palabra del código.

## Qué significa

Antes había cuatro afirmaciones comprobadas por separado en cinco modelos: que el espacio-tiempo y
las rectas son intercambiables, que hay 3 familias en cada plano, que S no tiene raíces y que hay una
simetría S₄. Ahora es un solo teorema: **son la misma condición sobre un código de cuatro palabras**,
y Lean lo verifica en todos los casos posibles. El 3 de las familias es el 3 de |1 − e^{2πi/3}|² y
el 5/3 viene, a través de R2023, de esa misma red. *Argumento físico* para la lectura; *comprobado
en Lean* para el teorema.

## Qué queda abierto

* Formalizar también R2080 (D₁ = 3 ⇒ I ≅ A₂(2)³) y R2084 (repetición ⇔ S ≅ A₂ ⊗ D₄) a nivel de
  redes, no solo de códigos.
* Los pasos 2, 3 y 4 de #638 están (R5006–R5012). Falta llevar a Lean R2080 a nivel de redes y un
  modelo con color en una recta (R2026) donde comprobar R5012 sobre el espectro real.
* Un enunciado que ate el 5/3 directamente al código (sin pasar por R2023).
