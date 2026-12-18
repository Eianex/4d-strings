# Frente B-43 · El patrón 3³ sale de D₁ = 3, y el plano del espacio-tiempo es una de las cuatro rectas de Eisenstein

Registros R2080–R2087 (issue #606). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_b43.py`](../src/strings4d/front_b43.py); pruebas:
[`tests/test_front_b43.py`](../tests/test_front_b43.py) (las rápidas, unos 90 s; con las lentas,
`STRINGS4D_SLOW=1`, unos 15 min, pasadas el 18 de diciembre). Sin Lean. Continúa [front-b-41.md](front-b-41.md), cuyo teorema principal
(R2020) suponía el patrón 3³; aquí se deduce.

## La idea en cinco frases

1. **El patrón 3³ ya no es una hipótesis (R2080, R2081).** Con D₁ = 3, el giro Z6-II a la derecha y
   la condición H1, la red gauge es por fuerza I ≅ A₂(2)³: el determinante 1728 = 2⁶ · 3³ y el
   hecho de que 6 I* ⊆ I fijan el grupo discriminante; H1 hace par la red reescalada; y en su género
   solo hay una red, A₂³. A partir de ahí todo desplazamiento tiene orden 1 o 3, el ajuste de niveles
   deja exactamente 8 clases quirales, y cada una lleva exactamente 3 × 3 × 3 = 27 cargas de
   familia: el patrón 3³. *(Papel + código.)*
2. **El espacio fijo es «cuatro rectas pegadas» (R2083).** S = N^w contiene K ⊕ L₁ ⊕ L₂ ⊕ L₃ =
   A₂(2)⁴ con índice 4 D_L, y la parte 2 del pegado es una de tres: repetición (las cuatro rectas a
   la vez), una sola recta (K con una recta) o mixta. *(Papel + código.)*
3. **En Leech y en N(D₄⁶) el pegado es el de A₂ ⊗ D₄ = D₄ ⊗ ℤ[ω] (R2084, R2085).** Ahí S es la red
   fija 6A de Leech, y el plano del espacio-tiempo y las tres rectas de familias son las cuatro
   rectas de Eisenstein generadas por un marco de D₄ (cuatro raíces ortogonales). Las simetrías de
   S permutan las cuatro de todas las maneras (S₄); para los 3-ciclos hace falta la trialidad.
   *(Papel + código.)*
4. **Cambiar el espacio-tiempo por una recta da el mismo modelo (R2086).** En Leech y N(D₄⁶)
   cualquiera de las cuatro rectas sirve de plano del espacio-tiempo, con D₁ = 3 y el mismo espectro
   sin masa; en N(D₄⁶) hay simetrías explícitas de la red, que conmutan con el giro, que realizan las
   24 permutaciones; en Leech, una simetría explícita cambia el espacio-tiempo por una recta. En M24
   solo vale para la recta «de sabor», que es la que está pegada al espacio-tiempo. *(Código.)*
5. **Qué significa (R2087).** «Espacio-tiempo y las tres rectas de familias son un solo objeto» es
   estructura, no numerología: son las cuatro rectas de Eisenstein de un marco de D₄, y una simetría
   del modelo los intercambia. Lo único que distingue al espacio-tiempo es qué recta se pega a la
   parte derecha. Falta una razón dinámica para esa elección. *(Argumento físico sobre piezas
   comprobadas.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R2080 | D₁ = 3 + Z6-II + H1 ⇒ I ≅ A₂(2)³ (grupo discriminante, paridad, género de una sola clase) | papel + código |
| R2081 | con I ≅ A₂(2)³: desplazamientos de orden 1 o 3; 8 clases quirales (±1, ±1, ±1); 27 familias en patrón 3³ | papel + código |
| R2082 | la cadena completa: D₁ = 3 ⇔ I ≅ A₂(2)³ ⇒ patrón 3³ ⇒ R2020–R2026 sin hipótesis extra | papel sobre piezas comprobadas |
| R2083 | S ⊇ A₂(2)⁴ con índice 4 D_L; tres tipos de pegado; D₁ con el plano P como espacio-tiempo = 3 |H_P| | papel + código |
| R2084 | tipo repetición ⇔ S ≅ A₂ ⊗ D₄ = D₄ ⊗ ℤ[ω]; las cuatro rectas son el marco de D₄; S₄, y la trialidad | papel + código |
| R2085 | los cinco modelos: Leech y N(D₄⁶) repetición; M24 mixto (espacio-tiempo pegado a la recta de sabor); N(A₂¹²) una recta o mixto | código |
| R2086 | intercambio espacio-tiempo ↔ recta: D₁ = 3 \|H_P\| en los 20 casos, espectros iguales donde D₁ = 3, simetrías explícitas (N(D₄⁶): S₄; Leech: K ↔ L₂; M24: K ↔ sabor) | código |
| R2087 | valoración: estructura, no numerología; qué falta | argumento físico |

## 1. Lo básico

* **El escenario** (como en front-b-41). Cuerda heterótica: a la izquierda una red N par y autodual
  de dimensión 24 (Leech o una de Niemeier) con un giro w de forma 6A (ciclos 1² 2² 3² 6²); a la
  derecha el giro Z6-II, que gira los tres planos internos por 1/6, 1/3 y 1/2 de vuelta (1/6 + 1/3 +
  1/2 = 1). El plano del espacio-tiempo K = A₂(2) (la red hexagonal con vectores mínimos de norma 4)
  está en el espacio fijo de w y se pega a la parte derecha. La red de la cuerda entera Γ es par y
  autodual, de signatura (22, 6).
* **I, la red gauge.** Los vectores de Γ que el giro g = (w, Z6-II) deja fijos. Como Z6-II no fija
  ninguna dirección derecha, I es puramente izquierda, de dimensión 6 = 8 − 2 (las 8 direcciones
  fijas de w menos el plano K).
* **I\* («I dual»).** Los x con x · v entero para todo v ∈ I. Son las cargas U(1)⁶ de los estados sin
  torcer. det I* = 1/det I.
* **El grupo discriminante I\*/I.** Un grupo finito con det I elementos. Sus «factores invariantes»
  (forma de Smith de la matriz de Gram) dicen cómo es: por ejemplo, para A₂(2) la matriz de Gram es
  [[4, −2], [−2, 4]], de determinante 16 − 4 = 12, y su grupo es ℤ/2 × ℤ/6 = (ℤ/2)² × ℤ/3.
* **D₁** es el número de puntos fijos que llevan cada familia. La fórmula de Narain–Sarmadi–Vafa da
  D₁² · det I = 15552 = 2⁶ · 3⁵ (R1490): el factor 1296 = 2⁴ · 3⁴ viene de la parte izquierda que se
  mueve (forma 6A) y el 12 = 1 · 3 · 4 de la derecha: |1 − e^{2πi/6}|² · |1 − e^{2πi/3}|² ·
  |1 − e^{πi}|² = 1 · 3 · 4. Así D₁ = 3 ⇔ det I = 15552/9 = 1728 = 2⁶ · 3³.
* **H1** es la condición de que el giro tenga orden 6 y no 12 en la cuerda: x · g³x par para todo
  x ∈ Γ.
* **El ajuste de niveles** en el sector ⅙ (el que lleva las familias) para un desplazamiento h
  (con 6h ∈ I): 3h² entero (`z6ii_chirality.shifts_level_matched_in_g_sector`).

## 2. R2080: con D₁ = 3 la red gauge es A₂(2)³

**Teorema.** Si D₁ = 3 (con forma 6A, Z6-II y H1), entonces I ≅ A₂(2)³.

*Demostración, en cuatro pasos.*

1. **6 I\* ⊆ I.** Γ es autodual, así que la proyección de Γ sobre el espacio de I es exactamente I*.
   La proyección sobre el espacio fijo es el promedio (1/6) Σ_k g^k, y Σ_k g^k γ es un vector de Γ
   fijo por g, es decir de I. Luego 6 · (proyección de γ) ∈ I: todo elemento de I*/I tiene orden que
   divide a 6.
2. **El grupo discriminante.** det I = 1728 = 2⁶ · 3³ y I tiene rango 6. La parte 2 del grupo tiene
   64 = 2⁶ elementos y está matada por 2 (paso 1), así que es (ℤ/2)⁶ (no puede tener más de 6
   generadores). La parte 3 tiene 27 = 3³ elementos y está matada por 3: (ℤ/3)³. Que la parte 2 sea
   (ℤ/2)⁶ quiere decir ½ I ⊆ I*, es decir, x · y es par para x, y ∈ I: I = I′(2) con I′ entera de
   determinante 1728/2⁶ = 27.
3. **I′ es par (H1).** Sea τ = g³ (una involución). Para γ ∈ Γ, el vector (γ + τγ)/2 tiene norma
   (γ² + γ · τγ)/2, que es entera porque γ² es par y γ · τγ es par por H1. Esos vectores son las
   proyecciones de Γ sobre el espacio fijo de τ. Si z ∈ I* tiene orden 2 (2z ∈ I), entonces
   z ≡ 3z (mód I) y 3z es la suma de los tres g-trasladados de una de esas proyecciones, que también
   tiene norma entera; así z² ≡ (3z)² (mód 2) es entero. Para x ∈ I, x/2 ∈ I* tiene orden ≤ 2, luego
   (x/2)² ∈ ℤ y x² ∈ 4ℤ: I′ = I(½) es par.
4. **Clasificación.** I′ es par, definida positiva, de rango 6, con grupo discriminante (ℤ/3)³.
   * *La forma 3-ádica está fijada (Milgram).* Cada sumando ℤ/3 tiene q = 1/3 (como A₂) o q = 2/3, y
     contribuye 2 o 6 (mód 8) a la signatura. Hay que sumar 6: (1/3, 1/3, 1/3) da 2 + 2 + 2 = 6 y
     (1/3, 2/3, 2/3) da 2 + 6 + 6 = 14 ≡ 6, pero esas dos formas son la misma sobre 𝔽₃ (mismo
     determinante 1 ≡ 4 mód 3). Las otras dan 2. Por Nikulin, el género de I′ es el de A₂³.
   * *El género de A₂³ tiene una sola red.* Prueba en papel: si L está en el género, L ⊕ E₆³ se pega
     (la forma de E₆ es la opuesta de la de A₂) en una red de Niemeier que contiene E₆³ como
     subred primitiva. Cada E₆ está en una componente E₆, E₇ o E₈ distinta (E₆ no cabe en A_n ni
     D_n, y dos E₆ ortogonales no caben en una sola). Las únicas redes de Niemeier con tres
     componentes de tipo E son N(E₈³) y N(E₆⁴); en N(E₆⁴) tres componentes E₆ no son primitivas (el
     tetracódigo tiene palabras de peso 3). Así que es N(E₈³), cada E₆ en un E₈, y su complemento
     L = A₂³. *Comprobación (código):* los 27 vecinos 2-ádicos pares de A₂³ (uno por clase isótropa
     de A₂³/2A₂³) son todos A₂³, así que el género está cerrado bajo vecinos.
   Luego I′ = A₂³ e I = A₂(2)³. ∎

*Comprobación en los modelos (código).* En los cinco modelos con D₁ = 3 (Leech, M24 sobre N(A₁²⁴),
N(D₄⁶), N(A₂¹²) con D_L = 1 y 3): factores invariantes (2, 2, 2, 6, 6, 6), 6 I* ⊆ I, I(½) par, 18
vectores de norma 4 en tres grupos ortogonales que generan I, y H1.

**Qué no hace falta.** La red concreta, que el plano K no tenga raíces (R1490 ya dice que con D₁ = 3
no las tiene), la supersimetría. **Qué sí:** la forma 6A y Z6-II solo a través de la constante
15552, Γ autodual y H1.

## 3. R2081: los desplazamientos y las 27 familias

Con I = A₂(2)³, I* es A₂ con raíces de norma ⅓, tres veces (R_i en front-b-41), y (1/6) I es la red
de pesos: A₂* con pesos mínimos de norma 1/9, tres veces. Su cociente es (1/6) I / I* = (ℤ/3)³: un
número mód 3 por recta.

* **Ningún desplazamiento tiene orden 2 o 6.** Como 6h ∈ I, h ∈ (1/6) I, y el cociente no tiene
  elementos de orden 2. (En Z6-I esto costaba un argumento 2-ádico, R1761; aquí es inmediato.)
* **El ajuste de niveles elige las clases.** En una clase no nula de A₂*/A₂ la norma mínima es 1/9
  y las demás difieren en múltiplos de ⅓. Así 3h² ≡ (número de entradas no nulas)/3 (mód 1), entero
  solo con 0 o 3 entradas no nulas. Las clases con 1 o 2 entradas no nulas (3 · 2 + 3 · 4 = 18)
  fallan.
* **Las 8 clases quirales** son las (±1, ±1, ±1): 2 · 2 · 2 = 8, justo las 8 que se ven en todos los
  modelos. Por R1802 (orden 3 ⇒ índice neto D₁) son quirales.
* **Las familias.** Una carga q ∈ I* + h de la clase (±1, ±1, ±1) tiene en cada recta norma ≥ 1/9,
  con igualdad exactamente en los 3 pesos mínimos de la clase. Norma total ⅓ = 1/9 + 1/9 + 1/9 solo
  si las tres son mínimas: **3 · 3 · 3 = 27 cargas, q = u₁ + u₂ + u₃**, el patrón 3³.

*Código:* sobre las 6⁶ = 46 656 elecciones de h = a · b/6: 1728 en I*, 13 824 = 8 · 1728 de orden 3
con ajuste de niveles, 31 104 = 18 · 1728 de orden 3 sin él, ninguna de orden 2 o 6; las 8 clases
quirales dan 27 cargas con el patrón (`Lines.is_pattern` de front-b-41).

## 4. R2082: la cadena completa

D₁ = 3 ⇒ det I = 1728 ⇒ (R2080) I ≅ A₂(2)³ ⇒ (R2081) toda clase quiral es (±1, ±1, ±1) y lleva las 27
cargas u₁ + u₂ + u₃ ⇒ (R2020–R2026) trialidad compartida, B − L e Y forzados, k₃ = k₂ = 6,
sin²θ_W = 3/8. Y al revés, I ≅ A₂(2)³ ⇒ det I = 1728 ⇒ D₁ = 3. **El patrón 3³ ya no se supone: es
equivalente a D₁ = 3**, con las hipótesis estándar (H1, ajuste de niveles) y nada más.

## 5. R2083: el espacio fijo de w son cuatro rectas pegadas

S = N^w tiene rango 8 y det S = 1296/D_L² (R1490). Contiene K y las tres rectas L_i = I ∩ P_i (las
redes A₂(2) de cada recta): K ⊕ L₁ ⊕ L₂ ⊕ L₃ = A₂(2)⁴, de det 12⁴ = 20736. El índice al cuadrado es
20736 · D_L²/1296 = 16 D_L², **índice 4 D_L** (D_L ∈ {1, 3}).

**El pegado.** Cada A₂(2) tiene parte 2 del grupo discriminante 𝔽₄ = (ℤ/2)², con los tres elementos
no nulos de valor ½ (sus representantes mínimos son r/2 con r de norma 4: norma 1). La parte 2 del
pegado tiene 4 elementos y no puede tocar solo las rectas (I es primitiva), así que es la gráfica de
una aplicación de 𝔽₄ (la parte de K) en las tres rectas. Para que sea isótropa, cada palabra no nula
tiene que tocar un número impar de rectas (1 o 3): valor ½ de K + ½ por recta tocada. Salen **tres
tipos**:

| tipo | palabras no nulas (soporte en K, L₁, L₂, L₃) | raíces de S | ¿estructura ℤ[ω]? |
|---|---|---|---|
| repetición | las tres de peso 4 | 0 | sí |
| una recta | las tres de peso 2 (K con una sola recta) | 12 | sí |
| mixto | una de peso 2 y dos de peso 4 | 4 | no |

Una palabra de peso 2 da vectores de norma 1 + 1 = 2 (raíces de S que tocan K y una recta); una de
peso 4 da norma 4.

**D₁ con otro plano como espacio-tiempo.** Si el plano P hiciera de espacio-tiempo, la red gauge
sería S ∩ P^⊥ = (las otras tres rectas) + (palabras que no tocan P). Su determinante es 1728/|H_P|²
y D₁ = √(15552/(1728/|H_P|²)) = **3 |H_P|**, con H_P las palabras que no tocan P (contando la
nula). Por ejemplo, con pegado de repetición |H_P| = 1 para todo P: D₁ = 3 siempre.

**Estructura de Eisenstein.** La rotación de 120° de cada A₂(2) actúa sobre su 𝔽₄ como la
multiplicación por ω (permuta los tres elementos no nulos). Las rotaciones de las cuatro rectas
juntas preservan S si y solo si el pegado es una recta sobre 𝔽₄ (lo es en los tipos repetición y una
recta; en el mixto las palabras tienen soportes distintos y ω no las preserva). *(Código: se
prueban las 16 orientaciones.)* Corrección a un primer borrador: pensé que siempre existía; no.

## 6. R2084: el objeto 6A de Leech es el marco de D₄ sobre los enteros de Eisenstein

* **A₂ ⊗ D₄ = D₄ ⊗ ℤ[ω].** La red A₂ son los enteros de Eisenstein ℤ[ω] (ω = e^{2πi/3}) con la norma
  2|z|²; tensorizar por A₂ convierte una red real en una red sobre ℤ[ω]. det(A₂ ⊗ D₄) = 3⁴ · 4² =
  1296 (det(A ⊗ B) = det A^{rango B} · det B^{rango A}).
* **El marco.** D₄ contiene cuatro raíces ortogonales, r₁ = e₁ + e₂, r₂ = e₁ − e₂, r₃ = e₃ + e₄,
  r₄ = e₃ − e₄, que generan A₁⁴ con índice 2 (D₄ = A₁⁴ + ½(r₁ + r₂ + r₃ + r₄)). Tensorizando:
  A₂ ⊗ A₁⁴ = A₂(2)⁴ (A₂ ⊗ A₁ = A₂ con normas por 2) con índice 2² = 4 en A₂ ⊗ D₄, y el pegado es
  {(x, x, x, x) : x ∈ 𝔽₄}: **la repetición**. *(Código.)*
* **Recíproco.** Con D_L = 1 y pegado de repetición, eligiendo un automorfismo en cada recta (los
  12 automorfismos de A₂(2) dan las 6 permutaciones de 𝔽₄ compatibles con la forma) el pegado se
  lleva a {(x, x, x, x)}: S ≅ A₂ ⊗ D₄. Y si S ≅ A₂ ⊗ D₄ no tiene raíces, así que no hay palabras de
  peso 2: repetición. **S ≅ A₂ ⊗ D₄ ⇔ S sin raíces ⇔ pegado de repetición** (con D_L = 1).
* **Las simetrías que permutan las cuatro rectas.** En A₂ ⊗ D₄ son las 24 permutaciones (S₄).
  Dentro de Aut(D₄) = W(F₄) (orden 1152) el estabilizador del marco induce S₄ sobre las cuatro
  raíces. Pero el grupo de Weyl W(D₄) solo induce el grupo de Klein V₄ (las tres maneras de emparejar
  las cuatro raíces, {r₁r₂}{r₃r₄}, {r₁r₃}{r₂r₄}, {r₁r₄}{r₂r₃}, quedan fijas), los cambios de signo de
  W(B₄) dan el diédrico D₈ (fijan un emparejamiento), y **los 3-ciclos que permutan los tres
  emparejamientos son exactamente la trialidad**: S₄/V₄ ≅ S₃ = Aut(D₄)/W(D₄). Dicho en el lenguaje
  del modelo: hay tres maneras de emparejar el plano del espacio-tiempo con una recta de familias, y
  la trialidad de D₄ las permuta.

## 7. R2085: los cinco modelos

| modelo | det S | índice | tipo | raíces de S | permutaciones en O(S) | D₁ con K, L₁, L₂, L₃ | ℤ[ω] |
|---|---|---|---|---|---|---|---|
| Leech | 1296 | 4 | repetición (S = A₂ ⊗ D₄) | 0 | S₄ (24) | 3, 3, 3, 3 | sí |
| N(D₄⁶) | 1296 | 4 | repetición (S = A₂ ⊗ D₄) | 0 | S₄ (24) | 3, 3, 3, 3 | sí |
| M24 sobre N(A₁²⁴) | 1296 | 4 | mixto: K con la recta de sabor | 4 | 4: K ↔ sabor, L ↔ R | 3, 3, 6, 6 | no |
| N(A₂¹²), D_L = 1 | 1296 | 4 | una recta | 12 | 4 | 3, 12, 12, 3 | sí |
| N(A₂¹²), D_L = 3 | 144 | 12 | mixto (+ pegado 3) | 12 | 2 (K fijo) | 3, 6, 9, 6 | no |

(La comprobación «S ≅ A₂ ⊗ D₄» se hizo también con `qfisom` de PARI fuera de las pruebas.)

**El detalle de M24.** Las raíces sin masa del sector sin torcer (los SU(2)_L y SU(2)_R de
front-b-40) proyectan sobre las rectas L₂ y L₃; la recta L₁, la que está pegada al plano del
espacio-tiempo, es **la recta de sabor** (la «línea 3» de front-b-40/41). Así que el pegado empareja
{espacio-tiempo, sabor} y {SU(2)_L, SU(2)_R}, y las dos simetrías de S que permutan rectas son
«espacio-tiempo ↔ sabor» y «izquierda ↔ derecha». *(Código; idea por interpretar.)*

## 8. R2086: cambiar el plano del espacio-tiempo por una recta

Para cada modelo y cada uno de sus cuatro planos se reconstruyó la cuerda entera usando ese plano
como espacio-tiempo (`PlaneModel`, la misma construcción que `GluedModelNiemeier` con otro plano):

| modelo | planos con D₁ = 3 | resto | H1 |
|---|---|---|---|
| Leech | los 4 (I = A₂(2)³, (D₁, D₂, D₃) = (3, 3, 2)) | — | los 4 |
| N(D₄⁶) | los 4 ((3, 3, 8)) | — | los 4 |
| M24 | K y la recta de sabor | las dos rectas SU(2): D₁ = 6, det I = 432 | los 4 |
| N(A₂¹²), D_L = 1 | K y L₃ | D₁ = 12, det I = 108 | los 4 |
| N(A₂¹²), D_L = 3 | solo K | D₁ = 6, 9, 6 | los 4 |

Todo coincide con D₁ = 3 |H_P| (§5), y en cada plano con D₁ = 3 la red gauge es A₂(2)³ (como exige
R2080).

**Los espectros.** Donde D₁ = 3, se calculó con el motor exacto el espectro sin masa del primer
desplazamiento quiral y se resumió sin depender de la base (sector, helicidad, norma de la carga,
multiplicidad). En todos los casos sale igual que con el plano original, y con 8 clases quirales:

| modelo | planos comparados | estados sin masa | bosones vectoriales |
|---|---|---|---|
| Leech | K, L₁, L₂, L₃ | 736 en los cuatro | 6 |
| N(D₄⁶) | K, L₁, L₂, L₃ | 1712 en los cuatro | 40 |
| M24 | K y la recta de sabor | 768 en los dos | 10 |
| N(A₂¹²), D_L = 1 | K y L₃ | 768 en los dos | 14 |

**Las simetrías explícitas** (automorfismos σ de N con σ w = w σ, comprobados exactamente):

* **N(D₄⁶): las 24 permutaciones.** Allí K y las tres rectas son los planos fijos de las componentes
  D₄ número 0, 1, 2, 3 (en ellas w es el elemento de Coxeter de un A₂; en las otras dos, el de D₄).
  σ permuta esas cuatro componentes y en cada una aplica un automorfismo de D₄ que conmuta con w; el
  pegado (el hexacódigo sobre 𝔽₄) se conserva. **Sin trialidad** (automorfismos que fijan la clase
  vectorial de D₄*/D₄) solo quedan 8 permutaciones, el diédrico que conserva el emparejamiento
  {K, L₁}{L₂, L₃}; con trialidad, las 24. Es la versión en el modelo de §6.
* **Leech: K ↔ L₂.** En el subgrupo monomial de Co₀ (permutaciones del M24 por cambios de signo de
  palabras del código de Golay) los elementos que conmutan con w son 24 permutaciones × 16 palabras
  invariantes, y realizan {id, K ↔ L₂, L₁ ↔ L₃, las dos}. Las demás permutaciones (K ↔ L₁, los
  3-ciclos) no están en ese subgrupo; los espectros iguales sugieren que están en Co₀, pero no se
  han construido.
* **M24: K ↔ sabor.** Aquí Aut(N(A₁²⁴)) = 2²⁴ : M24 es todo monomial, y el centralizador entero de
  w realiza exactamente {id, espacio-tiempo ↔ sabor, L ↔ R, las dos}: lo mismo que O(S).

## 9. R2087: qué significa

* **Estructura, no numerología.** Las cuatro piezas del espacio fijo (el plano del espacio-tiempo y
  las tres rectas de familias) son la misma red A₂(2), y eso ya no es una observación sino una
  consecuencia de D₁ = 3 (R2080). En Leech y N(D₄⁶) son además las cuatro rectas de Eisenstein de un
  marco de D₄ dentro de A₂ ⊗ D₄, el objeto 6A de Leech, y hay simetrías de la cuerda que cambian el
  espacio-tiempo por una recta de familias y dan el mismo espectro.
* **Lo que distingue al espacio-tiempo** es solo cuál de las cuatro rectas se pega a la parte
  derecha (los movimientos derechos que dan el espín en 4 dimensiones). Dicho al revés: cada recta de
  familias es un «espacio-tiempo en potencia».
* **La trialidad sí aparece, con un papel preciso:** es lo que permite los 3-ciclos de {espacio-
  tiempo, L₁, L₂, L₃}. Sin ella solo se puede cambiar el espacio-tiempo por su recta «pareja».
* **En M24 y N(A₂¹²) la simetría se rompe** a un par: el espacio-tiempo solo se intercambia con la
  recta pegada a él (en M24, la de sabor). El modelo con SU(2)_L × SU(2)_R es justo el que no tiene la
  simetría completa: el grupo gauge no abeliano y la simetría S₄ de las rectas parecen excluirse.
  *(Observación en cinco modelos; idea por comprobar.)*
* **Lo que no está demostrado:** una razón dinámica para que una recta concreta sea el espacio-tiempo;
  la S₄ completa dentro de Co₀ para Leech; y que los espectros iguales vengan de una simetría en
  N(A₂¹²) (no se buscó).

## Callejones sin salida (aviso temprano)

* **«Siempre hay estructura de Eisenstein con las cuatro rectas como rectas complejas»:** falso en
  el pegado mixto (M24, N(A₂¹²) con D_L = 3).
* **«S es siempre A₂ ⊗ D₄»:** solo en Leech y N(D₄⁶); en M24 y N(A₂¹²) S tiene raíces.

## Qué queda abierto

* Construir en Co₀ las simetrías que faltan en Leech (K ↔ L₁ y los 3-ciclos), por ejemplo con el
  retículo de Leech complejo (estructura sobre ℤ[ω]) en vez del grupo monomial.
* ¿Hay un modelo con grupo gauge no abeliano y pegado de repetición (S = A₂ ⊗ D₄)? En los cinco
  modelos, o bien las cuatro rectas son equivalentes (Leech, N(D₄⁶), U(1)⁶), o bien hay SU(2)'s
  (M24) y la simetría se rompe a un par.
* Leer la elección del plano del espacio-tiempo como un «vacío»: si las cuatro rectas son
  equivalentes, ¿hay un estado que interpole entre las elecciones?

## Siguiente paso más prometedor

**El intercambio espacio-tiempo ↔ recta como simetría de la teoría completa en Leech**: construir
la S₄ dentro de Co₀ (por ejemplo buscando una estructura sobre ℤ[ω] del retículo de Leech que
conmute con w, idea por comprobar), y entonces preguntar qué hace esa S₄ con las cargas: si permuta los 8 desplazamientos quirales y las tres rectas, la simetría entre las familias
y el espacio-tiempo sería parte del grupo de simetría de la cuerda.

## Referencias

* J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups* (SPLAG), 3.ª ed., Springer
  1999: cap. 15 (géneros, fórmula de la «oddity»), cap. 16 (las redes de Niemeier y sus códigos de
  pegado; el tetracódigo de N(E₆⁴)), cap. 4 (A₂, D₄, E₆ ⊂ E₈ con complemento A₂).
* V. V. Nikulin, *Integral symmetric bilinear forms and some of their applications*, Math. USSR
  Izv. 14 (1980) 103 (el género de una red par lo fijan la signatura y la forma discriminante).
* M. Kneser, *Klassenzahlen definiter quadratischer Formen*, Arch. Math. 8 (1957) 241 (vecinos).
* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551
  (degeneraciones D_k).
* Notas previas: front-b-41 (R2020–R2027), front-b-36 (R1802), front-b-35 (R1760, R1761), R1490.
