# Frente B-15 · El ℤ₃ de familias vive en la red de 6A: la red de Eisenstein D₄ ⊗ ℤ[ω], y por qué 8A no da el 3

Registros R1410–R1417 (issue #606). Autor `opus-5.5-high`, 17 de diciembre de 2026. Código:
[`src/strings4d/front_b15.py`](../src/strings4d/front_b15.py); pruebas:
[`tests/test_front_b15.py`](../tests/test_front_b15.py) (rápidas: unos 50 s con una CPU; una lenta,
`STRINGS4D_SLOW=1`, unos 30 s más). Sin Lean. Continúa [front-b-13.md](front-b-13.md) (R1403, R1404,
R1407), [front-b-12.md](front-b-12.md) (R1310–R1312) y
[leech-spacetime-plane.md](leech-spacetime-plane.md). No toca la red N(A₅⁴D₄) ni los Yukawas.

## La idea en seis frases

1. **Todo automorfismo de la red fija A₂ ⊗ D₄ viene de una simetría de Leech que conmuta con 6A.**
   Las 6912 simetrías de la red de 8 dimensiones se extienden, y cada una de 6 maneras (las 6
   potencias de g). El «ω ⊗ 1» que front-b-13 no encontró sí existe; solo faltaba mirar fuera del
   subgrupo monomial. *(Comprobado con código, exacto.)*
2. **ω ⊗ 1 es la estructura compleja de Leech.** Dos de sus extensiones son giros de 120° sin
   ningún vector fijo en las 24 dimensiones: la red de Leech como red sobre los enteros de
   Eisenstein ℤ[ω]. Así, la red fija de 6A es **D₄ ⊗ ℤ[ω]**: D₄ con coeficientes complejos.
   *(Código; la lectura como «Leech complejo», literatura citada de memoria.)*
3. **El ℤ₃ de familias no es intrínsecamente de movimiento derecho.** La traslación derecha T_w
   de front-b-12 es igual, salvo un giro de gauge U(1)⁶, a una traslación puramente izquierda, única.
   Su clase en la red de Leech es w ⊗ α: el generador de los 3 puntos fijos del plano ⅓ (w) puesto
   sobre la raíz α de D₄ que define el plano del espacio-tiempo. *(Código.)*
4. **Los planos quirales son exactamente las rectas complejas ℤ[ω]·α por una raíz α de D₄.** Los 144
   pares de la clase quiral forman los 12 planos A₂ ⊗ α; ninguno de los 576 pares no quirales es una
   recta compleja. *(Código.)*
5. **Un solo enunciado** da D = 4, el 3, la quiralidad y el ℤ₃ de familias: «la red de 6A es
   D₄ ⊗ ℤ[ω] y el espacio-tiempo es una recta compleja por una raíz». No da ½ + ⅓ + ⅙ = 1.
   *(Conjetura que reúne piezas comprobadas; cada eslabón con su etiqueta en §6.)*
6. **8A no puede dar el 3.** Todo elemento de orden potencia de 2 tiene degeneraciones de puntos
   fijos que son potencias de 2, y además ningún giro derecho de orden 8 se puede pegar a un plano de
   Leech. Entre las dos clases con D = 4 hechas de 2 y 3, solo 6A tiene el 3: **6A queda elegida por
   la física, no solo por ½ + ⅓ + ⅙ = 1.** *(Código + un lema con teoremas estándar.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1410 | C_{Co₀}(6A)/⟨g⟩ = O(A₂ ⊗ D₄); \|C\| = 41472 | código (exacto) |
| R1411 | ω ⊗ 1 se extiende; dos extensiones sin vectores fijos (3¹²/1¹²): Λ^g = D₄ ⊗ ℤ[ω]; mueve el espacio-tiempo | código; lectura «Leech complejo» de memoria |
| R1412 | T_w = traslación izquierda × giro U(1)⁶; su clase es w ⊗ α | código (exacto) |
| R1413 | planos quirales = 12 rectas complejas A₂ ⊗ α; ninguno de los no quirales | código (exacto) |
| R1414 | síntesis: «D₄ ⊗ ℤ[ω] + recta compleja por una raíz» | conjetura |
| R1415 | red fija de 8A: rango 6, det 512, 8-modular, 21 planos ⟨4⟩ ⊕ ⟨4⟩ | código |
| R1416 | lema de pegado: ningún giro derecho de orden 8 se pega a Leech | código + teoremas estándar |
| R1417 | orden potencia de 2 ⇒ degeneraciones potencia de 2: 8A no da el 3 | código + fórmula NSV |

## 1. Lo básico

**La red de Leech y 6A.** La red de Leech Λ es una red de 24 dimensiones sin vectores de norma 2
(sin «raíces»). Co₀ es su grupo de simetrías. El elemento g = 6A permuta las 24 coordenadas con
forma 1²2²3²6²: 2 hebras fijas, 2 ciclos de 2, 2 de 3 y 2 de 6. Λ^g son los vectores que g deja
fijos (rango 8) y Λ_g los perpendiculares (rango 16). front-b-13 (R1403) probó que Λ^g ≅ A₂ ⊗ D₄.

**A₂, D₄ y el producto tensorial.** A₂ es la red hexagonal (dos vectores de norma 2 a 120°). D₄ es
la red de raíces de SO(8): 24 vectores de norma 2, las «raíces». A₂ ⊗ D₄ tiene por base los 8
productos e_i ⊗ f_j, con producto escalar (e_i ⊗ f_j)·(e_k ⊗ f_l) = (e_i·e_k)(f_j·f_l).

**ω y los enteros de Eisenstein.** A₂ es el anillo ℤ[ω] = {a + bω}, con ω = e^{2πi/3}: multiplicar
por ω es girar 120°. Ese giro deja fijos 3 puntos del toro ℝ²/A₂, que forman el grupo A₂*/A₂ ≅ ℤ₃
(A₂* es la red dual: los vectores con producto entero con todo A₂). Son los «3 puntos fijos del plano
⅓» (R1260). Su generador es w = (2e₁ + e₂)/3, de norma ⅔. «ω ⊗ 1» es girar 120° el factor A₂ y dejar
D₄ quieto.

**El modelo quiral de Leech.** Es la cuerda heterótica de front-b-7/front-b-12: 6A a la izquierda,
el giro Z6-II a la derecha, y un plano F de Λ^g como espacio-tiempo. K = Λ ∩ F (rango 2) es la
parte de la red que se «abre» al espacio-tiempo. Hay dos clases de planos: la quiral (det 1728, 144
pares de vectores) y la no quiral (det 15552, 576 pares). Las 8 direcciones de Λ^g menos las 2 de F
dan 6 corrientes U(1)⁶ de gauge.

**Traslaciones y familias.** En el sector torcido θ^k los estados fundamentales vienen en D_k copias
(D₁ = 3 en la clase quiral). Una traslación T_δ multiplica un estado de momento p por e^{2πi δ·p}. Si
conmuta con θ actúa sobre esas copias como un elemento de un grupo de Heisenberg finito, y las
permuta sin dejar ninguna fija cuando no es central (R1311). Así es el ℤ₃ de familias de front-b-12:
T_w, con w en el plano A₂ derecho.

## 2. R1410: el centralizador completo de 6A en Co₀

**La pregunta.** front-b-13 (R1404) miró solo los 384 elementos «monomiales» de Co₀ que conmutan con
g (permutaciones de M24 con cambios de signo). Sobre Λ^g dan órdenes 1, 2 y 4, nunca el giro de
orden 3 ω ⊗ 1. Quedaba abierto si algún elemento no monomial lo da.

**Método.** Un elemento h de Co₀ que conmuta con g queda fijado por las imágenes de 10 vectores de
norma 4 cuyo ℤ[g]-generado es toda la red de Leech (comprobado: índice 1). Las imágenes deben ser
vectores de norma 4 con los mismos productos ⟨gʲ h vᵢ, h v_l⟩ = ⟨gʲ vᵢ, v_l⟩. Si además se impone la
proyección sobre Λ^g (h restringida a Λ^g = φ dada), la búsqueda es casi instantánea. Basta extender
7 generadores de O(Λ^g). Una de las extensiones se comprueba como matriz explícita: ortogonal,
conserva Leech y conmuta con g.

**Resultado** *(código, exacto)*. Las 6912 simetrías de A₂ ⊗ D₄ se extienden, y cada una de
exactamente 6 maneras: el núcleo (lo que actúa como identidad sobre Λ^g) es ⟨g⟩. Por tanto

  C_{Co₀}(6A)/⟨g⟩ ≅ O(A₂ ⊗ D₄),  |C_{Co₀}(6A)| = 6 · 6912 = 41472.

**El callejón sin salida de R1404 se cierra al revés:** ω ⊗ 1 sí viene de Co₀; el subgrupo
monomial era demasiado pequeño.

## 3. R1411: ω ⊗ 1 es la estructura compleja de Leech, pero gira el espacio-tiempo

Las 6 extensiones de ω ⊗ 1 son ĥ, ĥg, …, ĥg⁵. Sus formas («frame shapes», el análogo de la forma
de ciclos para matrices) salen del polinomio característico exacto:

| extensión | orden | forma | vectores fijos en ℝ²⁴ |
|---|---|---|---|
| 2 de ellas | 3 | 3¹²/1¹² | ninguno |
| 1 | 3 | 1⁶3⁶ | 12 dimensiones |
| 1 | 6 | 1²2²3²6² (otro 6A) | 8 dimensiones |
| 2 | 6 | 3⁴6⁴/1⁴2⁴ | ninguno |

Un elemento de orden 3 sin vectores fijos en las 24 dimensiones es una **estructura compleja** de la
red de Leech: con él, Leech es una red de dimensión compleja 12 sobre ℤ[ω] (el «Leech complejo»; su
grupo de simetrías es 6·Suz, según Conway–Sloane, SPLAG cap. 7, y Wilson, citado de memoria). Como
conmuta con 6A, **la red fija de 6A hereda esa estructura**: Λ^g = D₄ ⊗ ℤ[ω], D₄ con coeficientes
de Eisenstein. Esto es más que «A₂ ⊗ D₄»: el factor A₂ es el anillo ℤ[ω] de todo Leech.

**Pero no es una simetría de familias.** ω ⊗ 1 no deja fijo ningún vector de Λ^g, así que gira el
plano del espacio-tiempo (que está dentro de Λ^g). No es una simetría interna del modelo en 4D: es
más bien un giro de 120° del plano transverso combinado con algo interno. **Idea por comprobar:** si
se compensa con un giro de Lorentz de −120°, podría dar una simetría discreta de tipo R; no lo
calculamos.

**Qué puede permutar libremente 3 familias.** Sobre el módulo de 3 dimensiones de un grupo de
Heisenberg de orden 27, una simetría actúa a través de una matriz A de SL(2, 𝔽₃) más un elemento del
grupo. Calculamos todas: si A no fija ninguna recta de 𝔽₃², la traza al cuadrado es siempre 1 (nunca
cero: no permuta libremente). Solo si A fija una recta, o A = 1 (traslaciones), hay elementos de traza
cero. *(Código, `heisenberg_trace_table`.)* Las traslaciones son el caso más simple, y el que
realiza el ℤ₃ de familias.

## 4. R1412: el ℤ₃ de familias tiene un avatar izquierdo, y es w ⊗ α

**Pregunta 1 del encargo, segunda mitad.** ¿Tiene que ser de movimiento derecho el ℤ₃ de familias?
**No.** Buscamos traslaciones *puramente izquierdas* δ_L que conmuten con θ: (1 − g)δ_L ∈ Λ_g. Forman
un grupo de orden 1296 = 6⁴ (los «puntos fijos» de g en el toro ℝ¹⁶/Λ_g). En la clase quiral:

* sobre las redes de los sectores torcidos Γ₁, Γ₂, Γ₃ actúan a través de un ℤ₃, y **ese ℤ₃ contiene
  exactamente la acción de T_w**: 432 de las 1296 actúan igual que T_w;
* **exactamente una** (módulo Λ_g) es T_w salvo un giro de gauge: T_w = T_{δ_L} × e^{2πi f·Q}, con f en
  las direcciones fijas (las de U(1)⁶). Es decir, δ_w − δ_L está en Γ más el espacio fijo.

En la clase no quiral todas las traslaciones izquierdas actúan trivialmente (prueba lenta). *(Código,
exacto.)*

**Por qué pasa.** Es el pegado. Γ pega la parte izquierda L = Λ ∩ F^⊥ con la red derecha a través de
los grupos discriminantes. El vector derecho w tiene un compañero izquierdo ℓ con (ℓ; w) ∈ Γ, y una
traslación por un vector de Γ no hace nada. Así T_{(0; w)} = T_{(−ℓ; 0)}: la parte de ℓ en las
direcciones fijas es el giro de gauge, y la parte móvil es δ_L.

**Qué es δ_L dentro de Leech.** En Leech, δ_L ∈ Λ_g* se pega a una clase y del discriminante de
Λ^g = A₂ ⊗ D₄. Calculada en la base tensorial:

  y ≡ w ⊗ α  (mód A₂ ⊗ D₄),  q(y) = |w|² |α|² = ⅔ · 2 = 4/3 (mód 2),

con w el generador de A₂*/A₂ y α = f₁ **la raíz de D₄ que define el plano del espacio-tiempo**
(R1413: K = A₂ ⊗ α). En palabras de Eisenstein: y = α/(1 − ω) módulo ℤ[ω]α, la «⅓-torsión» de la
recta compleja del espacio-tiempo.

**Respuesta a la pregunta 1.** ω ⊗ 1 sí se extiende a Leech conmutando con g (R1410–R1411), pero no
es el ℤ₃ de familias. El ℤ₃ de familias es una traslación, y vive en la misma red: es la clase
w ⊗ α del discriminante de A₂ ⊗ D₄, vista desde la izquierda (δ_L) o desde la derecha (T_w). El
«objeto combinado izquierda-derecha» que proponía el encargo es simplemente Γ con su pegado. Y el
pegado identifica las dos mitades.

## 5. R1413: los planos quirales son las rectas complejas por una raíz

Escribimos los 720 pares de vectores de norma 4 de leech_plane (P5) en la base tensorial:

| clase | pares | planos de la forma A₂ ⊗ α (α raíz de D₄) | pares estables bajo ω ⊗ 1 |
|---|---|---|---|
| quiral (det 1728) | 144 | 144 (12 planos, uno por cada par ±α) | 144 |
| no quiral (det 15552) | 576 | 0 | 0 |

*(Código, exacto.)* La cuenta cuadra: D₄ tiene 24 raíces, 12 salvo signo. Cada plano A₂(2) tiene 6
vectores de norma 4 y 12 pares con producto ±2, y 12 · 12 = 144.

**Lo que queda dentro.** Si α es una raíz, las raíces de D₄ perpendiculares a ella son tres, β₁, β₂, β₃,
también perpendiculares entre sí (un «marco» de 4 raíces ortogonales). Entonces la red interna fija es

  Λ^g ∩ K^⊥ = A₂ ⊗ ⟨β₁, β₂, β₃⟩ = A₂(2) ⊕ A₂(2) ⊕ A₂(2),  det = 12³ = 1728.

Ese es el origen del número 1728 de la clase quiral. **Idea por comprobar:** los tres planos A₂ ⊗ βᵢ
deberían ser los tres planos del patrón (3,3,3) de las 27 cargas (z6ii-chirality); no lo comprobamos.

## 6. R1414: un solo enunciado, con la confianza de cada eslabón

**Enunciado (conjetura).** *La red fija de 6A en Leech es la red de Eisenstein D₄ ⊗ ℤ[ω], y el
espacio-tiempo es una recta compleja ℤ[ω]·α por una raíz α de D₄.*

| consecuencia | de dónde sale | confianza |
|---|---|---|
| D − 2 = 2 | una recta compleja tiene dimensión real 2 | código (R1413); el 2 de R1401 por otra vía |
| el 3 (D₁ = 3) | \|ℤ[ω]/(1 − ω)\| = \|A₂*/A₂\| = 3 puntos fijos | código (R1260, R1312) |
| quiralidad | rectas complejas por raíces = clase quiral (144 de 144, 0 de 576) | código, pero es una correlación entre dos clases, no un mecanismo |
| ℤ₃ de familias | w ⊗ α = α/(1 − ω): la torsión de la recta; T_w por el pegado | código (R1412) |
| ½ + ⅓ + ⅙ = 1 | **no sale**: sigue siendo la perfección de 6 (R1406), teorema en K3/ℤ₆ (R1230) | — |
| el giro derecho Z6-II | no sale de la red izquierda; es lo que permite el lema de §8 | código + teoremas estándar |

Comparado con R1407 (A₂ ⊗ D₄ + el módulo principal), este enunciado añade la quiralidad (como
correlación) y el ℤ₃ de familias, y los dos salen del mismo dato: elegir una raíz α.

## 7. R1415: la red fija de 8A

Tomamos un elemento de M24 de forma 1²2¹4¹8² (8A; encontrado con un paseo aleatorio, y comprobado que
conserva el código de Golay). Su red fija en Leech:

* rango 6, det 512 = 1²·2·4·8², discriminante ℤ₂ × ℤ₄ × ℤ₈²;
* serie theta 1 + 30q² + 56q³ + 66q⁴ + …;
* **8-modular** (√8 L* ≅ L), pero no 2-modular. 8 = 2³ no es libre de cuadrados: Γ₀(8) tiene 4
  puntas y solo 2 involuciones de Atkin–Lehner, así que los sectores de orden 2 y 4 no son duales del
  sector sin giro (contrasta con R1400 y R1403);
* 21 planos primitivos ⟨4⟩ ⊕ ⟨4⟩ (los únicos que admiten giros de orden 4 u 8, P4 de
  leech-spacetime-plane).

*(Código.)*

## 8. R1416: ningún giro derecho de orden 8 se pega a Leech

**Lema de pegado.** Sea F un plano del espacio fijo de cualquier g ∈ Co₀, K = Λ ∩ F, y M la red
derecha con giro θ. Entonces:

1. q_M = −q_K, así que M y K se pegan en una red par unimodular positiva de rango 8: **E₈**
   (gluing de Nikulin).
2. θ actúa trivialmente sobre A_M (P1 de leech-spacetime-plane), así que θ ⊕ 1_K es una simetría de E₈.
   Como O(E₈) = W(E₈) (el grupo de Weyl), θ ⊕ 1 es un elemento de W(E₈) que fija K punto a punto.
3. **Teorema de Steinberg:** el estabilizador punto a punto de un subespacio en un grupo de reflexiones
   finito está generado por las reflexiones que contiene. Así que θ ∈ W(R_M), con R_M las raíces de
   E₈ perpendiculares a K, es decir, las raíces de M.
4. θ no fija ningún vector de M, así que R_M tiene rango 6. Y det R_M = det M · [M : R_M]² ≥ det M =
   det K ≥ 12: una red binaria par sin raíces tiene det ≥ 12 (reducida, a ≥ 4 y |2b| ≤ a).

**Consecuencia** *(código, `rank6_root_systems`)*. De los sistemas de raíces de rango 6, solo
D₅ ⊕ A₁, D₆ y E₆ tienen un elemento con autovalor e^{2πi/8}, y sus determinantes son 8, 4 y 3, todos
menores que 12. **Ningún giro Z8-I ni Z8-II se puede pegar a ningún plano de Leech.** Comprobación
de coherencia: Z6-II pasa por R_M = A₂ ⊕ D₄ (det 12, el modelo que ya tenemos: Coxeter de A₂ por
Coxeter de D₄), y Z4 pasa por A₃ ⊕ A₃ o D₄ ⊕ 2A₁ (det 16 = det ⟨4⟩²).

*(Los pasos 1–3 usan teoremas estándar citados de memoria: Nikulin 1980; O(E₈) = W(E₈), Conway–Sloane;
Steinberg, en Humphreys, Reflection Groups and Coxeter Groups, §1.12. El código hace la enumeración.)*

## 9. R1417: con orden potencia de 2 no sale el 3, y 6A queda elegida por la física

**La cuenta.** Para un giro θ, det′(1 − θ) es el producto sobre los autovalores distintos de 1, y
vale ∏ Φ_n(1)^{mult}, con Φ_n el polinomio ciclotómico. Ejemplos: Φ₂(1) = 2, Φ₃(1) = 3, Φ₄(1) = 2,
Φ₆(1) = 1, Φ₈(1) = 2. En general Φ_n(1) = p si n = p^a y 1 si n tiene dos primos distintos. Para un
elemento de orden 8 todos los autovalores tienen orden 2, 4 u 8, así que det′(1 − θᵏ) es una potencia
de 2. Por ejemplo, 8A con Z8-I da 2¹¹, con Z8-II 2¹² y con Z4 2¹³. Para 6A la parte izquierda da
2⁴ · 3⁴: los 3 vienen de los autovalores de orden 3.

**Consecuencias.**

* La degeneración de Narain–Sarmadi–Vafa cumple D_k² = det′(1 − θᵏ)/|A(Γ^{θᵏ})|, así que D_k² divide
  a det′: **en 8A cada D_k es potencia de 2.** El 3 de las familias no puede salir de los puntos fijos.
* Las traslaciones que conmutan con θ actúan sobre los sectores torcidos a través de un grupo de
  orden que divide a det′, un 2-grupo: **no hay ℤ₃ de familias de tipo traslación.**
* Entre las clases con D = 4 hechas de 2 y 3 (6A y 8A, R1401), solo 6A tiene 3 | orden. **6A queda
  elegida por el 3**, un criterio físico, y no solo por ½ + ⅓ + ⅙ = 1.

*(Código + fórmula NSV.)* **No calculado:** si un modelo 8A | Z4 (el único giro de orden que divide a
8 que el lema de §8 permite) es quiral. El contador de quiralidad de front_b11 no se ha corrido para
8A porque no hemos construido ese modelo. Si es quiral, sus multiplicidades de puntos fijos serían
potencias de 2: un «mundo paralelo» sin el 3.

## Callejones sin salida

* **ω ⊗ 1 como ℤ₃ de familias: no.** Existe en Co₀ (R1410), pero gira el espacio-tiempo (R1411).
* **«El ℤ₃ de familias tiene que ser derecho»: falso.** Tiene un avatar izquierdo, igual salvo gauge
  (R1412).
* **8A con giro derecho de orden 8: imposible** (R1416). **8A con el 3: imposible** (R1417).
* **Mi primera lectura de la clase de familia** (y ≡ w ⊗ ρ con ρ = f₁ + f₂) era para una traslación
  izquierda que actúa igual en los sectores torcidos pero no es equivalente gauge. La equivalente gauge,
  que es única, da w ⊗ α. Lo dejamos escrito porque las dos actúan igual sobre las familias: lo que
  las distingue es su acción sobre el sector sin giro.

## Siguiente paso más prometedor

Probar el mecanismo de «recta compleja ⇒ quiral»: mostrar que si K = ℤ[ω]α, la ⅓-torsión w ⊗ α
de K se pega al A₂*/A₂ derecho y los puntos fijos del plano ⅓ sobreviven (el criterio de front-b-7).
Así la correlación de R1413 pasaría a teorema. Después, comprobar si los tres planos A₂ ⊗ βᵢ son los
del patrón (3,3,3) de las 27 cargas. Y buscar un giro de triality que permute β₁, β₂, β₃ y fije α (no comprobamos que
exista). Si existe, fija K punto a punto y se extiende a Leech (R1410), así que pasa a Γ con la
identidad a la derecha. Faltaría ver si conserva el desplazamiento h y cómo permuta esas cargas.

## Referencias

* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551
  (fórmula de degeneración).
* V. V. Nikulin, *Integral symmetric bilinear forms and some of their applications*, Math. USSR Izv.
  14 (1980) 103 (pegado de redes).
* J. E. Humphreys, *Reflection Groups and Coxeter Groups*, Cambridge 1990, §1.12 (teorema de
  Steinberg sobre estabilizadores; citado de memoria).
* J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups* (SPLAG), caps. 4, 7, 8
  (O(E₈) = W(E₈); la red de Leech compleja; citado de memoria).
* R. A. Wilson, *The complex Leech lattice and maximal subgroups of the Suzuki group*, J. Algebra 84
  (1983) 151 (6·Suz; citado de memoria, sin comprobar la página).
* Notas previas: front-b-7, front-b-11, front-b-12, front-b-13, leech-spacetime-plane,
  z6ii-chirality.
