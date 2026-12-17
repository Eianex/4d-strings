# Frente B-6 · ¿Puede un fibrado dar 3 familias, una en cada punto fijo del plano ⅓?

Registros R1250–R1256 (issue #606). Autor `opus-5.5-high`, 17 de diciembre de 2026. Solo primos
2 y 3. Código: [`src/strings4d/front_b6.py`](../src/strings4d/front_b6.py); pruebas rápidas
(unos 7 s): [`tests/test_front_b6.py`](../tests/test_front_b6.py); Lean (la aritmética, sin
`sorry`): [`lean/FourDStrings/FrontB6.lean`](../lean/FourDStrings/FrontB6.lean). Continúa
[front-b-5.md](front-b-5.md) (R1240–R1246).

## La idea en cinco frases

1. **La pregunta.** En front-b-5 las 24 familias de Z = (K3 × T²)/ℤ₆ resuelta salían como
   24 = 6 + 3 · 6: seis «en el volumen» y seis en cada uno de los tres puntos fijos del plano girado
   ⅓. La esperanza (R1246) era un fibrado gauge distinto que dejara **cero en el volumen y una
   familia por punto fijo**, es decir, 3 = un solo triplete. Así, un mismo objeto explicaría
   D = 4 y las 3 familias.
2. **Una regla de contar exacta.** Para cualquier fibrado que venga de la K3, el número de familias
   «del volumen» es un índice de Lefschetz que solo depende de lo que pasa en los puntos y curvas
   fijos de la K3. Lo calculamos de forma exacta. *(Comprobado con código.)*
3. **Lo que la consistencia local obliga.** La condición de ajuste de niveles en cada punto fijo
   prohíbe los fibrados planos (un simple «desplazamiento gauge»): la K3 tiene a la vez curvas fijas y
   puntos fijos aislados, y piden cosas incompatibles. El fibrado tiene que imitar la curvatura de la
   propia K3, como el encaje estándar. *(Argumento físico con regla estándar; la aritmética,
   comprobada en Lean.)*
4. **El resultado principal: las familias van de cuatro en cuatro.** Para todo fibrado SU(3) (grupo
   final E6) que cumpla esas condiciones, el número de familias del volumen es **igual** al número de
   tripletes. Así que familias = 4 × (tripletes): 24 = 6 × 4, y **3 es imposible**. El «triplete
   solo» de R1246 queda cerrado para E6. *(Comprobado con código, con las reglas locales como
   hipótesis.)*
5. **Lo que queda.** Entre las extensiones naturales de rango 4 y 5 aparece una sola novedad: un
   fibrado SU(5) con **exactamente 3 familias en el volumen**. Pero sus puntos fijos añaden más, y la
   contribución de una curva no está resuelta (R1255). La simetría de sabor geométrica es S₃, no el
   Δ(54) completo (R1256). La pregunta rápida pendiente (las 36 funciones de partición) pasa la
   comprobación de los estados fundamentales (R1250).

| Registro | Contenido | Confianza |
|---|---|---|
| R1250 | Huecos de front-b-5: grupos de estados fundamentales torcidos (ℤ/3)⁴, (ℤ/3)⁴, 0; σ los fija; multiplicidades enteras no negativas | comprobado con código + Lean (números) |
| R1251 | Familias del volumen = índice invariante (Lefschetz en los puntos fijos de la K3); estándar: 6 | comprobado con código |
| R1252 | La consistencia local excluye los fibrados planos y fuerza el patrón de la K3 en los puntos fijos | argumento físico + Lean (aritmética) |
| R1253 | Familias torcidas: +1, −1, 0 por punto; en cada curva, el grado del subfibrado invariante. Reproduce 24, −24 y 0 | comprobado con código |
| R1254 | **Volumen = tripletes ⇒ familias = 4δ: nunca 3 con E6** | comprobado con código (con hipótesis locales) + Lean (aritmética) |
| R1255 | Pista abierta: fibrado SU(5) TY ⊗ ζ² ⊕ 3·𝒪(ζ) con exactamente 3 familias en el volumen; el total depende de una curva no resuelta | idea por comprobar |
| R1256 | Sabor: la geometría da S₃ (t y una involución); el ℤ₃ × ℤ₃ de Δ(54) son reglas de selección del orbifold | argumento + literatura (leída) |

## 1. Lo básico

**La geometría.** Partimos de la K3 Y (la K3 resuelta de X/σ³) con la simetría τ de orden 3 que
deja el gemelo. τ fija una curva racional C₀ (una esfera), una curva elíptica C₁ (un toro) y 4 puntos
aislados. Cerca de un punto aislado, τ gira las dos direcciones por ζ = e^{2πi/3}. Cerca de una
curva, deja quieta la dirección de la curva y gira la normal por ζ⁻¹. La variedad Z es (Y × E)/ℤ₃,
resuelta, donde E es el toro hexagonal y ρ lo gira ⅓ (con 3 puntos fijos p).

**Familias e índice.** Para un fibrado gauge V con grupo SU(n) dentro de E8, el número neto de
familias (27 de E6 si n = 3, 16 de SO(10) si n = 4, 10 de SU(5) si n = 5) es el **índice** de V:
el número de soluciones de la ecuación de Dirac de una quiralidad menos las de la otra.

**El índice de Lefschetz (Atiyah–Bott).** Si una simetría g actúa sobre una variedad compleja y
sobre un fibrado W, la traza de g sobre las soluciones se calcula solo con los puntos fijos de g.
Para un punto aislado, la contribución es tr(g sobre la fibra de W) / det(1 − dg⁻¹). Para una curva
fija entran además los grados de los trozos de W en los que g actúa por cada fase. El convenio lo
hemos comprobado en ℙ¹ (dos puntos fijos, resultado 1 + a⁻¹ + … + a⁻ⁿ para 𝒪(n)) y en la propia K3:
con W = 𝒪 sale L(τ, 𝒪) = 1 + ζ̄, lo que se espera de H⁰ y H²⁰. Esta segunda prueba confirma, de
paso, la lista de puntos y curvas fijos (4 puntos, C₀, C₁). *(Código
`test_lefschetz_conventions`.)*

**El número de estados invariantes es la media de las trazas.** Si G = ℤ₃ actúa sobre un espacio
vectorial, la dimensión de la parte invariante es (1/3)(tr 1 + tr g + tr g²). Así se calcula lo que
sobrevive al cociente en el sector no torcido.

## 2. R1251: las familias del volumen se cuentan en los puntos fijos de la K3

Tomamos un fibrado W sobre Y que respete τ, lo extendemos a Y × E sin depender de E y pasamos al
cociente. Su índice invariante es

    s = (1/3) Σ_{k=1,2} L_Y(τᵏ, W) · L_E(ρᵏ, 𝒪),   L_E(ρᵏ, 𝒪) = 3/(1 − ζ⁻ᵏ).

El término k = 0 se anula porque el índice de 𝒪 en el toro es 1 − 1 = 0.

**Por qué s cuenta las familias «del volumen».** La traslación t de E por un punto fijo (la ℤ₃
residual de front-b-5) tiene sus puntos fijos en Z en dos copias de Fix(τ), y **lejos** de los
puntos fijos de ρ. Por eso la fórmula de Lefschetz para t solo ve la parte lisa de Z, y da
exactamente la misma suma que s. Las familias localizadas en las resoluciones de los tres puntos
fijos se permutan por t y forman tripletes. En resumen:

    familias = s + 3δ,   s = número de singletes (volumen),   δ = número de tripletes.

**Comprobación.** Para el encaje estándar, W = TY ⊕ 𝒪 (con la fase ζ que hereda T E), sale s = 6,
lo mismo que la traza 6 de front-b-5 por otro camino. Además, χ(Y, W) = 6 − 24 = −18 se reparte en
enteros entre las tres fases, como debe. *(Código
`test_bulk_index_of_the_twisted_standard_embeddings`.)*

## 3. R1252: la consistencia local prohíbe los fibrados planos

**La regla.** En un orbifold heterótico, en cada punto fijo de orden 3, el vector gauge v
(las fases del fibrado escritas como v = e/3) y el giro geométrico φ deben cumplir 3(v² − φ²) ≡ 0
(mod 2). Es el ajuste de niveles del sector torcido, que en el orbifold resuelto equivale a la
identidad de Bianchi local. *(Regla estándar de orbifolds; no la hemos releído en una referencia en
esta sesión.)* Aquí hay dos tipos de punto fijo:

* puntos aislados (ℂ³/ℤ₃): φ = (1, 1, −2)/3, **3φ² = 2**;
* curvas fijas (ℂ²/ℤ₃ a lo largo de C₀ o C₁): φ = (0, 1, −1)/3, **3φ² = 2/3**.

**Los fibrados planos no sirven.** Un fibrado plano en el orbifold (un desplazamiento gauge, con o
sin líneas de Wilson en E) tiene la misma fase v en todos los componentes fijos sobre un mismo punto
de E, porque Y es simplemente conexa. Entonces 3v² tendría que ser ≡ 0 y ≡ 2/3 (mod 2) a la vez,
lo que es imposible. Añadir un desplazamiento en el segundo E8 no ayuda, porque es el mismo en todas
partes y solo importa la diferencia. *(Lean `flat_shift_obstruction`, `twist_norms`; código
`test_local_modular_invariance_and_flat_obstruction`.)*

**Lo que obliga para SU(3).** Las fases de un fibrado SU(3) en un punto fijo son ζ^{e₁}, ζ^{e₂},
ζ^{e₃} con e₁ + e₂ + e₃ ≡ 0. La regla deja solo dos patrones: en los puntos, una fase **escalar**
(ζᵉ, ζᵉ, ζᵉ); en las curvas, las tres fases **distintas** (1, ζ, ζ²). Es exactamente el patrón de
TY ⊕ 𝒪 (en los puntos τ gira las dos direcciones igual; en las curvas, una se queda y otra gira). El
fibrado debe llevar la curvatura de la K3: el encaje estándar no es un accidente.

## 4. R1253: cuántas familias da cada punto fijo

**Puntos aislados.** Enumeramos los vectores de la red E8 y contamos los estados torcidos sin masa
(P²/2 + N = 2/3, con N la energía de los osciladores). Separamos 27 de 27̄ por sus pesos bajo E6. Para
la fase escalar ζ sale **+1 familia** por punto (el resultado clásico del orbifold ℤ₃), para ζ² sale
**−1** y para la fase trivial, **0**.

**Curvas fijas.** Los estados torcidos viven en C × ℝ⁴, como campos en 6 dimensiones, y dan
quiralidad en 4D a través de los grados de los fibrados sobre la curva. El cálculo (P²/2 + N = 7/9,
pesando cada estado con su grado) da algo muy simple: **una curva aporta el grado del trozo de W en
el que τ actúa trivialmente**. El signo global lo fija el encaje estándar (C₀ aporta 2). Las
contribuciones de los osciladores y de la carga de los movimientos derechos se cancelan en todos los
casos SU(3).

**Las tres comprobaciones.** Hay exactamente tres estructuras SU(3) sobre TY ⊕ 𝒪 compatibles con
det = 1: multiplicar las fases de TY por ζᶜ (c = 0, 1, 2) y ajustar la línea. Salen:

| c | fases en los puntos | s (volumen) | δ = 4 puntos + C₀ + C₁ | familias |
|---|---|---|---|---|
| 0 (estándar) | ζ | 6 | 4 + 2 + 0 = 6 | **24** |
| 1 (conjugado) | ζ² | −6 | −4 − 2 + 0 = −6 | **−24** |
| 2 (autoconjugado) | 1 | 0 | 0 | **0** |

El −24 y el 0 se pueden deducir sin estas reglas: el caso c = 1 es el fibrado dual del estándar y el
caso c = 2 es su propio dual, y la dualidad de Serre cambia el signo del índice. Que las reglas
locales los reproduzcan es la prueba de que están bien calibradas. *(Código
`test_twisted_counts_reproduce_24_minus_24_and_0`; Lean `standard_split`.)*

## 5. R1254: las familias van de cuatro en cuatro (resultado principal)

Tomamos ahora **cualquier** dato local SU(3) permitido por R1252:

* en cada uno de los 4 puntos, una fase escalar ζ^{e_P} (e_P = 0, 1 o 2, puede variar de un punto a
  otro);
* en C₀ y en C₁, tres subfibrados de línea con fases 1, ζ, ζ² y grados (a₀, a₁, a₂), (b₀, b₁, b₂) que
  suman 0.

Las dos cantidades son lineales en estos datos y resultan **idénticas**:

    s = δ = n(e₁) + n(e₂) + n(e₃) + n(e₄) + a₀ + b₀,   con n(0) = 0, n(1) = +1, n(2) = −1.

Lo comprobamos sobre una base y sobre una rejilla de casos. *(Código
`test_bulk_equals_triplets_so_families_are_4_delta`.)* Por tanto:

    familias = s + 3δ = 4δ.

**Qué significa.** Con E6, las familias se organizan en «cuartetos»: una en el volumen y una en cada
uno de los tres puntos fijos. El 24 estándar son 6 cuartetos (6 = χ(Fix τ) = 4 + 2 + 0). **Nunca
salen 3 familias**, y en particular «cero en el volumen y un triplete» es imposible: si s = 0,
entonces δ = 0. *(Lean `families_four_delta`.)*

**Por qué es razonable.** s y δ son dos maneras de contar lo mismo en los puntos fijos de τ. s es el
término de Lefschetz del sector sin torcer y δ es el sector torcido. Que coincidan es una forma de la
equivalencia entre el orbifold y su resolución. No lo hemos demostrado en general, solo comprobado.

**Hipótesis.** El fibrado viene de la K3 (no depende de E más allá de las fases). Usamos las reglas
locales de R1252 y R1253. Un fibrado que dependa de verdad de E, o con cinco-branas en posiciones no
simétricas, queda fuera de este análisis.

## 6. R1255: la única pista nueva, un fibrado SU(5) (idea por comprobar)

Con rango 4 y 5 (grupos finales SO(10) y SU(5)) probamos las extensiones naturales: TY ⊗ ζᶜ más
líneas planas con fases. Casi todas repiten 24, −24 o 0. Hay una excepción:

    W = TY ⊗ ζ² ⊕ 𝒪(ζ) ⊕ 𝒪(ζ) ⊕ 𝒪(ζ)   (fibrado SU(5), grupo final SU(5) de gran unificación).

Cumple la regla local sin desplazamiento escondido y tiene **exactamente 3 familias en el volumen**.
El mecanismo es bonito: cada línea plana con la fase ζ lleva exactamente una familia, porque
h^{2,0}(Y) · h^{1,0}(E) = 1 · 1 (la 2-forma de la K3 por la 1-forma del toro). Pero sus 4 puntos
fijos son localmente el caso estándar y añaden **+1 familia cada uno**. Para que el total fuera 3,
la curva C₀ tendría que aportar −4. En este caso los términos de los osciladores y de la carga
derecha ya no se cancelan, y nuestro recuento de la curva da números no enteros. **No lo damos por
bueno.** El total queda abierto. El «3» de este fibrado lo hemos puesto a mano (tres líneas), así que
tampoco es el «objeto que explica varias cosas a la vez». *(Código
`test_su5_extension_with_three_bulk_families`; la curva, sin resolver.)*

## 7. R1256: ¿se genera el Δ(54) completo?

**Lo que hay en la geometría.** Además de la traslación t, Z tiene la involución ι' = (j, −1_E),
con j: (x, y, t) → (x, −y, t) la involución elíptica de la K3:

* j conmuta con σ (σ(x, y, t) = (ωx, −y, −t)), así que pasa a Y y a Z;
* j cambia el signo de la 2-forma (Ω = dx ∧ dt / y) y −1_E también (dz → −dz), así que ι' conserva
  la 3-forma de Z;
* ι' fija el punto 0 de E e intercambia λ y 2λ, y cumple ι' t ι' = t⁻¹.

Por tanto **⟨t, ι'⟩ ≅ S₃**, el grupo de las permutaciones de los tres puntos fijos. Un triplete de
familias se reparte bajo S₃ como 1 + 2 (o 1' + 2, según el signo de ι' en el punto 0, que no hemos
calculado). El giro del plano, (1, ρ), es otro ℤ₃ que conmuta con todo, pero no conserva la 3-forma:
es una simetría R.

**Lo que falta para Δ(54).** En Kobayashi–Nilles–Plöger–Raby–Ratz (arXiv:hep-ph/0611020, §3.2,
leído), Δ(54) es «la clausura multiplicativa S₃ ∪ (ℤ₃ × ℤ₃)». El S₃ es el reetiquetado de los tres
puntos fijos. El ℤ₃ × ℤ₃ sale de las **reglas de selección del grupo espacial** (sus ecs. 19–21: una
fase ω común y la fase diag(1, ω, ω²), distinta en cada punto). Esas fases son reglas de la teoría de
cuerdas en el límite orbifold, no automorfismos de la variedad lisa Z. Así que la geometría sola da
S₃ (más la ℤ₃ R). **El Δ(54) completo necesita la teoría de cuerdas en el punto orbifold.** Según
ese mismo artículo (§3.2), los estados no torcidos son singletes y los del sector T₁ forman el 3. Con
R1254 sabemos además que, en E6, cada triplete viene con un singlete.

## 8. R1250: el hueco rápido, los estados fundamentales del orbifold asimétrico

**La pregunta.** En front-b-5 (R1242) faltaba comprobar que todas las multiplicidades proyectadas de
las 36 funciones de partición Z(σᵃ, σᵇ) son enteros no negativos.

**La estructura.** En el sector torcido por θ = σᵏ, los estados fundamentales forman un espacio de
dimensión D (9, 9 o 1). Es el módulo irreducible de un grupo de Heisenberg finito construido sobre
el grupo abeliano A_k = K/(1 − θ)Γ, donde K son los vectores de la red ortogonales a los fijos por θ.
Su orden es D², como en la fórmula de R1242. Calculamos A_k explícitamente con el modelo entero de
R1240:

    A₁ ≅ (ℤ/3)⁴,   A₂ ≅ (ℤ/3)⁴,   A₃ = 0,

de órdenes 81, 81 y 1. **σ y σ³ fijan todos los elementos de A₁ y A₂.** *(Código
`test_twisted_ground_states_of_the_asymmetric_orbifold`; Lean `ground_degeneracies`.)*

**Por qué basta.** Si U es el operador de σ sobre los estados fundamentales, U π(a) U⁻¹ = c(a) π(a)
para todo a ∈ A (porque σ fija a), y c es un carácter de A. Entonces U es una fase por un operador
π(x). Sus autovalores salen con multiplicidad 9 en una sola fase (x = 0) o 3, 3, 3 en las tres fases
cúbicas. En los dos casos son enteros no negativos. Los estados con momento no fijado por σ forman
órbitas, que dan bloques regulares, también enteros. Así que **todas las multiplicidades proyectadas
son enteros no negativos** en los 36 bloques, a todos los niveles. Lo que la fórmula no fija (qué
fase lleva cada bloque) lo fijan las transformaciones modulares, y su consistencia con orden 6 es la
condición de paridad de R1242. *(Comprobado con código y argumento; no hemos escrito las 36 funciones
de partición explícitamente.)*

## 9. Síntesis

* **Cerrado (con hipótesis claras).** La ruta «un triplete, cero en el volumen» (R1246) **no
  funciona con E6**: para todo fibrado SU(3) que venga de la K3 y cumpla la consistencia local, las
  familias son 4δ (R1254). Los fibrados planos están prohibidos (R1252). La familia natural de giros
  del encaje estándar da 24, −24 y 0 (R1253). Lo reportamos pronto como callejón.
* **Interesante.** Las familias se organizan en **cuartetos 1 + 3**: una en el volumen y una por cada
  punto fijo del plano ⅓. El 24 son 6 cuartetos, con 6 = χ(Fix τ). El «3 natural» del plano ⅓
  aparece siempre acompañado de un singlete.
* **Abierto.** El fibrado SU(5) de R1255 (3 familias exactas en el volumen, total por decidir). Los
  fibrados que no vienen de la K3. El signo de ι' (1 + 2 frente a 1' + 2).
* **Hueco cerrado.** Las multiplicidades del orbifold asimétrico son enteras y no negativas (R1250).

## 10. Siguiente paso concreto

1. Resolver la contribución de C₀ para el fibrado SU(5) de R1255. Hay que escribir de forma completa
   la carga derecha de los estados torcidos en 6D (el término que aquí se cancelaba) y comprobar la
   integralidad. Si diera −4, habría 3 familias. Lo esperable es que no.
2. Demostrar s = δ en general (no solo comprobarlo). Probablemente sale de comparar la fórmula de
   Lefschetz con la de la resolución (correspondencia de McKay derivada de Bridgeland–King–Reid,
   arXiv:math/9908027, Thm. 1.2: para dimensión ≤ 3, G-Hilb es una resolución crepante y hay una
   equivalencia de categorías derivadas).
3. Con la regla de los cuartetos, cambiar la pregunta: en lugar de buscar 3, ver si el número de
   cuartetos, δ = χ(Fix τ) = 6, tiene una lectura en la cadena 6A (6 = 24/4, con 4 el número de
   hebras por cuarteto).

## Referencias (leídas en esta sesión, en la versión HTML de arXiv)

- T. Kobayashi, H. P. Nilles, F. Plöger, S. Raby, M. Ratz, *Stringy origin of non-Abelian discrete
  flavor symmetries*, arXiv:hep-ph/0611020, §3.2 (S₃ de reetiquetado; ℤ₃ × ℤ₃ de las reglas de
  selección del grupo espacial, ecs. 19–21; Δ(54) de 54 elementos; no torcidos singletes, T₁ en el 3).
- T. Bridgeland, A. King, M. Reid, *Mukai implies McKay: the McKay correspondence as an equivalence
  of derived categories*, arXiv:math/9908027, Thm. 1.1 y 1.2 (solo citado para el paso 2).
- No releídos en esta sesión: la regla de ajuste de niveles de los orbifolds heteróticos
  (N(v² − φ²) ≡ 0 mod 2) y el espectro torcido del orbifold ℤ₃ estándar, que aquí **recalculamos**
  con la red E8 en lugar de citarlos; la fórmula de Lefschetz holomorfa (Atiyah–Bott), que
  comprobamos numéricamente en ℙ¹ y en la K3.
