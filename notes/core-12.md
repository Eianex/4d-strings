# R315–R319 · El modelo 6A × Z6-II: su marco de Gepner y su espectro sin masa en 4D

Registros R315–R319. Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[core-10.md](core-10.md) (R303–R308) y [core-9.md](core-9.md) (R302). Usa los métodos de
[rootless-spectrum.md](rootless-spectrum.md) (R195) adaptados a N = 1. Solo usamos los primos
2 y 3. Código: [`src/strings4d/core_twelve.py`](../src/strings4d/core_twelve.py); pruebas:
[`tests/test_core_twelve.py`](../tests/test_core_twelve.py) (7 pruebas, unos 80 s).

## Respuesta corta

1. **El levantamiento a la cubierta no es una propiedad del modelo, sino del marco de Gepner**
   (R315, R316). En el punto de Gepner, el giro de la red actúa sobre el A2(−1) de cada plano
   derecho como una rotación de 1/6, 1/3 y 1/2. Cada uno de los 27 levantamientos de un plano
   (R303) actúa sobre los campos físicos del toro como «rotación × traslación». Una rotación sin
   vectores fijos es conjugada a cualquier «rotación × traslación» mediante una traslación
   derecha e^{2πi b·p_R}, y esa traslación es una simetría de toda la teoría heterótica. Así que
   los 27³ levantamientos dan el mismo modelo. Pero L se cumple en unos (1458 de 19683) y falla en
   otros. **L depende del marco. Lo que depende del modelo es T (los ángulos).** Con esto se
   cierra la salvedad de R206/R307: en los 11 modelos Z6-II con punto de Gepner, «L se cumple en
   algún marco» equivale a T, y «L se cumple en todo marco» es falso. Lo mismo pasa en
   1¹2⁷3⁻³6³ y 1⁷2⁻⁵3⁻⁵6⁷.
2. **Espectro en un punto genérico** (R317): N = 1 con **gauge U(1)⁶** y **196 multipletes
   quirales**: 10 sin torcer (neutros), 64 de θ, 90 de θ² ⊕ θ⁴ y 32 de θ³. El espectro es
   **vectorial** bajo U(1)⁶: cada carga q aparece tantas veces como −q. Por eso Tr Q = 0 y
   Tr Q_aQ_bQ_c = 0: no hay U(1) anómalo y no hace falta Green–Schwarz. **Número neto de
   familias: cero.**
3. **Punto de Gepner: el grupo gauge crece** (R318). La red izquierda pasa de rango 6 (B1, sin
   raíces) a rango 22 (det 27), con raíces E6 + D7 + E7. La parte invariante bajo el giro es
   **su(4)² ⊕ sp(6) ⊕ sp(4) ⊕ su(2)² ⊕ u(1)⁵** (dimensión 72, rango 18).
4. **Materia en el punto de Gepner** (R319): 72 vectoriales y 434 quirales (136 sin torcer, 64
   de θ, 90 de θ² ⊕ θ⁴ y 144 de θ³). **El sector sin torcer es quiral** bajo el nuevo grupo: sus
   pesos no son simétricos bajo w → −w. Las representaciones de los sectores torcidos bajo el
   grupo ampliado **no están calculadas**. Por eso la cancelación de anomalías y el número de
   familias en el punto de Gepner quedan abiertos.

| Registro | Contenido | Confianza |
|---|---|---|
| R315 | En el punto de Gepner, g gira el A2(−1) de B6, B3 y B2 con órdenes 6, 3 y 2 (trazas 1, −1, −2), en 6A, 1¹2⁷3⁻³6³ y 1⁷2⁻⁵3⁻⁵6⁷ | comprobado por código (exacto) |
| R316 | Los 27 levantamientos de cada plano son «rotación × traslación» sobre los campos físicos (9 clases de traslación, J trivial), y una traslación derecha (simetría del modelo) los conjuga a todos. L depende del marco y T del modelo | comprobado por código (acción sobre las corrientes) + argumento físico (conjugación por traslaciones) |
| R317 | Punto genérico: U(1)⁶, 196 quirales (10 + 64 + 90 + 32), espectro vectorial, sin anomalías U(1), cero familias netas | comprobado por código (exacto en las cargas; trazas en coma flotante redondeadas a enteros) |
| R318 | Punto de Gepner: raíces E6 + D7 + E7 en Γ_L; álgebra gauge su(4)² ⊕ sp(6) ⊕ sp(4) ⊕ su(2)² ⊕ u(1)⁵ | comprobado por código (numérico, tolerancia 10⁻⁶ sobre un álgebra exacta) |
| R319 | Punto de Gepner: 72 vectoriales y 434 quirales; sector sin torcer quiral bajo g0; representaciones torcidas abiertas | comprobado por código (recuentos); abierto (representaciones) |

## 1. Lo básico

**El modelo.** Es el de R302 para la forma 6A = 1²2²3²6². Es una cuerda heterótica en el cono de
luz sobre una red Γ^{22,6} par y autodual: 22 direcciones izquierdas internas y 6 derechas. El
giro g tiene orden 6 y la red se parte en cuatro bloques. En B1 = A2(2) ⊕ D4(3), g = 1; es
puramente izquierdo y no tiene raíces (vectores de norma 2). En B2, g = −1; en B3, ω = e^{2πi/3};
en B6, ζ₆ = e^{2πi/6}. Cada uno de B2, B3 y B6 lleva un plano derecho, girado 1/2, 1/3 y 1/6 de
vuelta: es el giro Z6-II, v = (1/6, 1/3, −1/2). La suma 1/6 + 1/3 − 1/2 = 0 conserva una
supersimetría de 4D (N = 1).

**Punto genérico y punto de Gepner.** Los planos derechos se pueden mover (son módulos). En un
punto genérico, ningún vector de la red fuera de B1 es puramente izquierdo. En el punto de
Gepner, cada plano derecho está generado por un A2(−1): seis vectores de norma −2, que dan las
corrientes SU(3)₁ del toro hexagonal (R307).

**Sectores y degeneraciones.** El sector θ^k es el torcido por g^k (k = 0, …, 5). Su estado
fundamental se repite D_k veces, con D = (2, 3, 8, 3, 2) (degeneraciones NSV, R302).

## 2. R315–R316: qué levantamiento es g

**Lo que hace la red (R315).** En cada bloque derecho buscamos un A2(−1) (`a2_in_block`) y leemos
la matriz de g sobre él. En B6 es [[1, 1], [−1, 0]], de orden 6 y traza 1 = 2 cos 60°. En B3 es
[[0, 1], [−1, −1]], de orden 3 y traza −1. En B2 es −1. El A2(−1) es estable en los tres casos.
Lo mismo vale para 1¹2⁷3⁻³6³ y 1⁷2⁻⁵3⁻⁵6⁷.

**Lo que hacen los levantamientos (R316).** En la cubierta (1)³ de un plano, un levantamiento es
k: x_i → ω^{n_i} x_{P(i)}, con det k = signo(P)·ω^{Σn} = e^{2πit}. Los campos físicos del toro se
escriben con cargas m ∈ ℤ³: el fermión ψ = (1, 1, 1); las raíces de SU(3)₁,
β_i = 3e_i − (1, 1, 1), con β₁ + β₂ + β₃ = 0; y los pesos del 3 y del 3̄, e_i − e_j. El
supercampo es G⁺ = ψ·X_G, con X_G = E_{β₁} + E_{β₂} + E_{β₃}, que es la corriente ∂X̄ del toro.
El código comprueba para los 27 levantamientos de cada ángulo (`lift_survey`):

* k multiplica las tres raíces β_i por **la misma** fase ω^{−Σn} y las permuta con P. Por tanto
  escala X_G: es una **rotación** del toro.
* Los levantamientos con el mismo ángulo solo difieren en cómo actúan sobre los pesos del 3 y
  del 3̄. Hay 9 clases (traslaciones de orden 3); J = (1, 1, 1) es trivial en los campos físicos.

**El paso clave (argumento físico).** Sea R la rotación del plano y T_a la traslación por a. Si
R no tiene vectores fijos, 1 − R es invertible sobre ℝ: det(1 − R) = |1 − e^{2πit}|², que vale 1,
3 y 4 para t = 1/6, 1/3 y 1/2. Entonces, con b = (1 − R)⁻¹a, T_b (T_a R) T_b⁻¹ = R. La traslación
T_b = e^{2πi b·p_R} solo actúa sobre los momentos derechos y es un automorfismo de toda la teoría
de la red. Así que el orbifold por T_a R es el mismo modelo que el orbifold por R. Para t = 1/6 y
1/2, b es otra vez de orden 3: la conjugación cabe dentro del grupo de la cubierta. Para
t = 1/3, en cambio, b puede ser de orden 9, y hace falta una traslación continua.

**Consecuencia.** Los 19683 levantamientos de Z6-II describen el mismo modelo en marcos de
Gepner distintos (el origen de cada toro respecto a los puntos fijos de g). L se cumple en 1458
y falla en el resto (R304), así que **L es una propiedad del marco, no del modelo**. Lo que el
modelo fija son los ángulos, es decir **T**. Para los 11 modelos con punto de Gepner (R307):
existe un marco con L (porque 1458 > 0), pero L no vale en todo marco. Con esto, el selector L de
R304 queda reducido a T (R305): «un plano por miembro del trío» es la condición de que los
ángulos sean 1/6, 1/3 y 1/2, y nada más.

Confianza: la acción sobre las corrientes, **comprobado por código**. La conjugación por
traslaciones derechas es **argumento físico** (estándar: un desplazamiento en direcciones sin
vectores fijos se puede quitar por conjugación). Lo que no está hecho: los signos de cociclo de
los operadores de vértice en la base φ. No afectan al argumento, porque G⁺ invariante fija la
fase de X_G.

## 3. R317: el espectro en un punto genérico

**Método.** Es el de R195, pero separando cada término sin masa por su momento p ∈ B1* (la carga
bajo U(1)⁶) y por su peso derecho r de SO(8) (r₀ es la helicidad en el sector R). Así se pueden
contar quiralidades.

* Z(k, l) = Tr_{H_k} g^l q^{L₀} q̄^{L̄₀}, con mcd(k, l, 6) = 1, sale de Z(0, 1) o de Z(0, 5) con
  una palabra en S y T. El retículo invariante B1 se trata con la representación de Weil, como
  producto tensorial de A2(2) (12 clases) y D4(3) (324 clases).
* **Dos correcciones respecto a R195**, invisibles allí porque el giro del T⁴ es simétrico bajo
  v → −v. (a) Los derechos son funciones de t = −τ̄, así que en Z(0, l) llevan la
  característica b = −lv. (b) Con t, S solo es coherente a través de ϑ[−a, −b] = ϑ[a, b], y cada
  S invierte el signo guardado. Por eso hay que orientar los pesos de cada traza
  (`orientation`). Con las dos correcciones, **todas las trazas son independientes de la
  palabra** (diferencias < 10⁻¹², hasta tres palabras por (k, l)). Sin ellas, palabras distintas
  daban resultados distintos.
* Z(k, 0) para k = 2, 3, 4 (el recuento sin proyectar N₀) se cuenta directamente: D_k × momentos
  del sector con parte derecha nula × espacio de Fock izquierdo × pesos derechos r = q + kv (q
  con suma impar, en la clase NS o R). **Comprobación:** el recuento directo de θ y de θ⁵ coincide
  término a término con Z(1, 0) y Z(5, 0).
* Proyección: invariantes = (1/6) Σ_l Z(k, l), con Z(k, l) = N₀ si mcd(k, l) > 1 (g^k = 1 sobre los
  estados sin masa). Todos los cocientes salen enteros, y se cumplen las relaciones
  Z(k, l) = Z(k, l + k).
* Ningún carácter de g^k sobre el retículo fijo es no trivial (`StandardLift.power_character`),
  así que los momentos de los sectores torcidos no llevan desplazamiento.

**Resultado** (fermiones de helicidad −1/2, uno por multiplete quiral):

| sector | multipletes quirales | cargas |
|---|---|---|
| sin torcer | 10 (2 + 4 + 4: osciladores de B6, B3 y B2 con ψ¹, ψ² y ψ³) | neutros |
| θ (y su conjugado θ⁵) | 64 = 2 × 32 (30 momentos de B1* con p²/2 = 1/6, más 2 osciladores con p = 0) | p ∈ B1* |
| θ² ⊕ θ⁴ | 90 (32 de θ² y 58 de θ⁴) | 25 momentos |
| θ³ | 32 | 7 momentos |
| **total** | **196** | |

Vectoriales: 6, de U(1)⁶ (los osciladores de B1), más la gravedad y el dilatón. **El espectro es
vectorial bajo U(1)⁶**: el multiconjunto de cargas de los fermiones izquierdos es simétrico
bajo q → −q. Así Tr Q_a = 0 y Tr Q_aQ_bQ_c = 0 exactamente: no hay U(1) anómalo y Green–Schwarz
no hace falta. La razón física, como **idea por comprobar**: la isometría −1 de la red conmuta con
g. Su levantamiento manda cada fermión izquierdo de carga q a otro fermión izquierdo de carga −q,
porque sobre los derechos es una rotación de π en los tres planos y no cambia la helicidad 4D.
**Número neto de familias en el punto genérico: cero.**

## 4. R318: el grupo gauge en el punto de Gepner

En el punto de Gepner la red izquierda es Γ_L = Γ ∩ (A2(−1)³)^⊥. Tiene rango 22, det 27 y 282
raíces: **E6 (72) + D7 (84) + E7 (126)**, más dos U(1). Construimos el álgebra de corrientes
(Cartan de 22 dimensiones más los e^α, con el cociclo de `lattice_lift.StandardLift`) y σ = el
levantamiento estándar de g. Comprobamos que σ es un automorfismo (error 2·10⁻¹²) de orden 6. El
álgebra invariante g0 tiene dimensión 72 y rango 18. Agrupamos sus raíces por componentes
simples y medimos su longitud con la forma traza (pseudoinversa, porque g_L tiene centro):

| componente | raíces | rango | raíces largas | tipo |
|---|---|---|---|---|
| 1, 2 | 2 | 1 | 2 | su(2), su(2) |
| 3 | 8 | 2 | 4 | sp(4) ≅ so(5) |
| 4, 5 | 12 | 3 | 12 | su(4), su(4) |
| 6 | 18 | 3 | 6 | sp(6) |

Además hay u(1)⁵. Comprobación: 3 + 3 + 10 + 15 + 15 + 21 + 5 = 72. El rango (18) es mucho mayor
que el de la parte fija del Cartan de la red (6): σ es en gran parte un automorfismo interno de
E6, D7 y E7. Las raíces largas tienen la longitud de las raíces de E6/D7 (forma traza 1/12) o de
E7 (1/18). Eso sugiere nivel 1 para todos los factores, pero los niveles **no están
comprobados**.

## 5. R319: la materia en el punto de Gepner

* **Sin torcer:** 72 vectoriales y 32 + 64 + 40 = 136 quirales (los autoespacios de σ con
  autovalor e^{2πiv_j}, con ψ^j). Con pesos bajo un elemento genérico del Cartan de g0, E₁ y E₂
  **no son autoconjugados** (Σw³ ≠ 0) y E₃ sí. El sector sin torcer es quiral bajo g0.
* **Torcidos:** θ y θ⁵ no cambian (sus momentos solo viven en B1). θ² y θ⁴ tampoco (ningún momento
  nuevo es lo bastante corto). θ³ gana 42 momentos (con componente en B3), que dan 112 quirales
  más: 32 + 112 = 144.
* **Total: 434 quirales y 72 vectoriales**, frente a 196 y 6 en el punto genérico. Al alejarse
  del punto de Gepner, 66 vectoriales se comen 66 quirales, y los 172 que sobran (un número par)
  pueden ganar masa a pares. Es una comprobación de paridad, no una prueba.

**Lo que falta.** Las cargas de los estados torcidos bajo el Cartan de g0 que no está en B1 no
son momentos de la red, así que este método no las da. Por tanto, **la cancelación de anomalías
y el número de familias en el punto de Gepner están abiertos**. Como el sector sin torcer es
quiral, los sectores torcidos tienen que compensarlo si el modelo es consistente. Camino
propuesto: conjugar σ, con un elemento del grupo de corrientes izquierdas (una simetría del
punto de Gepner), a la forma de Kac τ·e^{2πi s·p}, con τ un automorfismo de diagrama de la red.
Entonces los momentos torcidos dan directamente los pesos bajo g0.

## 6. Qué es conocido y qué es nuestro

**Conocido (literatura):** la prescripción de Vafa para orbifolds asimétricos y las
degeneraciones NSV (Vafa, Nucl. Phys. B273 (1986) 592; Narain, Sarmadi y Vafa, Nucl. Phys. B288
(1987) 551, no releídos); la forma de Kac de los automorfismos de orden finito (Kac, *Infinite
dimensional Lie algebras*, cap. 8); el álgebra de vértices de una red y su levantamiento
estándar (Frenkel, Lepowsky y Meurman; Lepowsky, Proc. Natl. Acad. Sci. 82 (1985) 8295, no
releídos); el punto de Gepner del toro hexagonal (Gepner, Nucl. Phys. B296 (1988) 757, no
releído); que un desplazamiento en direcciones sin vectores fijos se quita por conjugación
(estándar en orbifolds de Narain).

**Nuestro** (sin búsqueda en la literatura): la lectura «levantamiento = marco de Gepner» y la
reducción de L a T (R316), las dos correcciones de orientación de las trazas derechas, y los
espectros de R317–R319.

## 7. Lo que no está hecho

* Representaciones de los sectores torcidos bajo g0 en el punto de Gepner, anomalías no
  abelianas (y Green–Schwarz si sale un U(1) anómalo) y familias netas allí.
* Niveles de los factores de g0.
* Espectros de 1¹2⁷3⁻³6³ y 1⁷2⁻⁵3⁻⁵6⁷: el código acepta otra forma (`key`), pero no lo hemos
  ejecutado (B1 cambia y los sectores tardan más).
* Comprobar el argumento de vectorialidad (la isometría −1) directamente sobre ĝ.

## Siguiente paso

1. Forma de Kac de σ en cada componente (E6, D7, E7) y espectro torcido del punto de Gepner con
   pesos de g0. Decide si el modelo es quiral allí y cuántas familias netas tiene.
2. El mismo cálculo para 1⁷2⁻⁵3⁻⁵6⁷ (la forma equilibrada que solo vive en 4D).
3. Para la línea de D = 4: R316 deja como única condición derecha con contenido los ángulos
   Z6-II (T). Hace falta un argumento físico para T, o reconocer que es una elección.

## Referencias

* C. Vafa, Nucl. Phys. B273 (1986) 592; K. S. Narain, M. H. Sarmadi, C. Vafa, Nucl. Phys. B288
  (1987) 551 (no releídos).
* V. G. Kac, *Infinite dimensional Lie algebras*, 3.ª ed., Cambridge University Press, cap. 8.
* J. Lepowsky, Proc. Natl. Acad. Sci. USA 82 (1985) 8295 (no releído).
* D. Gepner, Nucl. Phys. B296 (1988) 757 (no releído).
* Para R195, R205–R208, R302–R308: [rootless-spectrum.md](rootless-spectrum.md),
  [core-synthesis.md](core-synthesis.md), [core-9.md](core-9.md), [core-10.md](core-10.md).
