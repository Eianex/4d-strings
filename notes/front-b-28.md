# Frente B-28 · El 3 del toro H es familia o es triplete gauge, nunca las dos cosas a la vez

Registros R1480–R1486 (issue #606). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_b28.py`](../src/strings4d/front_b28.py); pruebas:
[`tests/test_front_b28.py`](../tests/test_front_b28.py) (rápidas: unos 5 min con una CPU; el barrido de
40 puntos necesita `STRINGS4D_SLOW=1`). Sin Lean. Continúa [front-b-27.md](front-b-27.md)
(R1470–R1477). No toca N(A₅⁴D₄), ni el teorema de color de Niemeier (front-a-12), ni Z6-I frente a
Z6-II, ni el racetrack.

## La idea en siete frases

1. **El no-go ingenuo es falso.** «Una raíz con componente en H no es invariante bajo θ, así que se
   proyecta» no vale: lo que sobrevive es la suma sobre la órbita de θ, y esas sumas existen.
   *(Comprobado con código.)*
2. **La obstrucción verdadera es una graduación.** Cada corriente gauge lleva una «clase de familia»
   c, un elemento del grupo F₃² = ℤ₃ × ℤ₃ de las traslaciones de familia. Si c = 0, la corriente
   no ve las familias; si c ≠ 0, las distingue. Esto vale en todo el espacio de módulos.
   *(Código + estructura estándar de los módulos torcidos.)*
3. **Consecuencia lógica.** Una carga del Modelo Estándar igual para las tres familias tiene que
   vivir en la parte c = 0. Un factor gauge que «toca H» (c ≠ 0) es una simetría de familia, nunca
   un factor del Modelo Estándar replicado. La sugerencia de front-b-27 iba al revés.
   *(Argumento exacto, dada la graduación.)*
4. **En el punto especial T = ρ** de la sub-bola, las 6 raíces de H añaden u(1)². Las tres familias
   tienen las cargas de los tres pesos de un triplete. *(Código.)*
5. **Con líneas de Wilson hay algo más fuerte.** En un punto P* de la bola B⁴ aparece un SU(3) cuyas
   8 corrientes llevan las 8 clases de familia no nulas, una cada una. Las tres familias forman un
   **triplete gauge** de ese SU(3). Ahí todo lo que es ciego a las familias es abeliano.
   *(Código.)*
6. **En el barrido de B⁴ sí aparecen grupos no abelianos ciegos a las familias** fuera de la
   sub-bola (hasta su(3) ⊕ su(2)³). Pero sus raíces tienen siempre los mismos pesos I que las de la
   sub-bola, y con esos pesos no cabe ningún (3, 2) entre las 27 cargas de familia. No encuentro
   ningún doblete de quarks con 3 familias netas. *(Código sobre una muestra; no es una
   demostración.)*
7. **El cuadro grande.** En la línea Leech/6A el 3 del toro H puede hacer de familia (con un grupo
   gauge ciego a ella) o de triplete gauge, pero no de familia y a la vez de soporte del color. Por
   eso el color tiene que venir de otro sitio… o el 3 de H es el color. *(Argumento físico; lo
   último es una idea por comprobar.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1480 | Graduación de familia: N/K = H/(1 − θ)H ≅ F₃², D² = 15552/1728 = 9; toda corriente tiene clase c; en θ² el emparejamiento cambia de signo | código + estructura estándar |
| R1481 | Punto A₂ de H (T = ρ): +u(1)² de clases ±c (una recta isótropa); cargas de familia = pesos de un triplete | código |
| R1482 | Punto P* de B⁴: el D₄ fijo da su(3) con gradación de Pauli (8 clases, peso I nulo): las familias son un triplete gauge; g₀ = u(1)¹⁰ | código |
| R1483 | Barrido de B⁴ (40 puntos): g₀ llega a derivada 17 (su(3) ⊕ su(2)³), también con raíces nuevas; todos sus pesos I son de la sub-bola | código (muestra) |
| R1484 | Los 18 pesos I de la sub-bola no dan ningún patrón (3, 2), combinados como sea: ningún doblete de quarks con familias replicadas en la sub-bola, en ρ, en P* ni en la muestra | código + argumento |
| R1485 | Dicotomía: familia (c = 0, grupo ciego) o triplete gauge (c ≠ 0); comparación con front-a-9/12 | argumento físico |
| R1486 | Idea: el SU(3) de P* como color; θ da 3 y θ² da 3̄ | idea por comprobar |

## 1. Lo básico (repaso)

* **El modelo.** Cuerda heterótica en 4 dimensiones sin geometría: a la izquierda una red sacada de
  la de Leech, a la derecha 6 direcciones con fermiones. Se divide por un giro θ de orden 6 (6A de
  Leech a la izquierda, Z6-II a la derecha). Los estados son los invariantes bajo θ y los «sectores
  torcidos» θᵏ.
* **Las familias.** El toro H del «plano ⅓» es una red de Narain de 4 dimensiones (2 izquierdas, 2
  derechas) que θ gira 120°. Ese giro deja 3 puntos fijos, y las tres familias son esos 3 puntos
  (front-b-17, R1342). En el sector θ hay 27 momentos λ (sus «cargas I») por cada punto fijo:
  3 × 27 estados.
* **Bosones gauge.** Una raíz es un vector α de la red con α² = 2 que es puramente izquierdo en el
  punto de módulos considerado. Cada raíz da una corriente; θ las mueve en órbitas, y la suma sobre
  una órbita (con unas fases, la «holonomía») es invariante si la holonomía vale 1.
* **La bola B⁴.** Las líneas de Wilson del bloque ω (donde θ actúa como ω = e^{2πi/3}) forman una
  bola compleja de dimensión 4. Un punto es un plano derecho R = span(v, θv) con v² < 0 dentro de
  L_ω = H ⊕ K. La sub-bola sin líneas de Wilson es v ∈ H.

## 2. R1480: la graduación de familia

**Por qué la descomposición Γ = H ⊕ Γ′ no depende de los módulos.** H es unimodular (det 1), así que
es un sumando ortogonal de Γ como red abstracta. Los módulos solo cambian qué direcciones son
izquierdas y cuáles derechas; la red y θ no cambian. Toda raíz se escribe α = α_H + α′ de forma
única, en cualquier punto.

**El grupo de familia.** En el sector θ, las traslaciones de red actúan sobre los 3 puntos fijos a
través del grupo finito N/K = Γ_⊥/(1 − θ)Γ, donde Γ_⊥ son los vectores perpendiculares a I = Γ^θ.
Compruebo con código:

* [H : (1 − θ)H] = det(1 − θ) en H = 9, y θ actúa trivialmente sobre H/(1 − θ)H ≅ F₃²;
* la degeneración total es D² = det′(1 − θ)/|I*/I| = 15552/1728 = 9. Es exactamente |H/(1 − θ)H|,
  así que Γ′ no añade ninguna clase;
* el emparejamiento B(x, y) = ⟨x, (1 − θ)⁻¹y⟩ mód 1 es alternado y no degenerado sobre F₃². Es el
  conmutador del grupo de Heisenberg de las familias (los operadores X y Z de front-b-26).

**La clase de una raíz.** c(α) = α_H mód (1 − θ)H. No depende de cómo se elija H: es el carácter
n ↦ B(α, n) de conmutación con N. Además c(θα) = c(α), así que cada corriente invariante tiene una
clase bien definida, y el álgebra gauge proyectada g se gradúa: g = ⊕_c g_c.

**Lo que hace cada clase en el sector de las familias.** En el sector θ los estados sin masa son
(27 momentos λ) ⊗ (3 puntos fijos). Una corriente de clase 0 actúa como X ⊗ 1: no distingue
familias. Una de clase c ≠ 0 actúa como X ⊗ σ_c, con σ_c un operador de Heisenberg no escalar
(un «reloj» o un «desplazamiento» de puntos fijos). *(La forma de la acción es la estructura
estándar de los módulos torcidos de un álgebra de vértices de red: Lepowsky 1985; Bakalov–Kac,
arXiv:math/0402315. Lo que calcula el código son los ingredientes de red.)*

**En el sector θ².** El emparejamiento es ⟨x, (1 − θ²)⁻¹y⟩ = −B(x, y) mód 1 *(código)*. Los puntos
fijos del sector θ² forman la representación de Heisenberg **conjugada**.

**Consecuencia (exacta, dada la graduación).** Un factor gauge que actúe igual sobre las tres
familias tiene que estar en g₀. Si un factor tiene alguna raíz de clase c ≠ 0, mezcla o distingue
familias. Es una simetría horizontal, no un factor del Modelo Estándar replicado.

## 3. R1481: el no-go ingenuo falla ya en la sub-bola (T = ρ)

Tomo la raíz h = (−1, −1, −1, 0) de H (h² = 2) y el punto de la sub-bola donde su órbita es
izquierda (el punto «SU(3)» del toro, equivalente a T = ρ). Resultado *(código)*:

* aparecen 126 raíces: las 120 de D₄⁵ y las 6 del A₂ de H;
* las 6 forman 2 órbitas de tamaño 3 con holonomía 1, así que **sobreviven** dos corrientes;
* son de clases c y −c, una sola recta de F₃² en la que B = 0: conmutan, y dan u(1)²;
* el álgebra gauge pasa de dimensión 30 a 32, y la parte ciega a las familias sigue siendo la de
  30 (su(3)² ⊕ su(2)³ ⊕ u(1)⁵).

**Cómo cargan las familias.** σ_c es el reloj diag(1, ω, ω²) en la base de los puntos fijos. Sus
combinaciones hermíticas σ + σ† y i(σ − σ†) dan a los tres puntos fijos las cargas (2, 0),
(−1, −√3) y (−1, √3): los **tres pesos de un triplete** de SU(3). Es la versión continua del ℤ₃ de
Δ(27). Es la idea de Beye, Kobayashi y Kuwakino (arXiv:1406.4660): las simetrías discretas de
familia de los orbifolds son restos de una simetría gauge en un punto aumentado. Aquí lo compruebo
en nuestro modelo.

## 4. R1482: el punto P*, donde las familias son un triplete gauge

**Cómo encontrarlo.** Busco parejas de raíces de L_ω que sean izquierdas a la vez y cuyas clases no
conmuten (B ≠ 0). La condición para que dos órbitas sean izquierdas a la vez es que el espacio que
generan {α, θα, β, θβ} sea definido positivo. En una caja pequeña hay 770 raíces y 50 352 parejas
así *(código)*: abundan. Elijo α = h y β = h′ + k, con k una raíz del A₂ de K. Generan un **D₄**
(Gram de det 4) que mezcla H y K. P* es un punto genérico de B⁴ ortogonal a ese D₄.

**El espectro gauge en P*** *(código)*:

* otra vez 120 raíces, cinco D₄; θ fija uno y empareja los otros cuatro;
* con el levantamiento físico (estándar, trivial sobre I, por e(h₀·p)) las 24 órbitas tienen
  holonomía 1. El álgebra invariante tiene dimensión 30, rango 12 y derivada 25: es otra vez
  su(3)² ⊕ su(2)³ ⊕ u(1)⁵ como álgebra abstracta;
* pero **los papeles han cambiado**. El D₄ fijo da ahora un su(3) (dimensión 8), no
  su(2)³ ⊕ u(1). Sus 8 corrientes llevan las **8 clases no nulas de F₃², una cada una**: es la
  gradación de Pauli de su(3). Sus raíces no tienen peso I;
* las dos parejas dan su(2)³ ⊕ u(1) y su(3) ⊕ u(1)², con clases en una sola recta {0, ±c};
* la parte ciega a las familias g₀ es **abeliana**: u(1)¹⁰.

**Lectura.** Las 8 corrientes del su(3) actúan sobre los 3 puntos fijos como múltiplos no nulos de
las 8 matrices de Heisenberg no triviales, que junto con la identidad generan todas las matrices
3 × 3. Así que los 3 puntos fijos forman una representación **irreducible** de dimensión 3: un
triplete. Como esas raíces no tienen peso I, no hay fases que dependan de λ (el problema de R1474
no aparece), y la suma de órbita es 3 veces el término de una raíz. *(Argumento físico apoyado en
código.)* En P* hay un **SU(3) gauge de familias**: las 27 cargas λ del sector θ son 27 tripletes.
En el sector θ², los puntos fijos llevan la representación conjugada (R1480).

**¿Es P* la sub-bola de otra cúspide?** No. Las clases son intrínsecas, y un automorfismo de (Γ, θ)
conserva B: no puede llevar raíces de clase 0 a raíces de clase no nula. P* es físicamente
distinto de la sub-bola aunque el álgebra abstracta coincida.

## 5. R1483–R1484: el barrido y la respuesta sobre el (3, 2)

**Dónde puede vivir un (3, 2) con familias replicadas.** Por R1480, solo en g₀. Un
su(3) ⊕ su(2) necesita [g₀, g₀] de dimensión ≥ 8 + 3 = 11.

**Qué raíces de clase 0 hay en B⁴.** En la sub-bola (cualquier T) g₀ es exactamente el álgebra de
D₄⁵. Una raíz nueva de clase 0 con parte en H tendría que ser α = (1 − θ)h′ + m′ con h′ en el
plano positivo de H, es decir 3h′² ≥ 6 y m′² ≤ −4, imposible. Fuera de la sub-bola las raíces de
D₄⁵ se van perdiendo (todas tienen parte en K) y aparecen raíces nuevas (1 − θ)h′ + m′.

**El barrido** *(código, 40 puntos con `STRINGS4D_SLOW=1`)*. Tomo las raíces de clase 0 cerca de la
sub-bola (840 en la ventana) y elijo puntos de B⁴ donde 1–4 órbitas al azar se vuelven izquierdas a
la vez. En cada punto calculo todas las raíces izquierdas de la red de rango 24, el álgebra
invariante y su parte g₀. Resultado:

* aparecen álgebras grandes (hasta dimensión 38 y derivada 32), muchas con clases no nulas;
* **g₀ sí puede ser no abeliana**: dim [g₀, g₀] ∈ {0, 8, 9, 16, 17}, y 24 de los 40 puntos tienen
  raíces nuevas de clase 0 con parte en H. Mi primera versión de este resultado decía «≤ 9 siempre»,
  sacado de una muestra de 15 puntos. La muestra de 40 lo desmiente, y lo corrijo aquí;
* pero **todos los pesos I de las raíces de clase 0, en los 40 puntos, son pesos de raíces de la
  sub-bola** (o cero). Las raíces nuevas son del tipo h′² = 0, m′ una raíz de D₄⁵.

**La prueba del (3, 2)** *(código)*. Las raíces de peso I nulo actúan trivialmente sobre las 27
cargas, porque cada peso I aparece una sola vez. Así que un (3, 2) ciego a las familias necesita un
triángulo (q, q + a, q + a + b) entre las 27 cargas, con a, b, a + b pesos de raíces, cuyos tres
puntos se desplacen dentro de las 27 por otro peso r. Generalizo la prueba de R1473: tomo a, b y r
**cualesquiera** entre los 18 pesos no nulos de la sub-bola, sin decidir qué raíces forman qué
factor. Salen 18 triángulos y **0 patrones (3, 2)**. La misma prueba, con los pesos de clase 0 de
cada punto del barrido, da 0 en todos.

**Respuesta a la pregunta 2.** No encuentro ningún doblete de quarks (3, 2) con tres familias
netas: ni en la sub-bola (R1473), ni en T = ρ (lo nuevo actúa sobre las familias), ni en P* (g₀
abeliano), ni en los 40 puntos de B⁴. Ahí sí hay su(3) ⊕ su(2) ciegos a las familias, pero sin
dobletes. *(Código sobre una muestra, más el argumento de la sub-bola. No cubre las raíces nuevas
de tipo m′² ≥ 8, que podrían traer pesos I nuevos, ni los módulos de los planos ⅙ y ½.)*

## 6. R1485: la dicotomía, y la comparación con front-a

**Enunciado.** En la línea Leech/6A, el 3 de las familias es el de los puntos fijos del toro H, y
el grupo de Heisenberg F₃² de esos puntos gradúa todo el álgebra gauge. Cada factor gauge cae en
uno de dos casos:

* **ciego a las familias** (c = 0): ve las tres familias iguales. En la sub-bola son todos así,
  pero no forman un (3, 2) (R1473);
* **que actúa sobre las familias** (c ≠ 0): es una simetría de familia gauge, desde u(1)² (T = ρ)
  hasta un SU(3) completo bajo el que las familias son un triplete (P*).

Lo que no aparece en ningún punto calculado es lo que haría falta: un grupo **ciego** a las
familias con color y SU(2) que formen un (3, 2). Esos grupos existen fuera de la sub-bola, pero sus
pesos son los de la sub-bola y no dan dobletes. Por tanto, si el 3 de H son las familias, el
color tiene que venir de otro sitio. Por ejemplo, rompiendo H1 como en el modelo B de front-a, o
del sector A₅⁴D₄ que llevan otros agentes. *(Argumento físico; la parte «en ningún punto» es la
muestra.)*

**Comparación con front-a-9/12** («el 3 exacto de Leech no guarda color de familia», para redes de
Niemeier fijas). Es el mismo fenómeno visto desde dos lados. front-a lo ve en la red fija: el 3
exacto y un color replicado no caben juntos. Aquí lo veo moviendo los módulos: el 3 de H puede
volverse gauge, pero entonces deja de ser un índice de familia. No toco la demostración general de
front-a-12. Solo anoto que la graduación de R1480 da una forma limpia de enunciarlo para cualquier
punto de los módulos de esta línea.

## 7. R1486: una idea para jugar, el 3 de H como color

En P* los 3 puntos fijos son un triplete de SU(3). Si ese SU(3) fuera el **color**, el sector θ
daría 27 tripletes y el sector θ² antitripletes, porque su representación de Heisenberg es la
conjugada (R1480, comprobado). Eso es justo lo que faltaba en el no-go R1285 de front-b-9: allí
todo eran tripletes y no había antiquarks. Las familias tendrían que salir entonces de la estructura
3 × 3 × 3 de los 27 momentos λ. **Estado: idea por comprobar.** Faltan la quiralidad 4D del sector
θ², las anomalías de ese SU(3) (incluyendo la materia sin torcer en las clases c ≠ 0) y un SU(2)
débil que conmute con él.

## 8. Callejones sin salida

* **«Las raíces que tocan H se proyectan»:** falso. Las sumas de órbita sobreviven (R1481, R1482).
* **«Solo un factor que actúe sobre H puede llevar cargas del Modelo Estándar replicadas»:** al
  revés. Actuar sobre H (c ≠ 0) significa distinguir familias (R1480).
* **«Moviendo las líneas de Wilson de B⁴ aparece un doblete de quarks ciego a las familias»:**
  aparecen SU(3) × SU(2) ciegos, pero ningún (3, 2) en la muestra (R1483–R1484).
* **«dim [g₀, g₀] ≤ 9 fuera de la sub-bola»:** lo creí con 15 puntos; con 40 es falso (llega a 17).

## 9. Siguiente paso (el más prometedor)

1. **La idea R1486.** En P*, calcular la quiralidad y el contenido del sector θ² bajo el SU(3) de
   familias, y la anomalía cúbica de ese SU(3) con todos los sectores. Si cancela con θ = 3 y θ² =
   3̄, el «3 de H como color» es un candidato serio, y se buscaría un SU(2) débil en g₀ o en las
   clases de la recta {0, ±c}.
2. **Barrido más amplio.** Incluir los módulos de los bloques −1 y ζ₆, que aquí siguen fijos en W_R,
   y demostrar que toda raíz de clase 0 que pueda volverse izquierda tiene un peso I de la
   sub-bola (o descartar las de tipo m′² ≥ 8). Con eso R1484 pasaría de muestra a teorema en B⁴.

## Referencias

* F. Beye, T. Kobayashi, S. Kuwakino, *Gauge origin of discrete flavor symmetries in heterotic
  orbifolds*, arXiv:1406.4660 (simetrías discretas de familia como restos de simetría gauge en
  puntos aumentados).
* T. Kobayashi, H. P. Nilles, F. Plöger, S. Raby, M. Ratz, *Stringy origin of non-Abelian discrete
  flavor symmetries*, arXiv:hep-ph/0611020 (Δ(54) en el orbifold ℤ₃).
* B. Bakalov, V. G. Kac, *Twisted modules over lattice vertex algebras*, arXiv:math/0402315.
* J. Lepowsky, *Calculus of twisted vertex operators*, Proc. Natl. Acad. Sci. USA 82 (1985) 8295
  (de memoria, sin arXiv).
* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551
  (degeneración de puntos fijos).
