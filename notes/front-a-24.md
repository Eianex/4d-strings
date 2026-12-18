# Frente A-24 · Un solo teorema para la hipercarga: en nivel 1, 5/3 solo con SU(5); en nivel 6, sin GUT

Registros R2100–R2106 (issue #605). Autor `opus-5.5-high`, 18 de diciembre de 2026. Solo los primos
2 y 3. Código: [`src/strings4d/front_a24.py`](../src/strings4d/front_a24.py); pruebas:
[`tests/test_front_a24.py`](../tests/test_front_a24.py) (las rápidas, unos 2 min con una CPU;
`STRINGS4D_SLOW=1` añade dos lecturas más de E₈³(a), D₁₀E₇²(a) y nueve marcos de nivel 6, unos
4 min). Sin Lean. Generaliza R2061 ([front-a-23.md](front-a-23.md)) y lo une con R2020–R2023
([front-b-41.md](front-b-41.md)).

## Resumen en seis frases

1. **Una fórmula para cualquier nivel (R2100).** Con el vector de carga φ_Y (el que mide
   Q + t/3, t la trialidad de color), **k_Y = 2|φ_Y|² − k₂ − 4k₃/3** para SU(2) de nivel k₂ y SU(3)
   de nivel k₃. Si todo estado sin color tiene carga entera y un quark tiene sus cargas del Modelo
   Estándar, φ_Y está en la red gauge (la dual de la red de cargas de toda la cuerda). Si esa red es
   par, sale **3k_Y + 3k₂ + 4k₃ ≡ 0 (mód 12)**: la condición de Schellekens (1990), aquí deducida en
   dos líneas. *(Demostración en papel + código.)*
2. **Nivel 1: k_Y ∈ {5/3, 17/3, 29/3, …} y 5/3 obliga a SU(5) (R2101).** En cualquier modelo de
   red par y autodual (red covariante, Narain con líneas de Wilson y desplazamientos, orbifolds
   cuyo giro no toca el Modelo Estándar), k_Y = 5/3 hace de r_X = a₁ + a₂ − φ_Y una raíz: un
   bosón gauge sin masa (3, 2)_{−5/6} que completa SU(3) × SU(2) × U(1) a SU(5). **Con el grupo
   exacto del Modelo Estándar y cargas enteras, k_Y ≥ 17/3.** Comprobado enumerando E₈ entero.
   *(Demostración + código.)*
3. **Los testigos de front-a-19 (R2102).** Las 27 lecturas producto de E₈³(a) cumplen el
   teorema una a una: las 18 con |φ_Y|² impar (k_Y = 11/3 y 35/3) tienen **16 estados sin masa
   sin color con Q = ±½**, dobletes de un SU(2) oculto (sector sin torcer y sector θ³); las 9 con
   |φ_Y|² = 4 (17/3) no tienen ninguno, ni siquiera masivo. En D₁₀E₇²(a), las lecturas de 14/3,
   38/3 y 115/6 tienen cargas ±½ o ±¼; las de 17/3, 29/3 y 41/3, ninguna. *(Código, motor de
   desplazamiento.)*
4. **El vector tipo X mide 2/k (R2103).** Con k₂ = k₃ = k y k_Y/k₂ = 5/3, el vector de cargas
   (3, 2)_{−5/6} tiene norma 2/k exactamente: la de una raíz del nivel. En nivel 1, 2 (un bosón
   gauge); en nivel 6, ⅓ (la de las familias de los puntos fijos). *(Papel + código.)*
5. **Por qué en nivel 6 no hace falta GUT (R2104).** En los modelos «familias = puntos fijos»
   todo estado del sector k tiene trialidad k mód 3 (R2021). El vector tipo X es un triplete de
   color, así que solo vive en los sectores 1 y 4, **nunca en el sector sin torcer, que es donde
   están los bosones gauge**. No puede haber bosón X, sea cual sea la red. Comprobado en M24 y
   N(D₄⁶): k₂ = k₃ = 6, k_Y = 10 = 2·12 − 6 − 8, tres vectores tipo X de norma ⅓ y trialidad
   (1, 1, 1), fuera de I*. *(Papel + código; la lectura de color es hipotética: ningún modelo tiene
   aún un SU(3) entero en una línea.)*
6. **Conclusión (R2105–R2106).** Bajo las hipótesis de §2, **el nivel 1 está topado**: 5/3 solo
   con SU(5) sin romper, cargas fraccionarias en estados sin color, o k_Y ≥ 17/3. Para tener 5/3
   con el grupo exacto del Modelo Estándar y cargas enteras hace falta nivel > 1. En los modelos de
   puntos fijos el nivel 6 lo da gratis, con el precio ya conocido (α_cuerda ≈ 0,25, R2024).
   *(Argumento físico sobre piezas comprobadas.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R2100 | k_Y = 2\|φ_Y\|² − k₂ − 4k₃/3; red gauge par ⇒ 3k_Y + 3k₂ + 4k₃ ≡ 0 (mód 12) | papel + código |
| R2101 | nivel 1, red par autodual: k_Y ∈ 5/3 + 4ℕ; 5/3 ⇔ bosón X (SU(5)); MS exacto ⇒ k_Y ≥ 17/3; censo de E₈ | papel + código |
| R2102 | testigos de front-a-19: \|φ_Y\|² no par ⇔ estados sin color con Q = ±½ (o ±¼) sin masa, dobletes ocultos | código |
| R2103 | vector tipo X de norma 2/k cuando k_Y/k = 5/3; en nivel 6 = norma de familia ⅓ | papel + código |
| R2104 | nivel 6 (puntos fijos): el vector tipo X tiene trialidad 1 ⇒ solo sectores 1 y 4 ⇒ nunca bosón gauge; M24 y N(D₄⁶) | papel + código (lectura de color hipotética) |
| R2105 | literatura: la congruencia es la de Schellekens (1990); lo nuevo es la deducción por red par, el bosón X forzado y el hueco 4 | literatura + papel |
| R2106 | conclusión: nivel 1 topado; 5/3 con MS exacto exige nivel > 1 | argumento físico |

## 1. Lo básico

* **Carga como producto escalar.** En un modelo de red, cada estado tiene un momento izquierdo
  p, y cada carga es un producto escalar: Y = y·p, T₃ = (b/2)·p (b la raíz de SU(2), de norma 2).
  La normalización de una carga es k = 2|y|²: para T₃, 2·|b/2|² = 2·(2/4) = 1. Con SU(5),
  k_Y = 5/3, y entonces sin²θ_W = 1/(1 + k_Y) = 3/8 en la escala de la cuerda.
* **Trialidad.** Un triplete de color tiene t = 1, un antitriplete t = 2, un singlete u octete
  t = 0 (todo mód 3). En el Modelo Estándar la carga cumple **Q + t/3 ∈ ℤ**: u tiene ⅔ + ⅓ = 1,
  d tiene −⅓ + ⅓ = 0, el electrón −1 + 0 = −1. Es la regla de cuantización que observamos.
* **El vector de carga.** φ_Y = Y + b/2 + ω, con ω = (a₁ + 2a₂)/3 (a₁, a₂ las raíces de
  color). Para cualquier momento p, φ_Y·p = Q + t/3 de la componente superior del doblete. Que
  todas las cargas sean «buenas» es que φ_Y·p sea entero para todo p.
* **Niveles.** Si las raíces de color y de SU(2) tienen norma 2/k en vez de 2, el grupo es «de
  nivel k» (front-b-41: en los modelos de puntos fijos, norma ⅓, nivel 6). Las constantes de
  acoplamiento cumplen k_a g_a² = g²_cuerda.

## 2. R2100–R2101: el teorema

**Hipótesis.**

* (H1) El modelo es de red: el espectro de la cuerda heterótica lo describe una red lorentziana Γ
  par y autodual, y sobre cada vector de Γ hay al menos un estado físico (con osciladores; los
  estados masivos cuentan). Cubre las redes covariantes de Lerche–Lüst–Schellekens, las
  compactificaciones de Narain con líneas de Wilson, los modelos de desplazamiento, y los
  orbifolds cuyo giro solo actúa a la derecha (allí se usa K* + kV en cada sector, como en
  front-a-23).
* (H2) SU(3)_C y SU(2)_L de nivel 1: raíces a₁, a₂, b de Γ de norma 2, izquierdas (p_R = 0).
* (H3) Y es izquierda y conmuta con SU(3) × SU(2): y·a₁ = y·a₂ = y·b = 0 (puede tocar factores
  ocultos).
* (H4) Todo estado sin color tiene Q = T₃ + Y entera, y algún quark tiene Y = 1/6 (Q_L).

**Teorema.** Con (H1)–(H4):

1. k_Y = 2|φ_Y|² − 7/3.
2. φ_Y ∈ Γ (como vector izquierdo puro) y |φ_Y|² ∈ {2, 4, 6, …}. Por tanto
   **k_Y ∈ {5/3, 17/3, 29/3, 41/3, …} = 5/3 + 4ℕ.**
3. Si k_Y = 5/3, r_X = a₁ + a₂ − φ_Y es un vector de Γ izquierdo de norma 2: un **bosón gauge sin
   masa** con cargas (3, 2)_{−5/6}. Junto con las raíces del Modelo Estándar forma el diagrama de
   SU(5) (a₂ — a₁ — (−r_X) — (−b), determinante de Cartan 5).
4. Con el grupo gauge exacto SU(3) × SU(2) × U(1)_Y (y lo oculto), **k_Y ≥ 17/3**.

**Demostración.**

(1) c = b/2 + ω está en el plano de las raíces del Modelo Estándar e Y es ortogonal a ese plano
(H3), así que |φ_Y|² = |c|² + |Y|². Las cuentas: |b/2|² = 2/4 = ½; |a₁ + 2a₂|² = 2 + 4·2 +
4·(−1) = 6, así que |ω|² = 6/9 = ⅔; y b ⊥ aᵢ. |c|² = ½ + ⅔ = 7/6 y k_Y = 2|Y|² = 2|φ_Y|² − 7/3.

(2) *Paso 1: los estados sin color.* Sea p ∈ Γ con trialidad 0. Su proyección en el plano de
color está en la red de raíces A₂ (trialidad 0), así que p′ = p − α (α ∈ A₂ ⊂ Γ) tiene proyección
de color nula. Sobre p′ el operador e^{ip′·X} es singlete de color (los modos cero de las
corrientes E^α suben a p′ + α, que exige α·p′ = −1, y aquí α·p′ = 0), así que hay un estado sin
color con las cargas de p′, y por (H4) φ_Y·p′ ∈ ℤ. Además φ_Y·α = c·α ∈ ℤ (c·a₁ = 0, c·a₂ = 1).
Luego φ_Y·p ∈ ℤ. *Paso 2: el quark.* Para el quark q (trialidad 1), φ_Y·q = Q + ⅓ ∈ ℤ. Todo p ∈ Γ
es p = (p − t q) + t q con p − t q de trialidad 0: φ_Y·p ∈ ℤ. *Paso 3: la red.* (φ_Y; 0) tiene
producto entero con todo Γ, y Γ es autodual: (φ_Y; 0) ∈ Γ* = Γ. Como Γ es par, |φ_Y|² ∈ 2ℤ, y
|φ_Y|² ≥ |c|² = 7/6 da |φ_Y|² ≥ 2.

(3) Como Y ⊥ aᵢ, (a₁ + a₂)·φ_Y = (a₁ + a₂)·c, con a₁·c = (2 − 2)/3 = 0 y
a₂·c = (−1 + 4)/3 = 1 (b ⊥ aᵢ), así que (a₁ + a₂)·φ_Y = 1 y |r_X|² = |a₁ + a₂|² + |φ_Y|² − 2 = 2 + 2 − 2
= 2. r_X ∈ Γ, izquierdo, de norma 2: e^{ir_X·X} tiene peso 1 y con ψ̄^μ a la derecha da un vector
sin masa. Cargas: T₃ = (b/2)·r_X = −(b·φ_Y)/2 = −(b·c)/2 = −½ (la componente inferior de un doblete),
productos con (a₁, a₂) iguales a (1, 0) (un peso de triplete), e Y = y·r_X = −|y|² = −5/6. Los
productos con las raíces simples dan el diagrama de A₄.

(4) Sigue de (2) y (3). ∎

**El caso general (nivel k₂, k₃).** Con raíces de norma 2/k: |T₃|² = 1/|b|² = k₂/2 y
|ω|² = k₃² · |λ₁|² = k₃² · 2/(3k₃) = 2k₃/3, así que **k_Y = 2|φ_Y|² − k₂ − 4k₃/3** (R2100). El
paso (2) solo usa que la red gauge (la dual de la red de cargas, con todos los sectores) es par.
Entonces 3k_Y = 6|φ_Y|² − 3k₂ − 4k₃ y |φ_Y|² par da 3k_Y + 3k₂ + 4k₃ ≡ 0 (mód 12). En nivel 1:
3k_Y ≡ −7 ≡ 5 (mód 12), k_Y ≡ 5/3 (mód 4). En nivel 6: 3k_Y ≡ −42 ≡ 6, k_Y ≡ 2 (mód 4), y
k_Y = 10 cumple.

**Comprobación (código, `e8_census`).** En E₈ (la red par autodual más pequeña que contiene
SU(5)), todos los φ con las proyecciones correctas sobre a₁, a₂, b y norma ≤ 6: 6 con k_Y = 5/3,
60 con 17/3, 90 con 29/3, y nada más. Los 6 de 5/3 dan r_X de norma 2, cargas (3, 2)_{−5/6} y
Cartan de A₄ (determinante 5).

**Sin la red (argumento físico, no demostrado aquí).** En un modelo cualquiera de nivel 1, la
integralidad de φ_Y·p sobre todo el espectro hace del flujo espectral e^{iφ_Y·X} un operador local;
la invariancia modular (completitud del álgebra de operadores) lo pone en el espectro, y su espín
|φ_Y|²/2 debe ser entero. Es el mismo argumento sin la palabra «red».

## 3. R2102: los testigos de front-a-19

front-a-23 predijo que las lecturas de k_Y = 11/3 de front-a-19 (|φ_Y|² = (11/3 + 7/3)/2 = 3,
impar) tienen estados sin color con carga fraccionaria. `level_one_witnesses` lo comprueba con el
espectro sin masa del marco de desplazamiento (la trialidad del quark se lee del doblete Q neto):

| modelo, lectura | k_Y | \|φ_Y\|² | φ_Y ∈ K | estados sin color con Q fraccionaria (sin masa, netos) |
|---|---|---|---|---|
| E₈³(a), cada una de las 3 lecturas (C, W) | 11/3 (×3) | 3 | no | 16: Q = ±½, singletes de SU(2)_L, dobletes de un SU(2) oculto; 12 sin torcer, 4 en θ³ |
| | 17/3 (×3) | 4 | sí, φ_Y·V ∈ ℤ | 0 (y por el teorema, tampoco masivos) |
| | 35/3 (×3) | 7 | no | los mismos 16 |
| D₁₀E₇²(a), (3, 4) | 14/3 (×3) | 7/2 | no | 20: Q = ±½, dobletes de un A₁ oculto |
| | 17/3, 29/3, 41/3 | 4, 6, 8 | sí | 0 |
| | 38/3 (×2) | 15/2 | no | 20, Q = ±½ |
| | 115/6 (×2) | 43/4 | no | Q = ±¼, ±½, ±¾, ±5/4, … (A₃ y A₁ ocultos) |

Tres lecturas: (i) **la predicción se cumple, y con estados sin masa**, no solo masivos; (ii) en
todas las lecturas de E₈³(a) 2φ_Y ∈ K: la obstrucción es un ℤ₂ (medios enteros), no un tercio;
(iii) los estados fraccionarios llevan carga de un SU(2) oculto. Si ese SU(2) confina, se ligan de
dos en dos en estados de carga entera (la salida clásica de los «criptones»); el teorema no lo
impide, porque cuenta estados de la cuerda, no estados ligados. Es una salida abierta para
11/3, con su propio precio (un sector oculto confinante con dobletes de carga ½).

## 4. R2103–R2104: el nivel 6

**El vector tipo X mide 2/k (R2103).** Llamamos x_X al vector de cargas con las del bosón X:
peso de triplete de color, peso de doblete y Y = −5/6. Sus tres trozos son ortogonales:

* color: |λ₁|² = (2/3)·(|a|²/2) = 2/(3k);
* doblete: |b|²/4 = (2/k)/4 = 1/(2k);
* hipercarga: (5/6)² / |y|² = (25/36)·(2/k_Y) = 25/(18 k_Y), que con k_Y = 5k/3 es 5/(6k).

Suma: (4 + 3 + 5)/(6k) = 12/(6k) = **2/k**. Nivel 1: 2, una raíz. Nivel 6: ⅓, que es también la
norma de las 27 cargas de familia del sector ⅙ (front-b-41).

**Por qué no hay bosón X en nivel 6 (R2104).** En nivel 1 x_X está en la red gauge sin torcer y
tiene p_R = 0 y peso 1: no hay elección, es un bosón gauge. En los modelos de puntos fijos
(patrón 3³, D₁ = 3), R2021 dice que todo estado del sector k tiene trialidad (k, k, k) mód 3 en las
tres líneas, y los bosones gauge viven en el sector sin torcer (trialidad (0, 0, 0)). En la lectura
de color, x_X es un triplete: trialidad 1 en la línea del color, así que solo puede estar en los
sectores 1 y 4. **Ningún bosón gauge tiene esas cargas, sea cual sea la red**, y
SU(3) × SU(2) × U(1)_Y no se completa a SU(5). El 5/3 sale (R2023) sin que haya que pagar con un
grupo GUT. El vector tipo X está ahí, como materia: es el (3, 2)_{−5/6} que front-b-41 vio dentro
del (3, 2, 2).

**Comprobación (código, `LevelSix`).** En las redes de líneas de M24 sobre N(A₁²⁴) y de N(D₄⁶),
con SU(2)_L, SU(2)_R y el color en tres líneas (un marco en las pruebas rápidas, nueve en las
lentas): Y conmuta con SU(2)_L y con las raíces de color; k₂ = k₃ = 6, k_Y = 10, |φ_Y|² = 12 y
la fórmula da 2·12 − 6 − 4·6/3 = 10; φ_Y es entero en I* y en h (todas las cargas Q + t/3 enteras en
los seis sectores); y hay exactamente 3 vectores tipo X (uno por color) entre las 27 familias, de
norma ⅓, trialidad (1, 1, 1) y fuera de I* (= ℤ⁶ en estas coordenadas).

*Aviso.* Ninguna de estas redes tiene raíces de color de verdad (M24 tiene SU(2)², N(D₄⁶) es
abeliano). La comprobación es de la geometría de las líneas; la lectura de color es hipotética
hasta que front-b-39 dé un SU(3) entero en una línea.

## 5. R2105: qué ya se sabía

* **A. N. Schellekens, *Electric charge quantization in string theory*, Phys. Lett. B 237 (1990)
  363, doi:10.1016/0370-2693(90)91190-M** (CERN-TH-5593-89; registro comprobado; el texto no lo
  he leído). Según los trabajos que lo citan (A. Abbas, arXiv:hep-ph/9912244), da la condición
  3k₁ + 3k₂ + 4k₃ ≡ 0 (mód 12) para que no haya estados sin color de carga fraccionaria. R2100 la
  reproduce exactamente, con k₁ = k_Y. Lo que añade este frente: (a) la deducción en dos líneas
  desde una red par; (b) la desigualdad |φ_Y|² ≥ |c|², que da el mínimo; (c) la identificación del
  caso 5/3 con un bosón X forzado (por qué 5/3 de nivel 1 «es» SU(5)); (d) el hueco exacto, 4, y el
  mecanismo que lo paga (una raíz oculta, R2062).
* **X.-G. Wen, E. Witten, *Electric and magnetic charges in superstring models*, Nucl. Phys. B
  261 (1985) 651** (de memoria): romper una GUT con líneas de Wilson deja estados de carga
  fraccionaria. Es el caso (3) leído al revés.
* **Phys. Lett. B 214 (1988) 55, *Remarks on Wilson lines, modular invariance and possible
  string relics in Calabi–Yau compactifications*** (registro comprobado; los autores,
  Athanasiu–Atick–Dine–Fischler, de memoria, no confirmados en la búsqueda): reliquias de carga
  fraccionaria tras romper con líneas de Wilson.
* Niveles altos y normalizaciones exóticas: K. R. Dienes, A. E. Faraggi, J. March-Russell,
  Nucl. Phys. B 467 (1996) 44, arXiv:hep-th/9510223.

## 6. R2106: conclusión

**¿Está topado el nivel 1?** Sí, bajo (H1)–(H4): k_Y = 5/3 con cargas enteras solo existe con el
bosón X sin masa, es decir, con SU(5) sin romper (y en nivel 1 no se rompe sin línea de Wilson,
R1864, que a su vez hace fraccionarias las cargas, R1924). Las salidas son exactamente tres:

1. SU(5) sin romper (5/3, no es el Modelo Estándar);
2. estados sin color de carga fraccionaria (11/3 en front-a-19: medios enteros, dobletes ocultos,
   quizá confinados);
3. pagar una capa de la red: k_Y ≥ 17/3 (MODEL_B, R2062), y los acoplamientos fallan (R2063).

**¿Es el nivel alto el único camino a 5/3 con el grupo exacto?** Dentro de los modelos de red
con cargas enteras, sí: con k₂ = k₃ = 1 la congruencia fuerza 5/3 + 4ℕ y 5/3 fuerza el bosón X.
Con k₂ = k₃ = k > 1, x_X mide 2/k < 2 y ya no es automáticamente una corriente; en los modelos de
puntos fijos de nivel 6 la trialidad compartida lo prohíbe como bosón gauge. Quedan fuera del
teorema los modelos que no son de red (el argumento del flujo espectral sugiere que no cambian
nada) y los niveles mixtos k₂ ≠ k₃.

## Callejones (avisados pronto)

* **Buscar k_Y entre 5/3 y 17/3 con MS exacto, cargas enteras y nivel 1:** imposible, en
  cualquier red par autodual.
* **Pedir cargas enteras solo a los estados sin masa:** no ayuda en ningún modelo calculado (el
  teorema habla de toda la red, y en E₈³(a) y D₁₀E₇²(a) los testigos ya son sin masa).

## Siguiente paso

* **La lectura de color de nivel 6 en un modelo real** (front-b-39): con `LevelSix` ya se
  comprueba en segundos que k₃ = k₂ = 6, k_Y = 10 y que no hay bosón X; lo que falta es una red con
  un SU(3) entero en una línea y antiquarks quirales en el sector ⅓.
* **La salida 2 para 11/3:** ¿confina el SU(2) oculto de E₈³(a) a una escala compatible, y qué
  espectro ligado deja? Es una pregunta de dinámica, abierta.

## Referencias

* A. N. Schellekens, Phys. Lett. B 237 (1990) 363, doi:10.1016/0370-2693(90)91190-M.
* A. Abbas, arXiv:hep-ph/9912244 (cita la condición de Schellekens).
* X.-G. Wen, E. Witten, Nucl. Phys. B 261 (1985) 651 (de memoria).
* *Remarks on Wilson lines, modular invariance and possible string relics in Calabi–Yau
  compactifications*, Phys. Lett. B 214 (1988) 55.
* W. Lerche, D. Lüst, A. N. Schellekens, *Chiral four-dimensional heterotic strings from
  self-dual lattices*, Nucl. Phys. B 287 (1987) 477 (de memoria).
* K. R. Dienes, A. E. Faraggi, J. March-Russell, arXiv:hep-th/9510223.
* P. Ginsparg, Phys. Lett. B 197 (1987) 139 (k_a g_a² = g²).
