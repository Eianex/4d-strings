# Frente A-21 · La línea de Wilson rompe SU(5), pero entonces las cargas dejan de ser enteras

Registros R1920–R1926 (issue #605). Autor `opus-5.5-high`, 18 de diciembre de 2026. Solo los primos
2 y 3. Código: [`src/strings4d/front_a21.py`](../src/strings4d/front_a21.py); pruebas:
[`tests/test_front_a21.py`](../tests/test_front_a21.py) (las rápidas, unos 20 s con una CPU;
`STRINGS4D_SLOW=1` añade el censo ℤ₃ completo y el motor exacto en tres modelos, unos cinco
minutos). Sin Lean. Continúa [front-a-19.md](front-a-19.md) (R1864, R1866) y usa el modelo
E₈³(a) de front-a-16/18 (motor `front_a16.engine("E8^3/a")`, primer levantamiento quiral).

## Resumen en siete frases

1. **El orden 3 es obligatorio para llegar al Modelo Estándar de un solo golpe.** Un elemento de
   orden 2 de SU(6) solo tiene dos autovalores, así que rompe SU(6) como mucho en dos bloques:
   SU(5) × U(1), SU(4) × SU(2) × U(1) o SU(3) × SU(3) × U(1). Hacen falta tres bloques (3 + 2 + 1),
   y eso pide fases 1, ω, ω² (ω = e^{2πi/3}): orden 3. En E₈ ⊃ SU(6) × SU(3) × SU(2) esa línea
   **rompe también el SU(3)′ de familia** (a SU(2)′ × U(1)). *(Demostración + código: R1920.)*
2. **Los sectores mixtos ya se pueden calcular.** Si el segundo generador g = e^{2πi A·p} actúa solo a
   la izquierda, el orbifold ℤ₆ × ℤₙ es el orbifold ℤ₆ (cíclico) de una red nueva Γ_A. Basta
   n·A² par y 6·A·V entero. El motor exacto lo confirma: cierre modular 3·10⁻¹⁵, N = 1, sin
   taquiones. *(Código: R1921.)*
3. **Dentro del E₈ visible no hay ninguna línea útil.** Todas las líneas consistentes de orden 2 o 3
   que viven solo en ese E₈ dejan un grupo de rango ≥ 7 (SU(6) × SU(3), SU(7) × SU(2),
   SO(12) × SU(2), E₆, E₇). Las 36 que darían el Modelo Estándar son inconsistentes.
   *(Código, censo completo: R1922.)*
4. **Con una pieza oculta sí sale el grupo exacto.** Si A tiene además una componente larga en el
   sector oculto, el grupo visible es **exactamente SU(3) × SU(2) × U(1)_Y con k_Y = 5/3**. El
   modelo es consistente (N = 1, sin taquiones, anomalías canceladas por Green–Schwarz).
   *(Motor exacto: R1923.)*
5. **Pero las cargas dejan de ser enteras, y esto es un teorema.** El vector de carga
   φ = Y + T₃ + t/3 (t = trialidad de color) es exactamente **una raíz de color menos el bosón X**
   de SU(5): φ = (a₁ + a₂) − r_X. Así que φ·A ≡ −r_X·A (mód 1) para toda línea que respete el
   color. Proyectar los bosones X (r_X·A no entero) **es lo mismo** que dar a cada estado de los
   sectores torcidos por g una carga Q + t/3 fraccionaria, ±⅓ (orden 3) o ½ (orden 2).
   *(Demostración en una línea + código en las 273 clases: R1924.)*
6. **Y las tres familias no sobreviven.** En los cuatro modelos exactos la parte con carga entera
   tiene a lo sumo un doblete de quarks neto, y aparecen estados quirales sin color con carga
   fraccionaria (dobletes con Y = 1/6, es decir Q = ⅔ y −⅓). *(Código: R1925.)*
7. **El cuadro grande.** La dicotomía de front-a-19 se cierra en tres ramas: Y en un GUT sin romper;
   Y fuera de las raíces (pared de k_Y); o Y en un GUT roto por línea de Wilson, y entonces hay
   cargas fraccionarias. El ℤ₂ del frente B (θ³ solo a la izquierda) es el desplazamiento 3V, que
   **no rompe nada**: por eso respeta las cargas y por eso no puede ser la línea de Wilson.
   *(Argumento físico: R1926.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1920 | Orden 2 ⇒ dos bloques; el MS de un golpe pide orden 3; en E₈ la línea ℤ₃ rompe también SU(3)′ | demostración + código |
| R1921 | ℤ₆ × ℤₙ con g solo a la izquierda = ℤ₆ de Γ_A; condición: n·A² par y 6A·V entero | código (motor exacto) |
| R1922 | Censo de las líneas dentro del E₈ visible: rango ≥ 7, ninguna da el MS | código |
| R1923 | Con pieza oculta: SU(3) × SU(2) × U(1)_Y exacto, k_Y = 5/3, N = 1, sin anomalías | código (motor exacto) |
| R1924 | φ = (a₁ + a₂) − r_X ⇒ romper SU(5) ⇔ cargas fraccionarias en los sectores de g | demostración + código |
| R1925 | En los modelos exactos: |Q neto con carga entera| ≤ 1, exóticos quirales fraccionarios | código (4 modelos) + argumento |
| R1926 | Tricotomía; el ℤ₂ del frente B no rompe nada; siguiente paso | argumento físico |

## 1. Lo básico

* **Qué es una línea de Wilson aquí.** En el marco de desplazamiento el giro θ actúa a la izquierda
  como una fase e^{2πi V·p} sobre el momento p de cada estado (V = vector de desplazamiento) y a la
  derecha como el giro Z6-II. Un segundo generador g = e^{2πi A·p} con un vector A nuevo, que
  **solo** actúa a la izquierda, multiplica cada estado por una fase. Un bosón gauge de raíz r
  sobrevive si r·V y r·A son enteros. Así una fase bien elegida elimina parte de los bosones de
  SU(6) sin necesitar ningún campo adjunto (que en nivel uno no existe, R1864). Es el mecanismo de
  los «orbifold GUT».
* **Fases y bloques.** Un elemento diagonal de SU(6) con fases (e^{2πi a₁}, …, e^{2πi a₆}) deja
  sin romper las rotaciones entre entradas con la misma fase. Con color en 1, 2, 3, isospín en 4, 5
  y la sexta entrada aparte, el patrón que queremos es (a, a, a, b, b, c) con a, b, c distintos
  módulo 1.
* **Dos números que miden la carga.** La hipercarga es Y = y·p con k_Y = 2|y|² (5/3 en SU(5)). El
  **vector de carga** φ = y + b/2 + (a₁ + 2a₂)/3 (b la raíz de SU(2), a₁, a₂ las de color) da
  φ·p = Q + t/3: la carga eléctrica del miembro de arriba del doblete más un tercio de la trialidad
  de color. En el Modelo Estándar siempre es entera: u: ⅔ + ⅓ = 1; d: −⅓ + ⅓ = 0; e: −1 + 0 = −1;
  ū: −⅔ + ⅔ = 0. Un estado con φ·p no entero tiene carga eléctrica fraccionaria si no tiene color.

## 2. R1920: por qué el orden 3

**Enunciado.** Sea g ∈ SU(6) que conmuta con SU(3)_C × SU(2)_L × U(1)_Y₅, de orden adjunto n.

1. Si n = 2, g rompe SU(6) a SU(5) × U(1), SU(4) × SU(2) × U(1) o SU(3) × SU(3) × U(1), nunca al
   Modelo Estándar.
2. Si n = 3, el patrón (0, ⅓, ⅔) da SU(3) × SU(2) × U(1)².
3. Dentro de la red de raíces de A₅ dividida por 3 ese patrón no existe. En E₈ ⊃ SU(6) × SU(3)′ ×
   SU(2) la clase de pesos que lo permite va pegada a un peso de SU(3)′, así que la línea **rompe
   también SU(3)′** (el grupo gauge de familia de front-a-18).

**Demostración.** (1) g² central ⇒ los autovalores de g son λ·(±1): dos valores, dos bloques. (2)
Directo. (3) Con 3A = (x, x, x, y, y, z) entero y de suma cero, 3x + 2y + z = 0 implica
z ≡ −2y ≡ y (mód 3): la quinta y la sexta entrada tienen la misma fase, así que solo cabe
SU(3) × SU(3) × U(1). Para separar y de z hace falta un 3A con componente en la clase 2 (o 4) de
A₅. En la descomposición 248 = (35,1,1) + (1,8,1) + (1,1,3) + (20,1,2) + (15,3,1) + (15̄,3̄,1) +
(6,3̄,2) + (6̄,3,2) la clase 2 de A₅ siempre va con la clase 1 de A₂. Así que la componente de A en
SU(3)′ es un tercio de un peso de clase 1, que no es un peso, y alguna raíz de SU(3)′ tiene producto
fraccionario con A. ∎

Por código (`su6_breakings`, `root_lattice_wilson_lines`, `projection_census`): de las 3⁸ − 1 = 6560
clases de E₈/3, **54** rompen por proyección a exactamente SU(3)_C × SU(2)_L × SU(2)′ × U(1)⁴ con Y₅
conmutando, y ninguna de las 255 clases de E₈/2 lo hace.

## 3. R1921: el truco que calcula los sectores mixtos

El grupo ℤ₆ × ℤ₃ no es cíclico, y front-b-33 (R1734) no pudo calcular sus sectores mixtos
(θᵏgᵐ con k, m ≠ 0) con el motor cíclico. Pero si g solo actúa a la izquierda:

* **Primero g, luego θ.** El orbifold por g de la red Γ es otra red par y autodual,
  Γ_A = {λ + mA : λ ∈ Γ, A·λ + mA²/2 ∈ ℤ}. Es par porque (λ + mA)² = λ² + 2mj con j entero. Hace
  falta nA² par (independiente del representante de A).
* **θ conserva Γ_A**, porque A no tiene parte derecha y θ es la identidad a la izquierda en este
  marco. Así que el modelo ℤ₆ × ℤₙ **es** el orbifold ℤ₆ de Γ_A, y el motor exacto de front-a-3
  (que comprueba el cierre bajo S y T y que cada proyección sea un entero no negativo) lo calcula
  entero: sectores mixtos incluidos.
* **Condición de consistencia.** θ debe seguir teniendo orden 6 en Γ_A: 6·A·V ∈ ℤ, que no depende
  del representante (6V·λ ∈ ℤ). La condición «de libro» mcd(6, n)·A·V ∈ ℤ sí depende del
  representante (A → A + λ cambia A·V en V·λ ∈ ℤ/6) y falla. El motor exacto lo confirma: rechaza
  (proyecciones no enteras) las tres líneas probadas con 6A·V no entero (6A·V = ½, −5/3, −4/3) y
  acepta las once probadas con 6A·V entero, una de ellas de orden 2 con 2A·V = −5/3 no entero.
* **Torsión discreta.** V → V + τ con τ ∈ Γ y A·τ = j/n no cambia θ en Γ pero sí en Γ_A: son los
  n modelos de torsión discreta.
* **Consecuencia.** Si A vive en una parte unimodular de Γ que se separa (aquí el E₈ visible, que
  el plano F no toca), Γ_A ≅ Γ, y la línea de Wilson es solo **otro desplazamiento V′ del mismo
  modelo cíclico**. Las líneas confinadas a ese E₈ no son modelos nuevos de verdad, sino
  desplazamientos fuera de la familia «Kostant + parte fija» del censo de front-a-12.

## 4. R1922: dentro del E₈ visible no hay salida

Censo completo (`block_census`) de las clases A ∈ E₈/n con nA² par y todas las torsiones:

| n | grupos del bloque visible (consistentes) | ¿MS con Y₅? |
|---|---|---|
| 2 | SU(6) × SU(3), SU(7) × SU(2), SO(12) × SU(2), E₆ | ninguno |
| 3 | SU(6) × SU(3), SU(7) × SU(2), SO(12) × SU(2), E₆, E₇ | ninguno |

Las 36 (clase, torsión) de orden 3 que darían SU(3) × SU(2) con Y₅ conmutando tienen todas 6A·V no
entero. Y la de orden 2 con el patrón de Pati–Salam (A = (−½, −½, −½, 1, 1, −½) en la base de
pesos) es consistente, pero el coseto de A añade raíces nuevas y el bloque **se agranda** a
SU(7) × SU(2) en lugar de romperse.

## 5. R1923: con una pieza oculta sale el grupo exacto

Con A = A₁ + A_r, la parte oculta A_r ∈ K_rest/3 (K_rest = la parte izquierda de Γ fuera del E₈
visible, rango 14, determinante 12) arregla las dos condiciones. Si la clase de A_r es «profunda»
(todos sus representantes son largos), el coseto de A no aporta ninguna raíz que toque el bloque
visible, y la ruptura es por pura proyección. De 54 × 40 muestras al azar, 915 (A, torsión) dan el
grupo visible **exactamente** SU(3)_C × SU(2)_L × U(1)_Y₅ (color = un factor A₂ entero,
isospín = un A₁ entero, Y₅ conmuta con todas las raíces). Las más simétricas conservan
SU(3)³ × SU(2)² ocultos y un SU(2)′ de familia: grupo SU(3)⁴ × SU(2)⁴ × U(1)⁶.

**El modelo de muestra** (`MODEL_A`): parte visible con coeficientes de SU(6) (1, 1, 1, 4, −5, −2)/9
(fases 0, ⅓, ⅔ en color, isospín y sexta entrada), |A₁|² = 8/9; parte oculta |A_r|² = 16/9;
|A|² = 8/3, sin torsión. Motor exacto: cierre modular 3·10⁻¹⁵, N = 1, sin taquiones, grupo
SU(3)⁴ × SU(2)⁴ × U(1)⁶, anomalías cúbicas nulas y una sola U(1) anómala con cociente
Green–Schwarz universal. **k_Y = 2|y₅|² = 5/3** (sin²θ_W = 3/8 en la escala de la cuerda, el valor
de SU(5)).

Si A_r es corta, el coseto pega el color a raíces ocultas y aparecen un SU(6)′ o SU(4)/SU(5) que
cruzan bloques (ejemplos en el código). Por eso hace falta la clase profunda.

## 6. R1924: el teorema de las cargas

**Enunciado.** φ + r_X = a₁ + a₂, con r_X = e₁ − e₄ la raíz del bosón X de SU(5), de cargas
(3, 2, −5/6). Por tanto, para todo A con A·a₁, A·a₂ ∈ ℤ:

  **φ·A ≡ −r_X·A (mód 1).**

**Consecuencia.** Romper SU(5) → MS con la línea (quitar los bosones X, r_X·A ∉ ℤ) equivale a
φ·A ∉ ℤ. Como φ es un vector de la red (φ ∈ E₈ visible ⊂ Γ, y Γ es autodual), en el modelo
original todo estado tiene φ·p entero. En Γ_A los estados del coseto m tienen
φ·(λ + mA) ≡ mφ·A: **todos** los estados de los sectores torcidos por g (m ≠ 0) tienen Q + t/3
fraccionario. Es ±⅓ para orden 3 y ½ para orden 2. El orden no importa, la parte oculta tampoco.

**Demostración de la identidad.** Sobre los seis pesos del 6, φ·e_i = (0, 0, −1, 1, 0, 0) (por
ejemplo e₄, el miembro de arriba del doblete con Y = ½: ½ + ½ + 0 = 1; e₃, un triplete de color
con Y = −⅓ y trialidad (a₁ + 2a₂)·e₃ = −2: −⅓ − ⅔ = −1). Y r_X·e_i = (1, 0, 0, −1, 0, 0).
Su suma (1, 0, −1, 0, 0, 0) es la de e₁ − e₃ = a₁ + a₂, y las tres son combinaciones de los e_i,
así que φ + r_X = a₁ + a₂ (comprobado en coordenadas:
`test_r1924_charge_vector_is_minus_the_leptoquark_mod_colour`). Como A·(a₁ + a₂) ∈ ℤ, la identidad
sigue. ∎ Comprobado en las 31 + 242 clases de E₈/2 y E₈/3 que
conmutan con SU(3) × SU(2): en todas, «rompe SU(5)» ⇔ «φ·A fraccionario».

Es la versión de red del teorema de Wen y Witten (X.-G. Wen, E. Witten, *Electric and magnetic
charges in superstring models*, Nucl. Phys. B261 (1985) 651) y de Schellekens
(A. N. Schellekens, *Electric charge quantization in string theory*, Phys. Lett. B237 (1990) 363):
con la normalización de SU(5) y un GUT roto sin adjunto, hay estados con carga fraccionaria (ambas
referencias de memoria). Aquí se ve de dónde salen: el bosón X y la carga fraccionaria son el mismo
vector, salvo una raíz de color.

## 7. R1925: las familias no sobreviven

Motor exacto en cuatro modelos con el grupo exacto (tres torsiones de una clase y otra clase):

| modelo | Q neto, todo | Q neto, solo carga entera | exóticos fraccionarios quirales (ejemplo) |
|---|---|---|---|
| 0 | −1 | −1 | 9 (1, 2)_{1/6}, 15 (1, 1)_{1/3}, … |
| 1 | −1 | −1 | 3 (1, 2)_{1/6}, 6 (1, 1)_{1/3}, … |
| 2 | −1 | −1 | 9 (1, 2)_{1/6}, 15 (1, 1)_{1/3}, … |
| 3 | 0 (un Q y un (3̄, 2)_{1/6}) | +1 | 6 (1, 2)_{−1/6}, 18 (1, 1)_{−1/3}, … |

(−1 = un Q̄.) Ninguno tiene tres familias. **Por qué (argumento):** los estados con carga entera
son los del coseto m = 0, es decir, el espectro viejo proyectado por g. Dentro de un mismo 10 de
SU(5), Q y u^c tienen fases de g que difieren en e^{2πi r_X·A} ≠ 1, y la parte en SU(3)′ (rota
por R1920) reparte los tres miembros de familia en 2 + 1. Así que Q y u^c de una misma familia no
sobreviven juntos. En los orbifolds geométricos las piezas que faltan vienen de los sectores
torcidos por g; aquí esos sectores son exactamente los fraccionarios (R1924).

## 8. R1926: el cuadro grande

* **Tres ramas en lugar de dos.** (i) Y dentro de un factor simple sin romper (SU(5) ⊂ SU(6)):
  k_Y = 5/3, tres familias exactas, pero sin ruptura en nivel uno (R1864). (ii) Y fuera de las
  raíces: se rompe bien, pero k_Y ≥ 5/3 y en la práctica 11/3 (R1862). (iii) **Nuevo:** Y dentro de
  un factor roto por una línea de Wilson: grupo exacto y k_Y = 5/3, pero cargas fraccionarias en los
  sectores de g y las familias rotas (R1924, R1925).
* **¿2 o 3?** Para el Modelo Estándar de un golpe, 3 es obligatorio (R1920). El 2 solo llega en dos
  pasos (Pati–Salam o trinificación + un vev singlete de SU(5)), y en E₈³(a) ni eso: las líneas de
  orden 2 confinadas agrandan el grupo. La carga fraccionaria es exactamente 1/n: tercios para la
  línea de orden 3, medios para la de orden 2. Los dos primos aparecen, pero como denominadores
  de carga, no como salida.
* **Relación con el frente B.** El ℤ₂ de front-b-33 es θ³ actuando solo a la izquierda. En este
  marco es la línea A = 3V, y 3V·r es entero para toda raíz no rota (`test_r1926_front_b_z2_is_gauge_blind`):
  **no rompe ningún grupo gauge** y respeta las cargas (φ·3V ∈ ℤ). El ℤ₂ que hace quiral el
  sector ⅓ y la línea que rompería SU(6) son, pues, objetos distintos. El grupo ℤ₆ × ℤ₂ del
  frente B es «seguro» para las cargas justamente porque no toca el gauge. Idea por comprobar:
  combinar los dos, ⟨θ, θ³_L, g_A⟩ = ℤ₆ × ℤ₂ × ℤ₃ ≅ ℤ₆ × ℤ₆, con un segundo generador de orden 6 que
  sería «½ del frente B + ⅓ de la línea». No resuelve R1924 (que no depende del orden), así que no
  lo he calculado.

## 9. Callejones (avisados pronto)

* Línea de orden 2 de Pati–Salam dentro del E₈ visible: consistente, pero agranda a SU(7) × SU(2).
* Líneas de orden 3 confinadas al E₈ visible que dan el MS: las 36 son inconsistentes (6A·V ∉ ℤ).
* Pieza oculta corta: el color se pega a raíces ocultas (SU(4), SU(5), SU(6)′ entre bloques).
* **La salida «orbifold GUT» en nivel uno con k_Y = 5/3: cerrada por R1924** salvo que los estados
  fraccionarios sean masivos. Aquí son sin masa y quirales en los cuatro modelos, y el teorema dice
  que el coseto de g entero es fraccionario.

## 10. Siguiente paso concreto

1. **Hipercarga con componente oculta.** Y = Y₅ + y_h con y_h en las U(1) ocultas y
   y_h·A_r ≡ ⅓ puede devolver cargas enteras a los sectores de g, a cambio de k_Y = 5/3 + 2|y_h|².
   Pregunta: ¿cuál es el k_Y mínimo? Si cae entre 5/3 y 11/3 (por ejemplo cerca de 3, el valor que
   ya encajaba a un lazo en front-a-6), sería la primera rama con grupo exacto, cargas enteras y
   k_Y menor que la pared. Es un problema de mínimo en una red (rango 6), barato.
2. Contar familias con esa Y en los modelos exactos ya construidos (el código está listo).

## Referencias

* L. E. Ibáñez, H. P. Nilles, F. Quevedo, *Orbifolds and Wilson lines*, Phys. Lett. B187 (1987) 25
  (de memoria).
* A. Font, L. E. Ibáñez, F. Quevedo, *Z_N × Z_M orbifolds and discrete torsion*, Phys. Lett. B217
  (1989) 272 (de memoria).
* X.-G. Wen, E. Witten, Nucl. Phys. B261 (1985) 651; A. N. Schellekens, Phys. Lett. B237 (1990)
  363 (de memoria).
* Y. Kawamura, *Triplet-doublet splitting, proton stability and extra dimension*,
  arXiv:hep-ph/0012125 (orbifold GUT).
