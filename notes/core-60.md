# R950–R956 · El cierre E8 × E8 revisado con la regla de selección de la literatura

Registros R950–R956 (tarea #130). Autor `opus-5.5-high`, 17 de diciembre de 2026. Continúa
[core-58.md](core-58.md) (R930–R936: la regla correcta) y [core-59.md](core-59.md) (R940–R946:
P47). Código: [`src/strings4d/core_sixty.py`](../src/strings4d/core_sixty.py); script de las tablas:
[`scripts/core60_tables.py`](../scripts/core60_tables.py) → `tests/data/core60_tables.json` (unos
50 s con un proceso); pruebas rápidas: [`tests/test_core_sixty.py`](../tests/test_core_sixty.py)
(8 pruebas, ~10 s). Solo aparecen los primos 2 y 3.

## Respuesta corta

core-58 mostró que la regla «H» del repositorio no era la buena. La buena es la de la
literatura (arXiv:1107.2137, 1301.2322, 1308.3435; R930). core-59 revisó P47 (Spin(32)/Z2). Aquí
reviso el otro frente: el **punto E8 × E8 Z6-II con k_Y = 5/3** (D4 + E7 + E8, color y SU(2)_L
dentro de su(6)₁), cuyos acoplamientos (R671–R673, R751–R755) se calcularon con la regla H.

**El cierre E8 × E8 se mantiene. No se reabre ninguna puerta** (R956, *argumento físico apoyado
en código*):

* **SU(5) no se puede romper con vevs de campos, sea cual sea la regla** (R951, *comprobado por
  código, exacto*). Es teoría de grupos (R750): los 238 candidatos a vev son singletes de su(5) y
  la hipercarga vive dentro de su(5). Ningún acoplamiento nuevo cambia eso. Lo mismo vale para la
  igualdad doblete = triplete (R751).
* **Ningún acoplamiento de grado 3 cambia** (R950, R953). El Yukawa del top g·T·T_a·H^a y el
  cúbico de abajo son términos sin torcer, y esos pasan la regla de la literatura de forma exacta.
* **La degeneración top–charm sobrevive** (R952). La masa μ₀ = T̄·T que podría separarlos necesita
  grado ≥ 5 incluso con la regla más débil posible (solo momento H), así que μ₀/μ ≲ ε².
* **Los acoplamientos nuevos posibles** (grado 4–6) no cambian el patrón de sabor: m_c/m_t ≈ 1,
  m_s/m_b de orden uno y mezclas CKM de orden uno (R954).
* **Lo que puede desaparecer empeora las cosas, no las mejora**: 4 de las 10 masas de los pares
  5 + 5̄ vienen de cúbicos torcidos que la regla de la literatura podría quitar (R953).

Además: los Yukawas renormalizables de **P50a y P50b** (R855) no cambian con la regla de la
literatura (R955), y los vacíos del **punto E7** siguen planos hasta grado 8 (R552 sobrevive).

**Confianza:**

* **alta** en R950–R953 y R955: aritmética exacta sobre las reglas;
* **alta** en que el cierre no depende de la regla: SU(5) intacto es teoría de grupos;
* **media** en las cifras de R954: son medianas de un modelo con coeficientes al azar;
* **una salvedad de método**, explicada abajo: para este punto no se pueden calcular las cargas R
  corregidas, así que trabajo con **cotas** (un conjunto que contiene seguro a todos los términos
  permitidos) y no con la regla exacta.

## 1. El problema: faltan datos para la regla exacta

La regla de la literatura pide, para cada campo, su carga R corregida. En P47 eso se calcula
porque el modelo está construido como orbifold con vector de shift y líneas de Wilson: se conocen
los puntos fijos, los osciladores y las fases γ (core-58, R931).

El punto D4 + E7 + E8 es distinto. Es un **orbifold de red** (asimétrico), construido con el
método «chi-free» de core-26/core-30. De cada estado sabemos:

* su sector k (sin torcer, θ, θ², θ³, θ⁴);
* si no está torcido, su plano j;
* su peso gauge.

No sabemos su punto fijo, ni sus osciladores, ni su fase γ.

**Lo que sí se sabe con seguridad.** Sea r_B el momento H bosónico del estado (sin torcer en el
plano j: el vector unidad e_j; en θ^k: las partes fraccionarias de k·v, con v = (1/6, 1/3, −1/2)).
La carga R de verdad difiere de r_B en un **entero**, y ese entero solo puede ser distinto de cero
en los planos donde el estado está torcido:

* plano 1: torcido si k ≠ 0;
* plano 2: torcido si k = 1, 2, 4 o 5;
* plano 3: torcido si k es impar.

Para un término de n campos defino Δᵢ = (suma de r_B en el plano i) − 1. Por ejemplo, el cúbico
sin torcer U1·U2·U3 tiene r_B = (1,0,0) + (0,1,0) + (0,0,1) = (1,1,1), así que Δ = (0, 0, 0).

## 2. Tres cotas en lugar de una regla (R950)

Con esa información defino tres reglas (todas con ℤ6, es decir, la suma de los sectores es
múltiplo de 6, y con invariancia gauge):

* **«hmom»** (solo momento H): cada Δᵢ es un entero ≥ 0. Es la ecuación Hmomentum de
  arXiv:1107.2137 (Δᵢ es el número de osciladores ∂̄X̄ del plano i que aportan los cambios de
  cuadro). Vale en cualquier orbifold.
* **«litp»** (literatura, cota superior): hmom y, además, en cada plano donde **ningún** campo
  está torcido, Δᵢ ≡ 0 módulo (6, 3, 2). Ahí la carga R es exactamente r_B, sin correcciones. (En
  un plano así los bosones derechos son libres y los estados sin masa tienen p_R = 0; eso da
  incluso Δᵢ = 0, más fuerte.)
* **«lit0»** (referencia): hmom y Δᵢ ≡ 0 módulo (6, 3, 2) en **todos** los planos. Es la regla
  de la literatura en el caso particular en que todas las correcciones fueran cero.

**Por qué litp es una cota segura.** Todo término que permite la regla de la literatura pasa
litp, porque litp solo usa una parte de sus condiciones: quita la regla del grupo espacial y las
leyes R de los planos donde hay correcciones desconocidas. Consecuencia práctica:

* si un término **no** existe con litp (o con hmom), **no** existe con la regla de la literatura;
* el grado mínimo con litp es una **cota inferior** del grado de verdad.

**Inclusiones** (comprobadas en todos los multiconjuntos de (sector, plano) del espectro hasta
grado 7):

| regla | H | R | hmom | litp | lit0 |
|---|---|---|---|---|---|
| multiconjuntos permitidos | 218 | 10 | 462 | 378 | 24 |

H ⊂ litp ⊂ hmom y R ⊂ lit0 ⊂ litp, sin excepciones. La regla H es más estrecha que litp porque
pedía Δᵢ = 0 en los planos con 1 o 2 campos torcidos; eso solo lo podrían imponer las leyes R, que
aquí no conocemos. Por eso la regla H **no** era una cota segura en este punto, y R550 (que la
presentaba como «conservadora») queda sustituido por R950.

**Los cúbicos no cambian.** Con n = 3 la suma de los Δᵢ es n − 3 = 0, y como cada Δᵢ ≥ 0, todos
valen cero: las cinco reglas coinciden. Si además los tres campos están sin torcer, no hay ninguna
corrección y el cúbico pasa la regla de la literatura **exactamente**.

*Estado:* comprobado por código (`test_r950_rule_bracket_inclusions`).

## 3. El cierre no depende de la regla (R951)

El cierre de la ruta E8 × E8 Z6-II descansa en estos resultados:

* **R750:** en el punto 5/3 ningún vev de un campo rompe SU(5);
* **R710–R715:** no hay ruptura geométrica de orden 2 o 3 (desplazamientos, líneas de Wilson,
  módulos);
* **R760–R764:** las líneas de Wilson del E8 espectador no dan modelos consistentes, o dan
  k_Y ≥ 17/3;
* **R790–R793:** el intercambio E8 ↔ E8 es imposible en Z6-II;
* **R720:** el teorema k_Y = 5/3 + 4m;
* **R740–R744 y R800–R805:** el censo de Z6-II a nivel 1;
* **R813:** no hay SU(5) de nivel 2 en E8 × E8 Z6-II.

**Ninguno usa una regla de acoplamiento.** Son redes, teoría de grupos y suelos de hipercarga; lo
he comprobado leyendo su código (no llaman a `core_twentyeight.h_rule` ni a
`core_fortyeight.rules_ok`).

**R750 en concreto.** Un vev rompe una simetría solo si el campo tiene carga bajo ella. Los 238
singletes del Modelo Estándar con Y = 0 tienen las cuatro etiquetas de su(5) iguales a cero, y la
hipercarga es Y = (2/3)a₀ + (1/3)a₁ + a₂ + (1/2)a₃ en las etiquetas de su(5), en los 403 estados.
Un acoplamiento nuevo puede cambiar **qué** vacíos son planos, pero no puede dar carga de su(5) a
un singlete. Así que **la pregunta «¿hay acoplamientos nuevos que rompan SU(5) en un vacío plano?»
tiene respuesta no, con cualquier regla.**

*Estado:* comprobado por código (`test_r951_su5_unbreakable_whatever_the_rule`); la lista de
resultados sin regla es lectura del código.

## 4. El top y el sector del 10 (R952)

Recordatorio de core-40: las familias son tres 10 del plano 2 (T_a, triplete del SU(3) de
familia), más un 10 del plano 1 (T) con su pareja vectorial 1̄0 (T̄). El único cúbico de tipo
arriba es g·T·T_a·H^a. Uno de los cuatro 10 se casa con T̄, con masas μ = T̄·T_a (de los tres del
plano 2) y μ₀ = T̄·T (del plano 1). La cota de R753 es

  m_t − m_c ≤ 2 g |μ₀/μ| |h|,

donde h son las componentes del Higgs ligero en el plano 3. Si μ₀/μ es pequeño, top y charm pesan
casi lo mismo.

**Con las cotas nuevas:**

| término | H | hmom | litp | lit0 | ¿sin torcer? |
|---|---|---|---|---|---|
| T̄·T_a·φ (μ) | 3 | 3 | 3 | 3 | **sí**: exacto |
| T̄·T·φ…φ (μ₀) | 5 | **5** | 5 | ausente hasta 6 | no |
| g·T·T_a·H^a (top) | 3 | 3 | 3 | 3 | **sí**: exacto |

* μ es un cúbico U1·U2·U3 con un singlete del plano 3: existe con la regla de la literatura;
* μ₀ necesita grado ≥ 5 **incluso con solo el momento H**, la regla más débil. Así que
  μ₀/μ ≲ ε² con cualquier regla admisible (y puede ser aún menor);
* por tanto **m_t − m_c ≲ 2gε²|h|: la degeneración top–charm es robusta.**

También sobreviven R671 (36 tríos U1·U2·U3 con |y| = g; los U2·U2·U2 siguen prohibidos porque
Δ₁ = −1 < 0) y R672 (el tercer elemento de la familia, Q₂·u₂·H(θ²), sigue necesitando grado ≥ 6
con litp).

*Estado:* comprobado por código (`test_r952_top_and_ten_sector_robust`).

## 5. Las tablas completas (R953)

He repetido las tablas de core-40 (238 vevs, hasta 3 inserciones) con hmom, litp y lit0:

* **ninguna entrada de grado 3 cambia**;
* **litp baja 266 de las 1108 entradas** respecto a H, todas a grado 4–6, y **no sube ninguna**:
  * en las masas 5–5̄: 4 entradas pasan de 5 a 4 y 9 aparecen a grado 5 (en cada tabla, la de
    dobletes y la de tripletes);
  * 240 entradas de Yukawa (arriba y abajo) aparecen o bajan a grado 5–6;
* **lit0 sube o quita 604** de las entradas de H;
* **las tablas de dobletes y de tripletes son idénticas con todas las reglas** (es R751);
* **el rango estructural 5 × 5̄ es 10 con todas las reglas**, pero solo 6 de esas masas vienen de
  cúbicos sin torcer (seguras). Las otras 4 (los 5 del sector θ²) vienen de cúbicos torcidos, que
  la regla de la literatura podría quitar. Si los quita, quedan pares 5 + 5̄ ligeros de más: peor,
  no mejor;
* **R752** (la dirección de 12 vevs de R683): rango 6 hasta 6 inserciones con H, litp y hmom (5 con
  lit0). El «≤ 7 a todo orden» es la regla gauge, no cambia.

Con la regla de la literatura de verdad, cada entrada está entre litp (cota inferior del grado) y
«ausente». Las entradas que cambian entre H y litp son exactamente las que dependen de las
correcciones γ y de los osciladores, que no conocemos.

*Estado:* comprobado por código (`test_r953_tables_under_brackets`,
`test_r953_r752_direction_same_rank`).

## 6. Sabor (R954)

El modelo tropical de core-40: cada entrada de grado n vale c·ε^(n−3) con c un número O(1) al
azar; los cúbicos sin torcer llevan su valor exacto. Medianas con las tablas litp (60 semillas):

| ε | m_c/m_t | m_u/m_t | m_s/m_b | m_d/m_b | \|V_us\| | \|V_cb\| |
|---|---|---|---|---|---|---|
| 0,3 | 0,90 | 0,043 | 0,43 | 0,10 | 0,46 | 0,64 |
| 0,1 | 0,992 | 1,6·10⁻³ | 0,32 | 0,046 | 0,44 | 0,70 |
| 0,03 | 0,9993 | ~4·10⁻⁵ | 0,31 | 0,014 | 0,47 | 0,71 |
| medido | 0,0074 | 1,3·10⁻⁵ | ≈ 0,02 | ≈ 10⁻³ | 0,225 | 0,041 |

Es el mismo patrón que con la regla H (0,92 / 0,992 / 0,9993 para m_c/m_t). Con lit0 m_d/m_b
desaparece hasta el grado calculado: el «m_d/m_b ~ ε» de R754 depende de correcciones que no
conocemos.

**El escenario del 10 partido** (u^c₁ pesado puesto a mano; core-36 mostró que no existe a orden 2
o 3): m_c/m_t ≈ 2,7·ε³, pero m_u/m_c ≈ 0,33 (se mide 1,7·10⁻³). Falla igual que antes.

*Estado:* modelo numérico (`test_r954_textures_litp`). Sustituye a R754.

## 7. P50a, P50b y el punto E7 (R955, R552)

* **P50a y P50b** (Spin(32)/Z2, con línea de Wilson en el plano 2): los Yukawas renormalizables
  (10̄·10̄·5̄ arriba, 10̄·5·5 abajo) son **los mismos** con la regla H y con la de la literatura
  (`core_fiftyeight.use_rules`): P50a 4 θθθ⁴ + 2 θ³θ³U2 y 8 θθ²θ³; P50b 6 + 2 y 8. **El criterio (d)
  de R855, top permitido, sobrevive.** (*comprobado por código*, `test_r955_p50_cubics_unchanged`.)
* **El punto E7** (core-28): los vacíos citados de R551 y R553 no tienen ninguna fuente F hasta
  grado 8 ni siquiera con hmom, así que **siguen planos con la regla de la literatura**. R552
  sobrevive (nota `survives`) aunque R550, la definición de la regla H, queda sustituido.
  (*comprobado por código*, `test_r956_e7_vacua_still_flat`.)

## 8. Veredicto (R956)

**Con la regla de la literatura el cierre E8 × E8 se mantiene.**

* Ningún acoplamiento nuevo rompe SU(5): no puede, por teoría de grupos (R951).
* Los acoplamientos nuevos posibles empiezan en grado 4 y no tocan lo que decide el sabor: el
  cúbico del top, la degeneración top–charm (μ₀ necesita grado ≥ 5) y doblete = triplete.
* Los acoplamientos que pueden desaparecer son cúbicos torcidos; si desaparecen, quedan más pares
  ligeros, lo que empeora el punto.

Nada pasa de «falla» a «funciona». El único camino que quedaba abierto en E8 × E8 (romper SU(5)
de forma geométrica) ya estaba cerrado por resultados sin reglas de acoplamiento.

## 9. Resultados que usaban la regla antigua (parte 2 de la tarea)

**Ya revisados** (core-58, core-59 y esta nota):

* P47: R830–R835, R841 (d), R842, R860–R866, R880–R885 (core-59);
* P50a/P50b: R855 (d) (aquí), R900–R907 (core-58);
* punto 5/3 E8 × E8: R671–R673, R751–R755 (aquí);
* punto E7: R550, R552 (aquí).

**No revisados.** Ninguno cuenta para el veredicto D = 4 de hoy. Los clasifico por el tipo de
afirmación, con esta regla de monotonía: si un conjunto de términos permitidos A está dentro de
otro B, lo que se demuestra **ausente** con B es ausente con A, y lo que **existe** con A existe
con B.

1. **Con la regla H** (`core_twentyeight.h_rule` o `core_fortyeight.rules_ok` «H»):
   * **R553** (punto E7, vacío de tres familias, Yukawas cúbicos): los cúbicos no cambian; el punto
     está excluido por k_Y (131/48, R554; suelo 97/48, R600).
   * **R812, R814** (AFIU, planitud a todo orden porque «los monomios solo de U3 están
     prohibidos»): eso ya lo prohíbe el momento H solo (Δ₁ = −1 < 0), así que sobrevive con
     cualquier regla admisible (*argumento*); AFIU está muerto por el sextete (R822).
   * **R823, R825, R826** (top cúbico θ³θ³U2 en AFIU y en las variantes): cúbicos; comprobado en P47
     (R940) y en P50a/P50b (R955).
   * **R664 (c), R675**: cúbicos del top con momento H; los cúbicos no cambian.
2. **Con la regla más laxa «momento H solo en los cúbicos»** (core-18, core-20, core-25, core-29,
   core-31, core-34): R389, R412, R421, R422, R445, R460, R482, R500, R503, R543, R596, R610, R611.
   La regla de la literatura está **dentro** de esa regla laxa, así que:
   * las afirmaciones de **ausencia** («plano a todo orden por ausencia», «sin Yukawa a ningún
     orden», «nunca masivo») **sobreviven**;
   * las afirmaciones de **existencia** a grado ≥ 4 (masas a grado 4, rangos) pasan a ser cotas:
     el término podría no existir.
   Todos esos puntos están excluidos por suelos de k_Y o por número de familias (R600–R605, R620),
   no por acoplamientos.
3. **Con otra regla, derivada aparte** (`exotic_masses`, línea de Astra 9–11, R175–R226 en los
   puntos N(E6⁴)): usa leyes propias (reglas A, B, C de las simetrías de la red derecha). No es la
   regla H y no la he comparado con R930. Esos puntos no están en el camino actual.

## 10. Siguiente paso

1. **Volver a la línea 6A (core-57, V\*)** con la regla de la literatura desde el principio: es la
   única línea abierta que sale de la cadena D = 4.
2. **Si algún día se reabre el punto 5/3**, construir sus estados con puntos fijos y fases (como
   core-47 hace para Spin(32)/Z2) para tener la regla exacta en lugar de las cotas.
3. **Puntos de la lista 2**: solo si vuelven al camino; entonces revisar sus afirmaciones de
   existencia a grado ≥ 4.

## Referencias

* T. Kobayashi, S. L. Parameswaran, S. Ramos-Sánchez, I. Zavala, arXiv:1107.2137 (ec.
  Hmomentum; leído en core-58).
* N. G. Cabo Bizet, T. Kobayashi, D. K. Mayorga Peña, S. L. Parameswaran, M. Schmitz, I. Zavala,
  arXiv:1301.2322.
* H. P. Nilles, S. Ramos-Sánchez, M. Ratz, P. K. S. Vaudrevange, arXiv:1308.3435.
* Notas del repositorio: [core-28](core-28.md), [core-35](core-35.md), [core-40](core-40.md),
  [core-58](core-58.md), [core-59](core-59.md).
