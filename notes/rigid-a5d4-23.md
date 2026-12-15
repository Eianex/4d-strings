# A5⁴D4 #23: fuentes F a todos los órdenes, el SU(3) oculto de los quarks, acoplamientos y A3⁸ #9

*opus-5.5-high (subagente), 2026-12-15. Sigue a `notes/rigid-census-vacua.md` (R074, §6–§7) y usa el
método de `notes/rigid-wl-sm-vacua.md` (R071/R072). Código: `src/strings4d/rigid_a5d4_23.py`. Test:
`tests/test_rigid_a5d4_23.py` (6 tests, exactos, unos 5 min en total con la máquina cargada; uno
más, lento, sólo con `STRINGS4D_SLOW=1`). Guiones y registros: `agents/opus-5.5-high/rigid/a5d4-23/`
(ver su README). Resultados R075–R079.*

## Resumen

- **Las cuatro fuentes de grado 5 del vacío de 7 vevs pasan todas las reglas de selección conocidas**
  (R075, `numerical`, exacto).
  - Cada estado sin masa del modelo es **un único vértice de red**. Cada carga tiene exactamente un
    momento derecho, que es su etiqueta de punto fijo, y un momento H. Así, la regla de bloque ya
    contiene la regla del grupo espacial con las etiquetas de punto fijo.
  - Las cuatro fuentes ψ·φ⁴ conservan exactamente:
    - el momento izquierdo (gauge);
    - la torsión (suma 6);
    - la carga R (h_total = (1, 2, 2), entero ≥ 1);
    - el momento derecho, con exactamente un operador de cambio de imagen en el plano A2 y otro en el
      plano −1.
  - Además pasan la **invariancia gauge no abeliana completa** con simetría de Bose. Tres de las
    vevs son componentes de un mismo (2,2,2) de SU(2)³, y aun así la proyección simetrizada sobre los
    invariantes no se anula.
  - El coeficiente queda reducido a una integral de Koba–Nielsen sobre dos posiciones que ninguna
    regla anula. Que no se anule es `heuristic`.
- **Todas las torres del vacío, a todos los órdenes** (R075, `numerical`, exacto).
  - Con núcleo 1, las fuentes de un campo forman una torre ψ·Πφ^{n₁}·I^t, y cada condición de las
    reglas se mueve linealmente con t.
  - Las condiciones de congruencia (torsión, h entero, las del plano A2) dependen sólo de t mod 6.
    Una torre que falla una congruencia en las seis clases está muerta a todo orden.
  - De las 22 torres, **13 están muertas a todo orden** y 9 pasan (grados más bajos 5, 5, 5, 5, 8, 14,
    14, 14, 14). Las potencias I^t están muertas (A2 mod 3).
- **Hay 68 vacíos de núcleo 1 sin ninguna fuente que pase las reglas, a ningún orden** (R078,
  `numerical`, búsqueda exhaustiva más certificados exactos; §3, §5b).
  - Los vacíos de núcleo 1 que dejan exactamente SM × SU(3) × SU(6)² son exactamente los **circuitos
    positivos de 7 de los 45 singletes con Y = 0**. Los 45 generan sólo 6 dimensiones.
  - Se enumeraron todos: **138 812 circuitos positivos, de los cuales 88 988 no tienen conflictos.**
  - **68 de ellos no tienen ninguna fuente que pase las reglas a ningún orden.** Son vacíos D-planos,
    sin conflictos, de núcleo 1, que dejan exactamente SM × SU(3)_h × SU(6)² y son **F-planos a todo
    orden según todas las reglas conocidas**. Varios tienen además los 7 |vev|² iguales.
  - En los demás circuitos, el grado más bajo con una fuente que pasa es: 3 en 72 256, 5 en 14 840, y
    7 a 14 en 1 824.
  - Cada fuente de los 68 está muerta, o bien por una congruencia, o bien por un **certificado
    lineal exacto**: el momento derecho que falta queda fuera del cono de los momentos de cambio de
    imagen con un margen positivo que no decrece.
- **El "color diagonal" no existe** (R076, `numerical`, exacto).
  - El color SU(3)_c y el SU(3) oculto son **dos factores SU(3) distintos** del grupo 4D, los dos de
    nivel 1.
  - Todo peso coloreado es un (3, 3) o un (3̄, 3̄) de SU(3)_c × SU(3)_h. Ningún singlete de color
    lleva carga de SU(3)_h, ningún estado coloreado tiene Y = 0, y los dos SU(6) no actúan sobre
    ningún estado sin masa (son Yang–Mills supersimétrico puro).
  - Por tanto:
    - no hay ningún campo (3, 3̄) que rompa a la diagonal (g, g);
    - un vev de un (3, 3) o (3̄, 3̄) daría la diagonal torcida (g, ḡ), bajo la que cada quark se
      vuelve 3 ⊗ 3̄ = 8 + 1 (octetes y singletes, no tripletes), y además rompe Y;
    - **ningún vev que respete el color puede romper SU(3)_h.**
- **Lo que significa un SU(3)_h sin romper** (R076: `numerical` para el contenido, `heuristic` para la
  física).
  - Los dos SU(3) ven exactamente la misma materia y empiezan con el mismo acoplamiento. Corren igual
    y el oculto se haría fuerte a la misma escala que QCD.
  - El índice oculto es el índice de familia: las tres familias de quarks son un triplete de SU(3)_h.
    Con SU(3)_h sin romper, el acoplamiento de Yukawa Q·u^c·H tiene un único invariante, δ en el
    índice de familia. Entonces **u, c y t tendrían la misma masa**, en contra de lo medido.
  - En este vacío el modelo describe un "QCD doble": quarks ligados por dos fuerzas fuertes iguales.
    Para la física observada hace falta otro mecanismo (ver §6).
- **Fenomenología del vacío de 7 vevs, a todos los órdenes** (R077, `numerical`, exacto; reglas
  como condiciones necesarias).
  - Espectro ligero: 3 familias, más 2 pares de dobletes tipo Higgs, 2 pares de singletes cargados y
    un par vectorial (3, 3)_{−1/3} + (3̄, 3̄)_{1/3}.
  - **μ = 0 a todo orden** para los dos H_u ligeros.
  - El Yukawa del top aparece por primera vez en **grado 9** (Q·u^c·H_u·φ⁶), y el siguiente en grado
    20.
  - El doblete ligero con Y = −1/2 que nunca toma masa no tiene acoplamiento tipo bottom con los d^c
    ligeros a ningún orden.
  - **Q·Q·Q·L está prohibido a todo orden** por invariancia gauge más simetría de Bose. Hay un solo
    multiplete Q, y los tensores ε de color y de familia son los dos antisimétricos.
  - u^c·u^c·d^c·e^c con los u^c y d^c ligeros tampoco aparece.
  - Sí aparece u^c·d^c·d^c (violación de B) en grado 5.
- **A3⁸ #9** (R079, `numerical`, exacto).
  - Cargas eléctricas enteras, k_Y = 11/3, ningún estado sin masa cargado bajo el SU(2)² oculto
    (Yang–Mills puro): no tiene el problema del SU(3) oculto.
  - Se encontraron 18 vacíos de núcleo 1 con 17 vevs, D-planos, que dejan exactamente
    SM × SU(2)². **Todos tienen fuentes cúbicas que pasan las reglas.**

## 1. Desde lo básico: reglas, torres y por qué "a todo orden" es demostrable

**Los ingredientes.** Un vacío supersimétrico necesita F_ψ = ∂W/∂ψ = 0 para cada campo ψ. Con sólo
las vevs φ_i encendidas, a F_ψ contribuye un término ψ·Πφ_i^{n_i} (una sola ψ) si es invariante gauge:
q_ψ + Σ n_i s_i = 0, con n_i enteros ≥ 0 (s_i es el vector de 22 cargas de φ_i). Un término puede
estar permitido por las cargas y aun así tener coeficiente cero. Las **reglas de selección** son
condiciones necesarias para que el coeficiente no sea cero:

- *torsión (grupo puntual)*: la suma de los sectores torcidos k (θ^k) de los campos es 0 mod 6;
- *momento H (carga R)*: para un término cúbico, los momentos H suman (1, 1, 1). Para grado mayor,
  los "h totales" de los tres planos, h = (h₁, h₂, h₃), deben ser enteros ≥ 1. Así, h_i − 1 es el
  número de operadores de cambio de imagen (PCO) en el plano i;
- *bloque de astra (grupo espacial)*: el momento derecho total que falta, "need", lo tienen que
  aportar exactamente esos PCO, cada uno con un momento de norma 2 del plano A2 o del D4
  (`class_v_sources.factor_allowed`).

**El grupo espacial y las etiquetas de punto fijo.** En el modelo rígido los seis ejes internos no
son un toro geométrico. Son la parte derecha de una red de Narain (`notes/rigid-wilson-lines.md` §1).
Los 12 "puntos fijos" del Z6-II son las 12 clases de pegado de la red izquierda. En el marco de fases
(`niemeier_a5d4_cubic.PhaseVertices`) cada estado sin masa es un vértice e^{ip·X} con un momento
izquierdo (sus cargas), un momento derecho (su etiqueta de punto fijo) y un momento H. **Para
A5⁴D4 #23 se comprobó que cada carga tiene exactamente un vértice** (256 cargas, 256 vértices). Por
tanto la etiqueta de punto fijo la fija la carga, y la conservación del momento derecho del bloque de
astra *es* la regla del grupo espacial con las etiquetas de punto fijo. En una CFT de bosones libres
las únicas reglas exactas son las conservaciones de momento (izquierdo, derecho y H, con los PCO).
Todas están incluidas. Status: `numerical`, exacto
(`test_degree_five_sources_pass_every_rule_and_full_gauge_invariance`).

**Separar congruencias y desigualdades.** La regla de bloque son dos tipos de condiciones:

- *congruencias*:
  - la torsión mod 6;
  - h entero;
  - en el plano A2, need = (x, y, z) con x + y + z = 0 y x, y múltiplos de 6;
  - "total" = (h₂ − 1) + y/6 − x/6 divisible por 3;
- *desigualdades*:
  - h ≥ 1;
  - las cuentas del plano A2 no negativas;
  - need en el plano D4 alcanzable con h₁ − 1 y h₃ − 1 momentos de PCO.

**Torres.** Con núcleo 1 los únicos monomios de vevs invariantes son las potencias de I = Πφ_i^{n₀,i}.
Las fuentes de un campo ψ son una sola torre ψ·Πφ^{n₁}·I^t (t = 0, 1, 2, …). Multiplicar por I suma
a la torsión, a h y a need siempre la misma cantidad. Por tanto **cada congruencia depende sólo de
t mod 6**, porque todas tienen periodo que divide a 6. Si las seis clases t = 0, …, 5 fallan alguna
congruencia, la torre está **muerta a todo orden**: es una prueba, no una búsqueda. Si una clase pasa
las congruencias, se prueban sus miembros hasta un grado máximo ("viva" si ninguno pasa todavía). Es
`KernelOne.classify`. Ejemplo del vacío de 7 vevs (n₀ = (3, 1, 3, 4, 3, 2, 2)):

- I tiene h = (4, 8, 6) y need en A2 = (12, 0, −12);
- total(I^t) = (8t − 1) + 0 − 2t = 6t − 1 ≡ 2 (mod 3);
- así que ninguna potencia I^t pasa: la regla A2 mod 3 las mata a todas.

## 2. Tarea 1: las fuentes de grado 5 (R075)

**El vacío** (R074): 7 singletes con Y = 0, |vev|² = (3, 1, 3, 4, 3, 2, 2), D-plano sin término FI,
núcleo 1, deja exactamente SU(3) × SU(2) × U(1)_Y × SU(3)_h × SU(6)².

**Clasificación a todo orden de sus 22 torres** (`test_all_order_towers_of_the_seven_vev_vacuum`):

| destino | torres | por qué |
|---|---|---|
| muertas a todo orden | 13 | todas fallan "A2 mod 3" en las seis clases |
| pasan | 9 | grados más bajos 5, 5, 5, 5, 8, 14, 14, 14, 14 |
| potencias I^t | muertas | A2 mod 3 |

**Las cuatro fuentes de grado 5.** Las cuatro son ψ·φ_a·φ_b·φ_c·φ_d:

- ψ y tres de las vevs vienen del sector θ¹ y son (2,2,2) de tres factores SU(2) de G;
- la cuarta vev, de θ², es singlete.

Todas tienen:

- torsiones 1 + 1 + 1 + 1 + 2 = 6;
- h_total = (1, 2, 2): un PCO en el plano A2 y uno en el plano −1;
- need = (6, 0, −6 | 0, 0, 6, 6) en sextos (en la primera; las otras son iguales): una raíz de A2 y
  una raíz de D4, cada una de norma 2. Es exactamente lo que aportan los dos PCO.

**Invariancia gauge no abeliana completa.** La prueba de cargas sólo mira el toro maximal (Cartan).
Ahora se exige además que el producto simetrizado de los estados tenga proyección no nula sobre los
invariantes del grupo completo (`invariant_component`). La simetrización es sobre los campos de un
mismo multiplete, porque los supercampos quirales conmutan.

- Las 7 vevs viven en multipletes con multiplicidades (3, 2, 1, 1): las vevs 0, 4 y 6 son tres
  componentes de un mismo (2,2,2) de SU(2)³.
  - No hay conflicto D: difieren en dos o tres etiquetas SU(2) a la vez, y ningún generador las une.
- Para las cuatro fuentes la proyección simetrizada **no se anula**. Status: `numerical`
  (proyectores en float64 sobre matrices enteras pequeñas, tolerancia 1e-8).

**El coeficiente, hasta donde llega el cálculo.** En el marco de fases todos los vértices son
exponenciales de bosones libres. El término de grado 5 de W viene de la amplitud de 5 puntos en la
esfera, con dos PCO (h − 1 = (0, 1, 1)). La parte de PCO que aporta la raíz de A2 y la de D4 es una
exponencial más. Entonces el correlador es Π (z_i − z_j)^{p_i·p_j} × (antiholomorfo), con todos los
momentos conservados, y no hay ningún cero algebraico. El coeficiente es una integral de
Koba–Nielsen sobre las dos posiciones libres. No se calculó: es una suma de productos de funciones Γ
vía KLT. Que no se anula es `heuristic`: es lo genérico, y ninguna regla conocida lo impide.

**Consecuencia.** F_ψ = φ^{n₁}(λ₀ + λ₁ I + λ₂ I² + …) para cada una de las 9 ψ con torre viva. Anularlas
todas a la vez con un solo número I pediría que 9 polinomios genéricos compartan una raíz. **El vacío
no es supersimétrico a todo orden** salvo que los coeficientes se anulen por una razón que no está en
las reglas. La ruptura entra con F ~ λ⟨φ⟩⁴/M_s², suprimida por ⟨φ⟩³/M_s³ respecto a un término cúbico.
Status: `heuristic`.

## 3. Tarea 1b: todos los vacíos de núcleo 1 (R078)

**Por qué la búsqueda puede ser completa.** Los 45 singletes con Y = 0 generan un espacio W de
dimensión 6 exactamente. El grupo que queda sin romper depende sólo del espacio que generan las
vevs. Un soporte con núcleo 1 y k vevs genera k − 1 dimensiones, así que deja exactamente
SM × SU(3) × SU(6)² sólo si k = 7 y genera W. La D-planitud sin FI pide un vector del núcleo
positivo. Así, **los vacíos de núcleo 1 del modelo con ese grupo son exactamente los circuitos
positivos de tamaño 7**: 7 vectores con una sola relación, de coeficientes todos positivos. Los
circuitos con conflicto se descartan, porque los términos D no diagonales no se anulan.

**Enumeración** (`circ2.py`):

- se recorren los 8 145 060 subconjuntos de 6 (float, lotes con numpy);
- para cada base, los otros 39 vectores con todos los coeficientes negativos cierran un circuito
  positivo;
- **138 812** circuitos positivos, **88 988** sin conflictos;
- cada uno se rehace exacto: vector del núcleo en fracciones, positivo, entero primitivo.

Etapa A: el grado más bajo con una fuente que pasa todas las reglas, hasta grado 6. Etapa B: los
circuitos sin fuente hasta grado 6 pasan por la clasificación completa a todo orden.

| grado más bajo de una fuente que pasa | circuitos |
|---|---|
| 3 | 72 256 |
| 5 | 14 840 |
| 7 | 680 |
| 8 | 816 |
| 9 | 160 |
| 11 | 128 |
| 14 | 40 |
| **ninguno, a ningún orden** | **68** |

**Cómo se demuestra "a ningún orden" para los 68.** En las etapas A y B, a esos 68 les quedan torres
"vivas": pasan las congruencias, pero no la desigualdad D4 hasta grado 40 (y hasta 70 en un caso
probado). La desigualdad pide que el momento derecho necesario en el plano D4 sea suma de
m₁ = h₁ − 1 momentos de PCO del plano 1 y m₃ = h₃ − 1 del plano 3. Esos momentos son
pocos: 5 en el plano 1 y 6 en el plano 3, todos raíces de D4.

- Cualquier suma así cumple f·suma ≤ m₁·max_{P1} f + m₃·max_{P3} f para todo funcional lineal f.
- A lo largo de la torre, con paso de 6 potencias de I, tanto need como m₁ y m₃ crecen linealmente.
- Un programa lineal busca f tal que el margen f·need − m₁ max f − m₃ max f sea positivo en el primer
  miembro de cada clase viva y no decrezca con el paso.
- Con f racional se recomprueba **exactamente**. Si existe, ningún miembro de la torre pasa a ningún
  orden.

En los 68 circuitos existe ese certificado para todas las torres vivas y para I^t. El margen está
exactamente en una cara del cono: crece 0 por paso pero empieza positivo. Por eso la búsqueda directa
hasta grado 70 nunca encontraba nada. Ejemplo de test, `CLEAN23` = los singletes (2, 11, 12, 15, 31,
37, 41) con |vev|² = (1, 1, 1, 1, 1, 1, 1):

- `test_a_kernel_one_vacuum_with_no_source_at_any_order`;
- se comprobó también con `all_order_dead` del módulo, independiente de los guiones.

**Qué supone.** Las reglas son las del módulo: torsión, momento H en grado 3, y la regla de bloque de
astra (R033), con su lista de momentos de PCO, que el módulo describe como una sobreestimación. Si el
conjunto real de momentos de PCO fuera mayor (por ejemplo, con términos ∂X de momento cero), el
certificado tendría que rehacerse.

Status: `numerical`. La enumeración en float tiene tolerancias 1e-6 (determinante) y 1e-9
(coeficientes), sobre datos racionales con denominadores pequeños; la comprobación posterior es
exacta.

## 4. Tarea 2: ¿color diagonal? (R076)

**Qué se probó** (`test_colour_and_hidden_su3_see_the_same_matter`):

- El color (las raíces de E23) y el SU(3) oculto son **dos factores simples distintos de G**: dos
  factores A2 de la red I (A5² A2² A1⁴), no subgrupos de un SU(6). Sus raíces tienen norma 2, así que
  los dos son de nivel 1.
- Tabla de pesos sin masa (pesos, no multipletes):

| SU(3)_c | SU(3)_h | SU(2) | Y | pesos |
|---|---|---|---|---|
| 3 | 3 | 2 | 1/6 | 18 |
| 3 | 3 | 1 | −1/3 | 36 |
| 3 | 3 | 1 | 2/3 | 9 |
| 3̄ | 3̄ | 1 | −2/3 | 18 |
| 3̄ | 3̄ | 1 | 1/3 | 45 |
| 1 | 1 | 2 | ∓1/2 | 36 + 30 |
| 1 | 1 | 1 | −1, 0, 1 | 8, 45, 11 |

- No hay ningún (3, 1), (1, 3), (3, 3̄) ni (3̄, 3). Ningún estado coloreado tiene Y = 0.
- Los dos SU(6) que sobreviven no actúan sobre ningún estado sin masa.

**Consecuencias exactas:**

1. *La diagonal (g, g) no se alcanza.* Necesitaría un vev de un (3, 3̄), y no existe.
2. *La diagonal torcida (g, ḡ)* sí la produciría un vev de un (3, 3) o un (3̄, 3̄). Pero:
   - esos campos tienen Y ≠ 0, así que rompen la hipercarga, salvo que se combine con otro U(1), y
     en este vacío todos los U(1) extra están rotos;
   - bajo (g, ḡ), un (3, 3) es 3 ⊗ 3̄ = 8 + 1. El espectro recalculado con ese color sería: Q → (8, 2)
     + (1, 2), u^c, d^c → 8 + 1. **No queda ningún triplete de color.** Status: teoría de grupos,
     exacta.
3. *SU(3)_h no se puede romper sin romper el color.* Todo campo con carga de SU(3)_h tiene color. Esto
   vale para cualquier vacío con esta hipercarga, no sólo el de 7 vevs.

**Qué significaría un SU(3)_h sin romper** (`heuristic`):

- *La misma fuerza.* Los dos SU(3) son de nivel 1, así que g_c = g_h en la escala de cuerdas a nivel
  árbol. Ven exactamente la misma materia: cada multiplete coloreado es un bifundamental. Por eso sus
  funciones β coinciden en cada umbral, y **SU(3)_h se haría fuerte a la misma escala que QCD**.
- *El índice oculto es la familia.*
  - Hay un solo multiplete Q = (3, 3, 2)_{1/6}, y su índice oculto numera las tres familias.
  - Con SU(3)_h exacto, Q·u^c·H tiene un único invariante (`singlets` = 1), proporcional a δ_{ij}
    en familia. Entonces m_u = m_c = m_t, en contra de lo medido.
  - Los hadrones deberían ser singletes de los dos SU(3). Un pion u·d̄ de la primera familia no lo es.
- *Lectura abierta.* En el lenguaje del mandato, el modelo da una "segunda fuerza fuerte" que actúa
  sólo sobre los quarks e identifica familia con un color oculto. No es un defecto de consistencia:
  las anomalías se cancelan, por ejemplo la cúbica de SU(3)_h, 6 − 3 − 3 = 0 con el contenido quiral.
  Pero choca con lo medido mientras SU(3)_h siga exacto. Romperlo exige o bien un vev coloreado,
  incompatible con el color exacto, o bien dinámica (§6).
- *Yang–Mills puro SU(6)².* Los dos SU(6) no tienen materia. Sus gauginos condensarían a
  Λ ≈ M_s·exp(−8π²/(18 g²)). Con g² ≈ 0,5 eso da Λ ≈ 10⁻⁴ M_s. Es el ingrediente estándar de la
  ruptura de supersimetría por condensación de gauginos. Status: `heuristic`.

## 5. Tarea 3: fenomenología del vacío de 7 vevs (R077)

Método como R072: multipletes del grupo sin romper (pesos más altos respecto a todas las raíces
simples sin romper). Un acoplamiento de multipletes x₁⋯x_k existe a algún orden si
Σ(pesos más altos) + Σ n_i s_i es combinación entera de raíces sin romper con parte Y nula. Con núcleo
1 la solución es una torre, y se clasifica como en §1 (`coupling`). Los términos de masa necesitan al
menos una vev. "Nunca toma masa" quiere decir que todas sus entradas son "none" (ninguna completación
invariante a ningún orden) o "dead" (muerta por congruencia). Status: `numerical`, exacto; rango
genérico (coeficientes genéricos) por emparejamiento bipartito. Test:
`test_couplings_of_the_seven_vev_vacuum`, guion `ph2.py`.

**Multipletes** (fuera de las vevs): 1 Q (3,3,2)_{1/6}; 2 u^c (3̄,3̄)_{−2/3}; 5 d^c (3̄,3̄)_{1/3};
1 (3,3)_{2/3}; 4 (3,3)_{−1/3}; 18 dobletes con Y = −1/2, 15 con +1/2; 11 e^c (1,1)_{+1} y 8 (1,1)_{−1};
38 singletes con Y = 0.

**Matrices de masa, a todo orden:**

| sector | tamaño | rango genérico | ligeros | grado más bajo |
|---|---|---|---|---|
| (3,3)_{−1/3} × (3̄,3̄)_{1/3} | 4 × 5 | 3 | 1 + 2: el d^c quiral y **un par vectorial** | 3 |
| (3,3)_{2/3} × (3̄,3̄)_{−2/3} | 1 × 2 | 1 | el u^c quiral | 8 |
| dobletes −1/2 × +1/2 | 18 × 15 | 13 (también con las 2 entradas indecisas) | 5 + 2: 3 L y **2 pares de Higgs** | 3 |
| (1,1)_{−1} × (1,1)_{+1} | 8 × 11 | 6 (también con la indecisa) | 2 + 5: 3 e^c y **2 pares** | 3 |

**Higgs y μ.** Dos H_u y un doblete con Y = −1/2 **no tienen término de masa a ningún orden**. Así que
μ = 0 a todo orden para ellos, como en R072.

**Yukawas.**

- *Top.* Q·u^c·H_u con el u^c ligero sólo existe con los dos H_u ligeros. Aparece en **grado 9**
  (Q·u^c·H_u·φ⁶) y en grado 20. No hay Yukawa renormalizable del top: haría falta ⟨φ⟩/M_s cerca de 1
  para una masa del top de orden v.
- *Bottom.* El doblete con Y = −1/2 que nunca toma masa no tiene Q·d^c·H_d con los d^c ligeros a
  ningún orden ("none"). Con otros dobletes (combinaciones ligeras) Q·d^c·(H_d o L) aparece desde
  grado 5.
- *Familias.* Con SU(3)_h exacto cada Yukawa es δ_{ij} en familia (§4): masas degeneradas.

**Violación de B y L.**

- **Q·Q·Q·L: prohibido a todo orden.** No tiene completación invariante (16 "none", 2 "dead") y,
  además, no hay invariante: `singlets` = 0. La razón:
  - hay un solo multiplete Q;
  - ε de color y ε de familia son antisimétricos, así que su producto es simétrico;
  - la simetría de Bose obliga entonces a que la parte de SU(2) de QQQ sea totalmente simétrica
    (espín 3/2), y eso no se contrae con L.
- u^c·u^c·d^c·e^c con u^c y d^c ligeros: no aparece a ningún orden.
- **u^c·d^c·d^c con u^c y d^c ligeros: grado 5** (u^c d^c d^c φ²). La pareja d^c d^c del mismo
  multiplete está permitida (`singlets` = 1): ε·ε es simétrico.
- Junto con Q·L·d^c (desde grado 5 con algún doblete), esto daría desintegración del protón de
  dimensión 4, suprimida sólo por (⟨φ⟩/M_s)⁴. Que sea peligroso depende de qué combinación de
  dobletes es el L ligero. Status: `heuristic`.
- L·L·e^c: grado 3 (renormalizable) para algunos dobletes.

## 5b. El vacío limpio CLEAN23 (R078)

Mismo método que §5, sobre el vacío de núcleo 1 sin fuentes a ningún orden (`ph3.py`; `coupling`
convierte una torre "viva" en muerta cuando vale el certificado de cono, así que no queda ninguna
entrada indecisa):

| sector | tamaño | rango genérico | ligeros además de lo quiral |
|---|---|---|---|
| (3,3)_{−1/3} × (3̄,3̄)_{1/3} | 4 × 5 | 3 | un par |
| (3,3)_{2/3} × (3̄,3̄)_{−2/3} | 1 × 2 | **0** | un par de tipo u |
| dobletes −1/2 × +1/2 | 18 × 15 | 12 | 3 pares tipo Higgs |
| (1,1)_{−1} × (1,1)_{+1} | 8 × 11 | 5 | 3 pares |

- **Yukawa del top: grado 5** (Q·u^c·H_u·φ²), mejor que el grado 9 del vacío de 7 vevs. Siguientes:
  18 y 29.
- u^c·d^c·d^c con u^c y d^c ligeros: también grado 5.
- Q·Q·Q·L: la prueba de cargas encuentra torres con algún doblete, pero **no hay invariante**
  (`singlets` = 0, simetría de Bose). Sigue prohibido a todo orden.
- Aquí ningún doblete tiene todas sus entradas de masa nulas. Los Higgs ligeros son combinaciones, y
  μ para ellas es cero sólo por la cuenta del rango genérico.

Status: `numerical`, exacto; las reglas son condiciones necesarias.

## 6. A3⁸ #9 (R079)

Datos (`a38.py`, test `test_a3_8_9_kernel_one_vacuum_has_cubic_sources`):

- clase (2, 4) del censo;
- 336 campos, sin U(1) anómalo;
- k_Y = 11/3, así que sin²θ_W = 1/(1 + 11/3) = 3/14 en la escala de cuerdas;
- tres familias netas;
- ninguna carga fraccionaria;
- 117 singletes con Y = 0, que generan 16 dimensiones;
- grupo D-plano: SU(3) × SU(2) × U(1)_Y × SU(2)².

**Cargas ocultas.** Ningún peso sin masa tiene carga bajo el SU(2)² oculto: es Yang–Mills puro. El
problema de §4 no existe aquí, porque los quarks son quarks normales.

**Vacíos.** La reducción exacta de `vac2.py` (semillas 2 y 3, 150 + 400 arranques) da **18 soportes
distintos de núcleo 1 con 17 vevs**, D-planos y sin conflictos, que dejan exactamente SM × SU(2)². En
todos, la clasificación a todo orden encuentra **fuentes cúbicas ψ·φ·φ que pasan todas las reglas**
(entre 2 y 7 o más campos en grado 3). En 6 de ellos las potencias I^t están muertas a todo orden. Ejemplo del test:
de 100 torres, 63 muertas, 19 pasan (seis en grado 3) y 18 vivas.

Así que A3⁸ #9 tiene un vacío de Modelo Estándar sin carga fraccionaria y sin fuerza oculta sobre los
quarks, pero no es F-plano ni siquiera a orden cúbico en los soportes encontrados. Status:
`numerical`, exacto para los 18 soportes. "Ningún soporte de núcleo 1 evita las fuentes cúbicas" es
`conjecture`: los candidatos generan 16 dimensiones y la enumeración de §3 no escala a 117.

## 7. Abierto

1. **Los coeficientes de grado 5 de A5⁴D4 #23.** La integral de Koba–Nielsen (vía KLT) de una de las
   cuatro fuentes daría un número concreto. Todo indica que no se anula.
2. **Romper SU(3)_h.** Dentro de esta hipercarga es imposible con vevs que respeten el color. Quedan:
   - otra hipercarga del mismo modelo (las caras con K ≥ 1 no se buscaron para #23);
   - la otra clase de #23, (2, 6), (3, 6), que tiene 39 multipletes fraccionarios;
   - una ruptura dinámica, en la que SU(3)_h con g_h = g_c confina junto con QCD. Qué espectro de
     hadrones saldría es una pregunta abierta.
3. **A3⁸ #9 sin fuentes cúbicas.** Buscar soportes que eviten los pares cúbicos que pasan las reglas.
   Puede ser con núcleo > 1, donde F_ψ es un polinomio en varios GIO que se puede ajustar a cero (el
   argumento estándar de R072). Después, su fenomenología.
4. **Q·L·d^c con el L ligero**, para decidir si la desintegración del protón de dimensión 4 es real.
5. **Los 68 vacíos limpios** (R078): su fenomenología completa (aquí sólo `CLEAN23`, §5b) y si la
   regla de bloque es completa (¿momentos de PCO de momento cero?). Si lo es, **el F-flatness a todo
   orden es exacto**, y el único obstáculo que queda es el SU(3)_h de §4.

## Reproducir

```bash
source scripts/env.sh; export PYTHONPATH=$PWD/src
pytest -q tests/test_rigid_a5d4_23.py                       # ~4 min con la máquina cargada
cd agents/opus-5.5-high/rigid/a5d4-23                       # necesita los pickles del censo
./run.sh ex3_log.txt ex3.py          # por qué fallan las torres del vacío de 7 vevs
./run.sh ex4_log.txt ex4.py          # invariancia no abeliana de las fuentes de grado 5
./run.sh ex5_log.txt ex5.py          # color x SU(3) oculto
./run.sh scan_s2_log.txt scan.py 2 40          # los 121 soportes de núcleo 1 de vac2 (semilla 2)
CAP=7000 ./run.sh circ2_log.txt circ2.py 6 40  # todos los circuitos positivos (unos 40 min)
./run.sh ph2_log.txt ph2.py 30       # matrices de masa, Yukawas, operadores B/L
./run.sh circ7_log.txt circ7.py      # certificados de cono de los 68 circuitos sin fuente
./run.sh ph3_log.txt ph3.py 30 2,11,12,15,31,37,41 1,1,1,1,1,1,1   # el vacío limpio
./run.sh a38_log.txt a38.py 2; ./run.sh a38_s3_log.txt a38.py 3   # A3^8 #9
```
