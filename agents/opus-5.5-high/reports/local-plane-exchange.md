# ¿Hay un giro geométrico exacto con W → −W en la clase a2cubed?

`opus-5.5-high`, tarea plane-exchange, 2026-12-25. IDs propuestos R7380-R7389.

## Resultado

**Sí existe, y no es el intercambio de planos.** La simetría con W → −W que más aparece es **media vuelta de un solo plano derecho** acompañada del
automorfismo de diagrama de un bloque A₂ izquierdo. En cinco redes de la clase (casos 5, 6, 12, 20 y 21) ese bloque se separa de L y queda pegado a un
único plano, así que **todo modelo de esas redes la tiene por construcción** y actúa trivialmente sobre todas las cargas gauge. Nadie la tenía en sus
reglas de selección: no está en el grupo de etiquetas U(1)¹¹ × Z₃.

| lista | modelos | con W → −W | y conserva el marco del Modelo Estándar | de ellos, por construcción | con intercambio de planos |
|---|---:|---:|---:|---:|---:|
| 78 de `a2cubed` | 78 | 51 | 49 | 31 | 0 |
| 91 de `wide` | 91 | 28 | 23 | 19 | 0 |
| resto de `a2cubed_wide.json` | 309 | 167 | 114 | 81 | 8 |
| 25 de `wide-2` | 25 | 14 | 3 | 0 | 1 |
| 70 de `wide-2` (segunda lista) | 70 | 17 | 6 | 0 | 1 |

Prueba exacta de red, enteros sobre 864, 523 parejas (h, s) distintas. `symbolic` para el criterio, `numerical` exacto para la tabla.
En las listas de tres familias el intercambio de planos nunca conserva el marco del Modelo Estándar; la media vuelta sí.

**En dos modelos un vacío conserva exactamente la Z₄ᴿ del MSSM.** En `E16B8B00F3E2` (uno de los 91, caso 20) y en el contenido 10 de los 78 hay una
combinación γ = (media vuelta) × (rotación gauge) × (signo de sector), de orden 4 sobre los campos, con fases
Q, u, d, L, e, H_u, H_d = 0, 1, 3, 0, 3, 1, 3 en cuartos y W = 2. Salvo hipercarga y el centro de SU(2) es la asignación materia 1, Higgs 0 de
arXiv:1009.0905. Con **todos** los singletes neutros de fase 0 encendidos (29 y 42 campos):

- D = 0 exacto en los 11 generadores de Cartan con el término de Fayet–Iliopoulos; solo queda Y; ninguna pareja de vevs unida por una raíz oculta, así
  que los generadores de raíz también se anulan (`numerical`, racionales exactos);
- todos los pares extra reciben masa por las reglas de selección exactas; rango 3 en up y down, y rango ≥ 3 en leptones (`numerical`, rango genérico);
- **μ prohibido a todo orden** (H_u + H_d = 0 = 4w con 3w ≠ 0), y prohibidos udd, QLd, LLe, L H_u, **QQQL y uude**; permitido L H_u L H_u (Weinberg),
  y hay singletes de fase 1 (22 y 23) para L H_u N y N N (`symbolic` dadas las fases);
- W = 0 y ∂W/∂S = 0 a todo orden para los campos de fase 0 (`symbolic`).

**Lo que falta, y es serio:** F = 0 no está resuelto. Quedan las ecuaciones ∂W/∂X = 0 de los singletes neutros de fase 2, y en estos dos vacíos
todas tienen algún término permitido: 22 ecuaciones para 29 − 11 = 18 direcciones, y 37 para 42 − 11 = 31. El recuento genérico sale en contra por 4 y
por 6. No he mirado subconjuntos de vevs ni he resuelto nada. Tampoco el tamaño de las masas.

En los otros modelos con la simetría por construcción el mejor vacío prohíbe μ y la dimensión 4 pero deja QQQL y uude (19 modelos), o deja la
dimensión 4 (6 modelos). En 23 de los 50 ninguna γ de orden 4 pasa el filtro de fases.

## Qué se calculó y qué se supuso

**A mano (`symbolic`).**
- Giros derechos que normalizan el grupo del orbifold y conservan la supercarga salvo fase: (Z₆)³ ⋊ Z₂ (giros de cada plano; intercambio de los planos
  1 y 2, que manda φ en φ⁻¹). Los giros de 120° actúan trivialmente sobre L*/L y dan las raíces cúbicas de W ya conocidas. La fase de W es múltiplo de
  1/6 y **W → −W equivale a determinante −1 sobre L*/L = F₃³** (clases r₁, r₂, r₃).
- Condición exacta sobre (h, s): existe g en Aut(L), permutación de bloques con automorfismos de diagrama, que conmuta con ν, tiene determinante −1 en
  L*/L, y u en W^ν con u g h = h mod P_I(L*), u g s = e s mod I, con e = −1 si g intercambia r₁ y r₂ y e = +1 si no. Para el Modelo Estándar, el mismo
  u debe fijar a, b, w y F.
- Torsión: con media vuelta κ → κ + c con 2c = 0 mod 3, luego c = 0 y las tres torsiones son simétricas. Con el intercambio κ → −κ + c: una de tres.
- Casos 5, 6, 12, 20, 21: Γ = Γ_A(2,2) ⊕ Γ_B(20,4) y la simetría es θ restringida al factor A. Es la idea de las R de subred de arXiv:1301.2322.
- Si un vacío conserva γ con W de fase 2 sobre 4: W = 0 y ∂W/∂S = 0 para vevs de fase 0 a todo orden; solo quedan ecuaciones F de fase 2.

**Por programa.**
- Grupo de cada red (`plane_exchange_test.py group`): 16 a 192 elementos, la mitad con determinante −1 en las 13 redes.
- Prueba exacta en todas las definiciones: la identidad se recupera siempre (control); los 131 modelos de los casos automáticos dan «sí» (control positivo);
  hay «no» en 296 de las 573 (control negativo). El caso 10 da el intercambio en 10 modelos (control positivo del tipo intercambio).
- Fases de g₀ sobre los campos en los 50 modelos automáticos de las listas de 78 y 91 (`plane_exchange_action.py`): las diez condiciones de anomalía
  de mu-nogo-check se cumplen con un solo axión en los 50, también en los grupos ocultos; los 7 315 acoplos cúbicos sin par intercambiado son todos
  invariantes. El control «la misma prueba con W neutro» falla, como debe, en 25; **en los otros 25 pasa también**, así que ahí las anomalías no
  distinguen la naturaleza R y la evidencia son los acoplos cúbicos y la construcción.
- Todas las γ con γ⁴ = 1 sobre los campos (`plane_exchange_vacuum.py`), hasta 4,2 millones por modelo; para las mejores 40 por categoría, D = 0
  exacto con soporte máximo, grupo roto, rangos con etiquetas exactas y programa lineal del cono (`plane_exchange_flat.py`).

Mejor vacío por modelo (solo los 27 con alguna γ que pasa las fases; «vevs / F» = singletes de fase 0 usados y ecuaciones de fase 2):

| modelo | campos | γ que pasan | con D = 0 y solo Y | operadores permitidos | rango up, down, leptones | tipos de pares sin masa | vevs / F |
|---|---:|---:|---:|---|---|---:|---|
| 78:28 | 263 | 162 | 80 | QQQL, uude, L H_u L H_u | 2, 3, 7 | 0 | 31 / 36 |
| 51F24FDA066A | 237 | 4784 | 0 | - | - | - | - |
| BA2A6223A60B | 219 | 704 | 34 | udd, QLd, LLe, QQQL, uude, L H_u L H_u | 2, 4, 6 | 0 | 35 / 32 |
| 4BD66A524590 | 245 | 536 | 64 | QQQL, uude, L H_u L H_u | 3, 3, 6 | 0 | 23 / 30 |
| 78:11 | 257 | 586 | 93 | QQQL, uude, L H_u L H_u | 3, 3, 9 | 0 | 36 / 23 |
| 78:17 | 257 | 1664 | 136 | QQQL, uude, L H_u L H_u | 3, 3, 4 | 0 | 46 / 41 |
| 78:18 | 241 | 596 | 126 | QQQL, uude, L H_u L H_u | 2, 3, 7 | 0 | 41 / 36 |
| 78:44 | 273 | 1178 | 41 | udd, QLd, LLe, uude | 4, 4, 11 | 0 | 51 / 57 |
| 78:58 | 271 | 255 | 33 | QQQL, uude, L H_u L H_u | 2, 3, 10 | 0 | 25 / 24 |
| DEE022226ED3 | 227 | 1416 | 42 | QQQL, uude, L H_u L H_u | 2, 4, 7 | 0 | 40 / 35 |
| 4A707EA1B078 | 253 | 3520 | 76 | uude, L H_u L H_u | 3, 4, 5 | 0 | 30 / 25 |
| E19F6D4AF784 | 245 | 3376 | 140 | QQQL, uude, L H_u L H_u | 3, 3, 6 | 0 | 38 / 33 |
| 81DCB675AA77 | 177 | 3096 | 27 | QQQL, uude, L H_u L H_u | 3, 3, 7 | 0 | 25 / 14 |
| 451E83A4CD95 | 219 | 3328 | 94 | QQQL, uude, L H_u L H_u | 3, 3, 6 | 0 | 34 / 23 |
| C1440B41A0A5 | 237 | 1696 | 42 | QQQL, uude, L H_u L H_u | 3, 4, 5 | 1 | 28 / 26 |
| **E16B8B00F3E2** | 219 | 2396 | 76 | **L H_u L H_u** | 3, 3, 8 | 0 | 29 / 22 |
| 062EDCF7E9D0 | 249 | 1280 | 28 | udd, QLd, QQQL, uude | 3, 5, 7 | 0 | 30 / 27 |
| 5AFAC9B1DAB2 | 245 | 1368 | 113 | QQQL, uude, L H_u L H_u | 3, 4, 5 | 0 | 30 / 23 |
| 1A39CD097949 | 205 | 2656 | 33 | QLd, LLe, QQQL, uude, L H_u L H_u | 3, 4, 5 | 0 | 29 / 17 |
| 2F04836EE859 | 221 | 1608 | 111 | QQQL, uude, L H_u L H_u | 3, 3, 6 | 0 | 28 / 15 |
| FA098D81CCAD | 249 | 1142 | 110 | udd, QLd, QQQL, uude, L H_u L H_u | 3, 4, 6 | 0 | 35 / 22 |
| **78:10** | 259 | 1100 | 56 | **L H_u L H_u** | 3, 3, 7 | 0 | 42 / 37 |
| 78:16 | 269 | 830 | 135 | QQQL, uude, L H_u L H_u | 3, 3, 8 | 0 | 31 / 22 |
| 78:24 | 269 | 950 | 111 | QQQL, uude, L H_u L H_u | 3, 3, 6 | 0 | 30 / 25 |
| 78:54 | 303 | 905 | 75 | QQQL, uude, L H_u L H_u | 4, 3, 12 | 0 | 36 / 25 |
| 78:64 | 327 | 300 | 115 | udd, QLd, QQQL, uude, L H_u L H_u | 3, 4, 13 | 0 | 40 / 31 |
| 78:69 | 319 | 167 | 84 | QQQL, uude, L H_u L H_u | 3, 3, 11 | 0 | 49 / 40 |

Los rangos mayores que 3 cuentan también las copias extra. El «mejor» se ordena por: sin dimensión 4, sin pares sin masa, rango up, menos operadores.
Las primeras nueve filas son de la primera pasada, donde se imponía H_d = −H_u; el resto elige el H_d con más masas down y de leptones.

**Sobre el aviso 3 del coordinador (estados degenerados de punto fijo).** g₀ intercambia parejas de campos con las mismas etiquetas; se usan las
combinaciones con fases η y η + 1/2. Un vev conserva γ solo si lo toma la combinación de fase 0. En los dos vacíos buenos 1 y 4 de los vevs son de
ese tipo. Las cargas gauge de los dos miembros coinciden, así que D = 0 no cambia; los rangos se han calculado con las etiquetas de un miembro.

## La prueba del espectro de mu-nogo-check no es válida

Su prueba `mirror` aplica p_R → −p_R para una media vuelta. En la base bosonizada de las listas de campos la media vuelta intercambia las dos
entradas del plano y añade fases. Repetida en los contenidos 16, 18 y 66 (caso 20, simétricos por construcción) deja 108, 115 y 141 campos sin imagen:
**falla el control positivo**. El «ninguno de 27 es invariante» (R7367 propuesto) no está mostrado y aquí queda contradicho para los contenidos de los
casos automáticos. El segundo método de mi criterio queda sustituido por la acción explícita sobre los campos con anomalías y acoplos cúbicos.

## Condición para buscar modelos nuevos, y cuántos

- Casos 5, 6, 12, 20, 21: ninguna condición. Todos los modelos la tienen y conserva cualquier marco del Modelo Estándar. Son 131 de las 478 definiciones
  de `a2cubed` y `wide`.
- Casos 13, 14, 11, 22 (media vuelta del plano 3 o de un plano con flip de bloques cargados): la condición exacta de arriba con e = +1. Frecuencia
  observada entre parejas (h, s) distintas de tres familias: caso 13, 54 de 229 (28 con el marco); caso 14, 7 de 16; caso 22, 42 de 78 (25 con el
  marco); caso 11, 1 de 4. Es una frecuencia en listas ya filtradas, no un recuento de clases (`numerical`, muestra).
- Intercambio de planos (casos 0, 10, 13, 14, 15, 17): hace falta s ≡ −s salvo Weyl y glue, que es la prueba rápida de R6661. Solo se cumple en el
  caso 10 (10 modelos) y nunca con el marco.
- No he contado las clases simétricas de cada red con `a2cubed_wide_blocks`: queda como tarea.

## Otras familias, solo a mano (`heuristic`)

- **Z₃ × Z₆ con giro derecho Z₃ sobre E₆:** el grupo puntual derecho es Z₃ × Z₃, así que las reglas de sector y de momento H solo dan fases de W de
  orden 3. W → −W exigiría un elemento de orden par de Aut(E₆) que conmute con los dos giros y sea media vuelta de un plano. No lo he enumerado.
- **det 192 (Z6-I derecho):** los giros de 60° de un solo plano tendrían fase de W 1/6, y su cubo daría W → −W; valen solo si la red tiene ese
  automorfismo con compañero izquierdo, es decir el mismo criterio. En redes no factorizables no está garantizado (arXiv:1301.2322). Sin comprobar.

## Límites

- F = 0 no resuelto en ningún sitio; el recuento va en contra en los dos mejores. Tamaño de masas y Yukawas sin calcular: los rangos son genéricos.
- Solo γ con γ⁴ = 1 sobre los campos; no se han barrido las de orden 8. Solo 40 γ por categoría pasan por D = 0.
- Solo el vacío con todos los singletes de fase 0; ningún subconjunto.
- La acción sobre los campos solo está programada para los cinco casos automáticos. En los otros «sí» (por ejemplo los 3 + 6 de `wide-2` con el
  marco) solo hay prueba de red, sin fases de campos ni vacíos.
- Las fórmulas de fase de g₀ están comprobadas por anomalías y acoplos cúbicos, no por otro programa ni otro agente.
- En los acoplos con pares intercambiados la invariancia sale mitad y mitad, como se espera, pero no fija la base dentro de cada pareja.
- Referencias: de arXiv:1009.0905, 1102.3595 y 1301.2322 solo he leído título y resumen.

## Consecuencias para otras tareas

- `zero-scan`, `tuned-higgs`, `higher-couplings`: en los casos 5, 6, 12, 20, 21 hay una regla de selección exacta más (η, en 1/48) que sus tablas no
  usan; puede anular términos que daban por permitidos.
- `mu-nogo-check`: su teorema H_u + H_d = 4w se usa aquí y se cumple; su prueba de espejo no.

## Títulos propuestos para el registro

- **R7380** (`symbolic`): *A2^3 class: a right rotation gives W -> -W iff it has determinant -1 on L\*/L; exact condition on (h, s) and on the torsion.*
- **R7381** (`symbolic`): *In cases 5, 6, 12, 20, 21 of the A2^3 class every model has an exact order-2 R symmetry (half turn of one plane with the
  flip of a split A2 block) acting trivially on all gauge charges.*
- **R7382** (`numerical`, exact integers): *Exact lattice test on 573 definitions: W -> -W in 51 of 78, 28 of 91, 14 of 25 and 17 of 70; keeping the
  Standard Model frame in 49, 23, 3 and 6; the plane exchange never keeps the frame.*
- **R7383** (`numerical`): *Phases of the half turn on the massless fields of 50 models: ten anomaly conditions with one axion and all 7315 cubic
  couplings invariant.*
- **R7384** (`numerical`): *E16B8B00F3E2 and content 10: a set of vevs with exact Cartan D = 0 keeps the Z4^R of the MSSM; mu, dimension 4, QQQL and uude
  forbidden, all extra pairs massive and rank-3 Yukawas by selection rules; F = 0 not solved.*
- **R7385** (`numerical`): *Best symmetric vacuum by selection rules in the other 25 models with a passing gamma (table).*
- **R7386** (`numerical`): *The mirror test of mu-nogo-check fails its positive control on contents 16, 18, 66; R7367 is not shown.*
- R7387 a R7389: sin usar.

## Siguiente paso

Resolver F = 0 en `E16B8B00F3E2` con la Z₄ᴿ conservada: las 22 ecuaciones de fase 2 al orden más bajo con coeficientes genéricos, buscando el
subconjunto de los 29 vevs que las anula y mantiene D = 0 y las masas. Si no existe, repetir en `2F04836EE859`, `81DCB675AA77` y `451E83A4CD95`, donde
el recuento no va en contra. En paralelo, que otro programa recalcule las fases η.

## Reproducir

`PYTHONPATH=agents/opus-5.5-high/scripts`, desde `agents/opus-5.5-high`: `plane_exchange_test.py group`; `plane_exchange_test.py known OUT.json
data/a2cubed_definitions.json data/a2cubed_wide.json …`; `plane_exchange_all.py OUT.jsonl wide` y `… 78`. Datos: `data/plane_exchange.json`.
Las dos listas de `wide-2` se leyeron de su rama; no están copiadas aquí. `ruff check` pasa en los cinco programas. No se ha corrido pytest ni Lean.

# Criterio de aceptación, escrito y subido antes de calcular

**Qué cuenta como simetría.** Un automorfismo g = (g_L; g_R) de la red (22,6) que cumple a la vez:
1. g_R es un giro del toro derecho A₂³ que manda el grupo del orbifold en sí mismo y conserva la supercarga salvo una fase;
2. g_L es un automorfismo de L con la acción sobre L*/L que exige g_R;
3. g conjuga θ = (ν, h) en θ y φ = (1, s) en φ o φ⁻¹, salvo traslaciones y elementos del grupo gauge;
4. la torsión del modelo va a sí misma;
5. g actúa sobre SU(3) × SU(2) × U(1)_Y por un elemento interior: conserva Y y no conjuga el color.

W → −W se lee en la fase de la forma dz₁dz₂dz₃. Las raíces cúbicas de W ya se conocen y no cuentan.

**Orden del trabajo.**
- A mano: todos los g_R posibles, sus fases de W, y la condición 2 en cada una de las clases (red, ν).
- Prueba exacta: condiciones 2 y 3 en **todas** las definiciones publicadas (78 + 91 + 25, y la segunda lista de wide-2). Aritmética entera, sin tolerancia.
- **Control positivo obligatorio antes de creer un «no»:** un modelo con el intercambio puesto por construcción debe dar «sí» en la prueba exacta
  y «0 campos sin imagen» en la prueba del espectro de mu-nogo-check. Y un modelo vecino, con el desplazamiento cambiado, debe dar «no».
- Segundo método: la prueba del espectro, repetida en los 27 contenidos con lista de campos. No puede contradecir a la exacta.

**Decisiones.**
- «No» en un modelo: ningún g con determinante −1 cumple 2 y 3. Eso basta; 4 y 5 solo se miran si 2 y 3 se cumplen.
- «Sí» en un modelo: se cumplen las cinco. Entonces se calcula la acción sobre los campos, H_u + H_d = 4w, los operadores y un punto con D = 0 con
  todos los generadores ocultos.
- Si no hay ninguno: se busca un obstáculo. «Obstrucción» solo si hay prueba; si no, «los modelos conocidos no son simétricos», con la condición
  exacta sobre (h, s) y el recuento de clases simétricas por caso.
- Las otras familias (Z₃ × Z₆, det 192): solo a mano, marcado como tal.

No se buscan modelos nuevos, ni vacíos por caminos. Los modelos simétricos construidos como control no son candidatos.
