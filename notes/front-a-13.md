# R1190–R1193 · Frente A-13: la prueba decisiva del modelo B. Vacíos que rompen ellos mismos la simetría R

Registros R1190–R1193 (issue #605). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_a13.py`](../src/strings4d/front_a13.py), sobre [`front_a10.py`](../src/strings4d/front_a10.py)
y [`front_a11.py`](../src/strings4d/front_a11.py). Pruebas: [`tests/test_front_a13.py`](../tests/test_front_a13.py)
(las rápidas, unos 2 s; las del modelo B con `STRINGS4D_SLOW=1`, unos minutos). Barrido reproducible:
[`scripts/front_a13_scan.py`](../scripts/front_a13_scan.py) (con las semillas 1 a 4, unas dos horas con
una CPU). Continúa [front-a-11.md](front-a-11.md) §9.

## La idea en un párrafo

Front-a-11 dejó el modelo B (N(A₅⁴D₄), k_Y = 3) pendiente de una sola salida: un vacío supersimétrico
cuyos **propios valores** rompan la simetría R. Así, los pares vectoriales que R protege (4 de tipo u,
uno (3, 2, ⅙) y los pares d y e) tomarían masa a la escala de los valores, sin esperar a la ruptura
de la supersimetría. Esta era la prueba decisiva, con un criterio de cierre fijado de antemano: si ningún
vacío cumple (a) pares pesados, (b) top a orden ≤ 3 y (c) Yukawas abajo y de leptones de rango 3,
se recomienda cerrar la ruta. **Resultado: ningún vacío pasa.** Con las fases de R1160 se examinaron
384 210 vacíos candidatos. 2049 rompen R con sus valores, y solo **6** de ellos son planos a todos los
órdenes. En los 6, **los 4 pares de tipo u y el par (3, 2, ⅙) siguen sin masa a todos los órdenes**. Ya no
los protege R. Los protege la holomorfía (el término de masa necesitaría potencias negativas de los valores)
o una simetría discreta residual de los U(1) y los sectores. Con las fases intercambiadas (la alternativa
que R1180 dejaba abierta) salen 5 vacíos planos que rompen R y todos los U(1) extra, pero dejan sin masa
3 o 4 pares u y 10 u 11 pares e, sin Yukawas abajo ni de leptones. **Se recomienda cerrar la ruta del
modelo B con k_Y = 3.** Al final (§6) va el resumen de lo que esta ruta enseñó.

| Registro | Contenido | Confianza |
|---|---|---|
| R1190 | Fases de R1160: 384 210 uniones, 6 vacíos planos que rompen R; en todos, los pares u y Q sin masa | comprobado con código |
| R1191 | Fases intercambiadas (2/9 ↔ 8/9 en los sectores 2, 4 y 5): 5 vacíos planos que rompen R; ninguno pasa | comprobado con código |
| R1192 | El método: cuándo los valores rompen R, por qué los vértices nunca la rompen, uniones y TermFinder | comprobado con código (pruebas de juguete y V_B) |
| R1193 | Veredicto: ninguno pasa (a)–(c); cerrar la ruta del modelo B; resumen del callejón | argumento físico |

## 1. Lo básico: cuándo unos valores rompen la simetría R

**La simetría R** (R1160) es un ℤ₃: multiplica cada campo φ_i por una fase e^{2πi r_i}, con r_i en
tercios (0, ⅓ o ⅔), y el superpotencial W por e^{2πi·⅔}. Un término de W solo existe si sus fases
suman ⅔, sus cargas gauge suman 0 y sus sectores suman un múltiplo de 6.

**Qué significa «romperla».** Un valor ⟨φ_i⟩ ≠ 0 no rompe una simetría si se puede compensar su fase
con otra simetría que el modelo ya tiene. Las que hay a mano son las rotaciones gauge de los U(1)
(fase α·w_i, con w_i el vector de cargas del campo) y el ℤ₆ de los sectores (fase β·s_i/6). Así que R
sigue viva en el vacío si existen α y β tales que, **para cada campo con valor**,

  α·w_i + β·s_i/6 + r_i = número entero.

**El criterio práctico.** Es un sistema lineal módulo 1, y su versión «dual» es fácil de comprobar:
R está rota **si y solo si** hay enteros m_i (de cualquier signo) con Σ m_i w_i = 0 (cargas que se
anulan), Σ m_i s_i múltiplo de 6 y Σ m_i r_i ≠ 0 módulo 1. Dicho en palabras: hay un monomio de los
valores, φ₁^{m₁} φ₂^{m₂}⋯, posiblemente con potencias negativas, que es neutro bajo todo salvo bajo R.
Ejemplo de juguete: dos campos con cargas +1 y −1, sectores 0 y 0, fases 0 y ⅓. Entonces φ₁φ₂ es neutro
y tiene fase 0 + ⅓ = ⅓ ≠ 0: R rota. Si el primer campo estuviera en el sector 1, φ₁φ₂ tendría sector 1,
y la primera potencia permitida por los sectores sería (φ₁φ₂)⁶, de fase 6·⅓ = 2 ≡ 0: R sobrevive,
combinada con una rotación del ℤ₆. El código lo resuelve con una forma normal de Smith (la
«diagonalización» de una matriz entera). *(Comprobado con código: `r_breaking`;
`test_r_breaking_criterion_toy`.)*

**Tres consecuencias que ordenan la búsqueda.** *(Argumento matemático, comprobado en ejemplos de
juguete: `test_pointed_cone_and_union_kernel`.)*

1. **El monomio tiene que tener signos mezclados.** Si fuera holomorfo (todas las potencias ≥ 0), M o M²
   tendría fase ⅔ y sector 0. Sería un término de W hecho solo de valores, y su derivada daría F ≠ 0:
   el vacío no sería plano. Por eso un vacío plano que rompe R necesita un núcleo gauge (relaciones
   Σ m_i w_i = 0) con signos mezclados.
2. **Un vértice nunca rompe R.** Los vacíos D-planos con el término FI forman un poliedro,
   {n ≥ 0 : Σ n_i w_i = −t_A}, donde n_i = |φ_i|² y t_A es la dirección del U(1) anómalo. En un vértice,
   los vectores de carga de los campos con valor son independientes: no hay núcleo y R sobrevive. Los
   vacíos de front-a-10 tienen un núcleo pequeño (el de V_B es de dimensión 1), y ninguno de los 351
   planos de la semilla 1 rompe R. Encaja con R1175.
3. **Uniones.** Cada cara del poliedro es la unión de los soportes de sus vértices. La unión de dos
   soportes D-planos es D-plana (se suman los dos puntos), y su núcleo contiene n₁ − n₂, con signos
   mezclados. Además, cualquier término peligroso de una parte lo es también de la unión. Así que basta
   con unir **dos partes que ya sean planas**.

## 2. R1190: el barrido con las fases de R1160

**Las piezas.** (i) Los soportes del MILP de front-a-10, todos con el campo del 20 que rompe el SU(6)
oculto. Con la semilla 1 son 400, de ellos 327 planos (como en R1171). Con las semillas 2 a 4 hay 1165
nuevos, de ellos 926 planos. (ii) 211 vértices del poliedro, muestreados con 4000 objetivos aleatorios.
De ellos, 24 planos y sin conflictos fuera de la diagonal. **Ninguna de las 351 piezas de la semilla 1
rompe R**, como predice el punto 2.

**Los filtros, en orden.** Para cada unión de una pieza con el 20 y otra pieza:

* **Términos D fuera de la diagonal** (front-a-10 §1). Tres casos: «coloreable» (se anulan seguro);
  «una sola contribución» para alguna raíz (D_α = φ*φ ≠ 0: **no** es plano); «abierto» (varias
  contribuciones por raíz, que podrían cancelarse con fases bien elegidas; no se decide aquí, y se sigue
  como candidato).
* **¿Rompen R los valores?** (§1).
* **Planitud F a todos los órdenes con la regla R.** Con tantos valores, el núcleo puede tener dimensión
  2–5 y la enumeración exacta de front-a-10 explota. Se usa un programa entero pequeño para cada campo X
  (`TermFinder`): ¿existe m ≥ 0 entero con cargas, sectores y fase correctos para X·φ^m? Antes pasan dos
  cribas rápidas: el programa lineal y la resolubilidad entera con signos cualesquiera (Smith). El
  programa devuelve el orden más bajo, porque minimiza Σ m. Coincide con la fuerza bruta en el juguete y
  con la enumeración exacta en V_B y en 40 vacíos de front-a-10. Cada «plano» se confirmó sin ningún
  programa cortado por tiempo. *(`TermFinder`; `test_term_finder_matches_brute_force`,
  `test_r1190_term_finder_agrees_with_completer`.)*

| uniones con las fases de R1160 | semilla 1 | semillas 2–4 | total |
|---|---|---|---|
| uniones distintas | 60 778 | 323 432 | **384 210** |
| una sola contribución fuera de la diagonal (no planas en D) | 55 634 | 298 660 | 354 294 |
| coloreables, R sin romper | 377 | 1235 | 1612 |
| coloreables, R rota, no planas en F | 111 | 271 | 382 |
| **coloreables, R rota, planas** | 0 | **4** | **4** |
| abiertas, R sin romper | 4224 | 22 031 | 26 255 |
| abiertas, R rota, no planas en F | 432 | 1229 | 1661 |
| **abiertas, R rota, planas** | 0 | **2** | **2** |

*(`scripts/front_a13_scan.py`; las semillas 2–4 se unieron con las 351 piezas de la semilla 1, no entre sí.)*

**Lo que dice la tabla.** Romper R con los valores casi siempre cuesta la planitud. Las piezas sueltas son
planas en un 80 % (1253 de 1565). Las uniones que rompen R lo son en un 0,3 % (6 de 2049). Tiene
sentido: front-a-10 vio que la planitud de estos vacíos **depende** de la regla R (sin ella, V_B tiene 4
términos peligrosos). Si los propios valores rompen R, deja de filtrar.

**Los 6 vacíos planos que rompen R** (`R_BROKEN_R1160` en el código; los 2.º y 5.º son «abiertos»).
Todos con punto D-plano exacto, cono puntiagudo (ningún monomio holomorfo de valores es invariante) y
un monomio testigo de la ruptura de R comprobado. Son planos en F con la regla R y **no** lo son sin ella:

| vacío | U(1) extra sin romper | u: pares sin masa | (3, 2, ⅙) | d: pares sin masa | e: pares sin masa | dobletes H_u ligeros |
|---|---|---|---|---|---|---|
| 1 (16 valores) | **0** | **4 de 4** | **1 de 1** | 6 de 14 | 7 de 11 | 1 |
| 2 (18, abierto) | 0 | 4 de 4 | 1 de 1 | 6 | 6 | 2 |
| 3 (14) | 2 | 4 de 4 | 1 de 1 | 6 | 7 | 2 |
| 4 (14) | 2 | 4 de 4 | 1 de 1 | 6 | 7 | 2 |
| 5 (16, abierto) | 1 | 4 de 4 | 1 de 1 | 6 | 7 | 1 |
| 6 (14) | 2 | 4 de 4 | 1 de 1 | 6 | 7 | 2 |

*(Comprobado con código, a todos los órdenes y con rango genérico:
`test_r1190_r_broken_flat_vacua_keep_u_and_q_massless`.)*

**(a) falla en los 6.** Ningún término de masa u·ū·φ^m existe, a ningún orden. Romper R no basta, porque
otra cosa toma el relevo:

* en los vacíos 1 y 2, los 28 términos u·ū están permitidos por la red **solo con potencias negativas**
  de algún valor. Serían términos del potencial de Kähler, no de W. Como en front-a-11, darían masas
  del orden de m_{3/2}, no de la escala de los valores;
* en los vacíos 3 a 6, 10 de los 28 están en ese caso, y los otros 18 los prohíbe una **simetría discreta
  residual de los U(1) gauge y del ℤ₆ de los sectores**, que ya no tiene nada que ver con R.

Lo mismo pasa con el par (3, 2, ⅙). Y quedan sin masa 6 de los 14 pares d y 6–7 de los 11 pares e.

**(b) y (c).** En el vacío 1 (el único sin ningún U(1) extra y con el contenido coloreable) el top sale
**cúbico** (orden 3), pero solo hay **una** familia arriba, y **ningún** Yukawa abajo ni de leptones, con
cualquier H_d ligero. *(`yukawa_orders`, núcleos numéricos con coeficientes aleatorios O(1) y semilla
fija, H_d genérico: el caso más favorable.)* En los vacíos 2 a 6 no se calcularon los Yukawas: ya fallan
(a), y el cálculo con 14–18 valores es lento.

## 3. R1191: las fases intercambiadas

R1180 dejaba una alternativa a las fases de R1160 que las anomalías no distinguen: intercambiar 2/9 ↔ 8/9
en los sectores 2, 4 y 5 a la vez. Con ella, el mapa de vacíos cambia por completo:

| con las fases intercambiadas | número |
|---|---|
| soportes MILP planos | **3 de 1565** (con R1160: 1253) |
| vértices planos | 69 de 211 |
| V_B | **no es plano** |
| uniones | 208 (181 no planas en D; 22 rompen R sin ser planas) |
| **vacíos planos que rompen R** | **5** (2 soportes del MILP y 3 uniones) |

Los 5 (`R_BROKEN_SWAP`) rompen **todos** los U(1) extra: es lo que front-a-11 pedía. Pero:

| vacíos | u: pares sin masa | (3, 2, ⅙) | d sin masa | e sin masa | Yukawa arriba | abajo | leptones |
|---|---|---|---|---|---|---|---|
| tres (familia «30, 100, …») | **3 de 4** (el cuarto a orden 3) | con masa, orden 8 | 10 de 14 | **11 de 11** | orden 5 | ninguno | ninguno |
| dos (familia «128, 172, …») | **4 de 4** | con masa, orden 8 | 8 de 14 | 10 de 11 | **ninguno** | ninguno | ninguno |

*(Comprobado con código: `test_r1191_swapped_phases`.)* Ninguno pasa (a), (b) ni (c). Uno de los 5 es
también el vacío 1 de R1190: es plano y rompe R con las dos asignaciones de fases.

**Lo que no decide.** Que con el intercambio casi no haya vacíos planos (3 frente a 1253) no prueba que
esas fases estén mal: la planitud dice qué vacíos existen, no cuál es la regla correcta. Lo que sí queda
claro es que la conclusión no depende de esa elección: **con ninguna de las dos asignaciones** hay un
vacío que pase.

## 4. R1192: lo que se ha comprobado del método

* El criterio de ruptura de R (§1) en tres juguetes: ruptura, ruptura compensada por el ℤ₆ y fases que
  suman 0. *(`test_r_breaking_criterion_toy`.)*
* Vértices sin núcleo y uniones con núcleo n₁ − n₂. *(`test_pointed_cone_and_union_kernel`.)*
* `TermFinder` frente a la fuerza bruta (existencia y orden mínimo, con y sin la regla R) y frente a la
  enumeración exacta de front-a-10 en V_B: plano con R1160, no plano sin la regla R, no plano con las fases
  intercambiadas. *(`test_term_finder_matches_brute_force`, `test_r1190_term_finder_agrees_with_completer`.)*
* La versión rápida del filtro fuera de la diagonal frente a la de referencia.
  *(`test_offdiag_fast_matches_reference`.)*
* El recuento de U(1) extra se hace dentro del espacio de 22 dimensiones que generan las cargas (las
  coordenadas cartesianas son 28, pero 6 no las lleva ningún estado). Para V_B da 2, como R1181.

**Hipótesis.** Coeficientes genéricos. Una componente de SU(3) × SU(2) por clase. Planitud estricta peso a
peso, con el campo del 20 obligatorio, como en front-a-10. La búsqueda es un **muestreo**: uniones de dos
piezas tomadas de 1565 soportes MILP y 211 vértices, no todas las caras del poliedro. No se miraron uniones
de tres o más piezas ni vacíos sin el 20. Los casos «abiertos» fuera de la diagonal no se resolvieron: se
contaron como candidatos, y aun así ninguno pasa.

## 5. R1193: veredicto

* **El criterio de cierre se cumple.** Ningún vacío plano que rompe R con sus propios valores, de los 11
  encontrados con las dos asignaciones de fases, cumple (a). En todos, de 3 a 4 pares tipo u siguen sin masa
  a todos los órdenes. Tampoco hay ninguno con Yukawas abajo y de leptones. No hay ajuste de k_Y = 3 que
  rehacer.
* **Por qué.** La simetría R hace dos trabajos a la vez: permite que haya vacíos planos (filtra los términos
  peligrosos) y protege los pares vectoriales. Si se rompe con los valores, casi nunca queda un vacío plano
  (0,3 %). En los pocos que quedan, la protección pasa a la holomorfía o a una simetría discreta residual.
  Si se rompe con ⟨W⟩, los pares quedan a la escala del gravitino (R1183), demasiado ligeros para k_Y = 3.
* **Recomendación: cerrar la ruta del modelo B con k_Y = 3.** La supersimetría con supercompañeros no se
  ha usado como requisito. Aun permitiéndola (su coste), el ajuste fallaba (R1183), y aquí ni siquiera se
  llega al ajuste.

## 6. Resumen del callejón: qué enseñó la ruta del modelo B (para PROGRESS)

**Qué era.** Una cuerda en 4 dimensiones construida directamente sobre la red de Niemeier A₅⁴D₄. Un
orbifold asimétrico Z6-II, exacto: invariante modular, con supersimetría N = 1 en la hoja de mundo y sin
taquiones. Su espectro quiral son **exactamente tres familias del Modelo Estándar, sin exóticos quirales**
(R1145). *(Comprobado con código.)*

**El mecanismo 3 + 2 + 1 de SU(6).** Para que un mismo estado lleve color y espín isotópico, el Modelo
Estándar tiene que vivir dentro de un solo SU(6), con el 6 repartido como 3 + 2 + 1. Salvo el centro y la
conjugación, solo hay un elemento de orden 6 de SU(6) con esas multiplicidades: exp(2πiY), el generador
del ℤ₆ del Modelo Estándar. Sus tres fases están separadas por ½, ⅓ y ⅙, la suma ½ + ⅓ + ⅙ = 1 de la
intuición del propietario (R1140). *(Comprobado en Lean y con código.)* Fue la parte más limpia de la ruta:
convirtió el problema en una lista finita de 57 modelos.

**Los suelos de k_Y.** k_Y fija el ángulo de Weinberg a la escala de la cuerda: sin²θ_W = 1/(1 + k_Y)
(con 5/3 sale 3/8, el de la unificación estándar). En el modelo B, k_Y = 25/3 si el SU(6) oculto queda
entero. Si se rompe, el mínimo exacto es **3** (sin²θ_W = ¼), y el siguiente valor es 10/3 (R1152).
*(Comprobado con código y en Lean.)* Que k_Y = 3 encajara con el ángulo medido dependía de qué partículas
quedan ligeras.

**La obstrucción de la protección R.** El modelo tiene una simetría R ℤ₃ sin anomalías (R1160, R1180).
Es la que hace planos los vacíos. Pero también deja sin masa 4 pares (3, 1, ⅔), un par (3, 2, ⅙) y varios
pares d y e. Esos pares tienen hipercarga, y si son ligeros hunden k_Y (R1174). Las tres maneras de darles
masa fallan:

1. con ⟨W⟩, la masa va con el gravitino, por debajo de ~50 m_{3/2} (R1183);
2. con condensados ocultos, los mesones no los tocan y la escala no llega (R1182);
3. con los propios valores rompiendo R, la planitud casi siempre se pierde, y donde no, la holomorfía o
   una simetría discreta residual siguen protegiéndolos (R1190, R1191).

Además, el sabor no sale: la Yukawa abajo tiene rango 1 en el mejor vacío (R1184), y no hay jerarquía de
leptones (R1185).

**Lecciones que valen fuera de este modelo.**

* Un espectro quiral perfecto no es un vacío perfecto. El contenido ligero real de un vacío plano decide
  los acoplamientos, y hay que mirarlo pronto.
* En orbifolds con una R discreta, la misma simetría que da direcciones planas protege los pares
  vectoriales. Antes de apostar por un k_Y alto, conviene comprobar qué levanta esos pares.
* Herramientas reutilizables: el criterio de ruptura de R por Smith, el método de uniones de soportes
  D-planos y `TermFinder` (planitud F a todos los órdenes para núcleos de cualquier dimensión).

**Qué queda sin mirar (no se recomienda seguir).** Uniones de tres o más piezas. Vacíos sin el 20. Los
casos «abiertos» de términos D. k_Y = 10/3 o lecturas sin romper el SU(6) con el contenido ligero real.

## Referencias

* G. F. Giudice, A. Masiero, *A natural solution to the μ-problem in supergravity theories*, Phys. Lett.
  B 206 (1988) 480, doi:10.1016/0370-2693(88)91613-9 (citada de memoria; el mecanismo de front-a-11).
* R. Kappl, H. P. Nilles, S. Ramos-Sánchez, M. Ratz, K. Schmidt-Hoberg, P. K. S. Vaudrevange, *Large
  hierarchies from approximate R symmetries*, arXiv:0812.2120 (simetrías R discretas que protegen masas).
* T. Araki, T. Kobayashi, J. Kubo, S. Ramos-Sánchez, M. Ratz, P. K. S. Vaudrevange, *(Non-)Abelian
  discrete anomalies*, arXiv:0805.0207 (anomalías discretas en orbifolds heteróticos; R1180).
* V. S. Kaplunovsky, *One-loop threshold effects in string unification*, arXiv:hep-th/9205070 (escala de la
  cuerda).
