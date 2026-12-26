# ¿Alguno de los modelos de det 192 protege el protón con una simetría exacta?

> **Nota de integración (26 de diciembre de 2026).** La lectura de que el octete de 28:666 tenga que sacar su masa de la rotura de la supersimetría está corregida: a 16 vevs puede llegar a unos 10⁷ GeV (R7995, `m8-exact.md`). El ajuste de fuerzas de 28:666 ponía ese octete a la masa de las supercompañeras y hay que rehacerlo.

`opus-5.5-high` (Opus 5.6), tarea det192-filters, terminada el 26 de diciembre de 2026. IDs propuestos R7848 a R7854 (sustituyen a R7410 a R7419, que no se usan).

## Resultado

**Sí: dos de los 284.** En **28:666** (entrada 129) y **31:773** (entrada 174) hay una Z₃ exacta, la trialidad bariónica, que se conserva en puntos con D = 0 que dejan solo SU(3) × SU(2) × U(1)_Y. Con ella el protón no se desintegra a ningún orden perturbativo ni por ningún operador: el número bariónico solo puede cambiar de tres en tres.

**28:666 es el primero de la lista.** Dentro de esa misma simetría el top es cúbico, las tres matrices de Yukawa pueden tener rango 3 y todos los pares extra pueden ganar masa con cinco vevs o menos, salvo un octete de color. El octete no recibe masa de la superpotencial con menos de 16 vevs, sean cuales sean los coeficientes: en la práctica, su masa tiene que venir de la rotura de supersimetría.

**Es una lista ordenada, no una criba.** Ningún modelo queda descartado aquí. **Tampoco hay ningún vacío:** F = 0 no está mirado en ninguno.

### Pregunta, respuestas posibles y punto de parada

| | |
|---|---|
| Pregunta | Entre las 284 entradas (2, 2, 10/3) de la lista guardada, ¿hay alguna con una simetría exacta de orden 3 que prohíba todos los operadores de dimensión 4 y 5 que cambian el número bariónico, con D = 0 y solo el Modelo Estándar? |
| Un sí enseña | que esta clase da la protección del protón por simetría, sin coeficientes, y en qué modelo merece la pena mirar F = 0 |
| Un no enseñaría | que en det 192 el protón depende siempre de lo pequeños que salgan unos acoplos |
| Casos | 284. Caracteres de orden 3: todos los de cada modelo. No queda ninguno por correr |
| Parada | aquí; la lista no se amplía |

### Lista ordenada

| clase | entradas | qué tienen |
|---|---:|---|
| 3 | 2 | Z₃ que protege al protón, D = 0 con todos los generadores y solo el Modelo Estándar |
| 2 | 12 | Z₃ protectora con D = 0 para las cargas, pero queda grupo de más (11) o falla D con las raíces ocultas (26:1055) |
| 1 | 75 | solo paridad de materia, con D = 0 completo y solo el Modelo Estándar |
| 0 | 195 | 5 sin paridad de materia; 99 con paridad, pero ninguna deja solo Y al anular las D de las cargas; 91 **sin decidir**: tres intentos de D = 0 completo no bastaron |

Los primeros. «Masas» son las que permiten las reglas de selección; QQQL y uude son los operadores de dimensión 5 que descomponen el protón.

| puesto | modelo (entrada) | simetría | top cúbico dentro | pares sin masa a 6 vevs | QQQL, uude | fuerzas a un lazo |
|---|---|---|---|---|---|---|
| 1 | **28:666 (129)** | trialidad (8 caracteres, mismo patrón) | sí | octete (16 vevs) | prohibidos | caben, con masas elegidas |
| 2 | 31:773 (174) | trialidad (20 mirados de 108) | no; rango up 1 hasta 4 vevs | 2 e y 2 d (7 vevs) | prohibidos | **no caben con ninguna masa**: fallo 2,19 |
| 3 | 33:247 (240) | paridad | sí | ninguno | más de 4 vevs | caben (R6704) |
| 4 | 32:361 (214) | paridad | sí | ninguno | más de 4 vevs | fallo 1,8 |
| 5 | 31:773 (173) | paridad | sí | ninguno | más de 4 vevs | fallo 2,75 |

En total, 30 entradas con paridad permiten a la vez los tres rangos de Yukawa y todas las masas; 10 de ellas con top cúbico. La lista entera está en `data/det192_filters_ranking.json`.

Los fallos de fuerzas de 32:361 y 31:773 (173) son los de `det192_tests.json`, con suelos de 10¹⁶ GeV para los pares con color; un fallo por encima de 0,5 se cuenta como que no encaja, sin umbrales de cuerda.

## 28:666 en detalle

Cargas bajo la trialidad, módulo 3: Q 0, u 2, d 1, L 2, e 2, H_u 1, H_d 2, W 0. Es 2(B − 2Y).

* **Para cualquier valor de los coeficientes** (*symbolic* en las etiquetas enteras, con el espectro de R6412): prohibidos udd, QQQL y uude, y todo lo que cambie B en algo que no sea múltiplo de 3.
* **Anomalías.** En todos los factores de nivel 1 que conmutan con la Z₃ la suma vale 0 módulo 3, el mismo valor, como pide Green-Schwarz con un axión. No se usó al construirla. También es universal en 31:773 y en todas las paridades miradas.
* **D = 0** (*numerical*, y solución exacta cercana por la función implícita: el punto deja 12 generadores y un hueco de 0,018): con las 22 cargas, todas las raíces y el término de Fayet-Iliopoulos, 54 singletes encendidos. D no tiene coeficientes desconocidos.
* **Pares sin masa con hasta 0, 1, 2, 3, 4, 5 vevs** (es un mínimo, válido para cualquier coeficiente): d 6, 5, 5, 5, 2, 0; L 15, 8, 3, 3, 2, 0; Q, u y e, ninguno desde un vev. Down: rango 1 cúbico, 3 desde 3 vevs. Leptones: 2 cúbico, 3 desde 2.
* **Octete.** Programa entero exacto: el primer término de masa tiene 16 vevs, en los ocho caracteres.
* **Número leptónico.** La trialidad permite QLd, LLe, L H_u y L L H_u H_u. No da compañera estable ligera, y las masas de neutrinos quedan como pregunta abierta.
* **μ.** Está permitido: ninguna simetría de las etiquetas lo prohíbe, porque W tiene en ellas orden 3.
* **Fuerzas** (*numerical*, un lazo, **depende de números elegidos**; no cuenta como reproducido). Con el octete a la masa m_S de las supercompañeras y tres pares L a una masa común, encajan con m_S de 10⁴ a 10⁵·⁵ GeV y los L de 10⁵·⁵ a 10⁷·⁵. Dos escalas elegidas para dos relaciones. Con n_L pares L y n_d pares d hay soluciones para n_L − n_d de 3 a 6.

## W → −W

* A la derecha, los 72 elementos del grupo de Weyl de E₆ que conmutan con el giro multiplican W solo por raíces cúbicas de 1 (enumerados). Hace falta −1, que solo existe si la red izquierda tiene una isometría que invierta L′*/L′ y conserve el desplazamiento.
* **54 de las 284 entradas la tienen**, y todas del mismo tipo: orden 2, invierte dos direcciones ocultas y deja fijos las dos mitades de color y débil, la hipercarga y la traza anómala. Las otras 230 no tienen ninguna que conserve el marco del Modelo Estándar.
* **28:666 está entre ellas**, y ahí la isometría conserva la trialidad sobre las raíces.
* **No está calculado** cómo actúa sobre los campos. Sin eso no se sabe si prohíbe μ. Es lo único visto aquí que podría hacerlo.

## Qué es exacto y qué no

| afirmación | estado | por qué |
|---|---|---|
| Búsqueda completa de caracteres de orden 3 (con las condiciones del criterio) en 284 entradas: 27 los tienen, 14 con D = 0 para las cargas | *numerical*, aritmética entera | árbol completo; los 2568 «no» de D llevan certificado racional |
| Solo dos dejan solo el Modelo Estándar | *numerical* | en 11 quedan U(1) de más por programa lineal; en 26:1055 los 6 caracteres dan un mínimo de D² distinto de cero, 3/58 o 63/638, desde todos los arranques. No es una demostración |
| Operadores prohibidos y masas ausentes | *symbolic* sobre etiquetas numéricas | reglas de selección, valen para todo coeficiente |
| Masas y Yukawas «permitidos» | **cota superior** | una regla que permite un término no dice que su coeficiente no sea cero |
| Clase 0 frente a clase 1 | sin decidir en 91 | «no encontrado» no es «no hay» |
| 31:773 (174) no unifica | *numerical*, un lazo | programa lineal con todas las masas libres; sin umbrales |

**No hay coeficientes sorteados** en ningún programa de esta tarea. Lo único al azar son los arranques para resolver D = 0.

**Controles.** Cero violaciones en todos los acoplos cúbicos permitidos de las 284. En 28:666, sin simetría impuesta, los rangos coinciden orden a orden con los de `det192-tests`, hechos con otro método: Q 1, u 2, e 2, d 1, 5, 5, 6, octete 0, 0, 0, 1; en L la cota es igual o mayor. Los pares extra coinciden con R6412.

## Qué ha cambiado en los criterios

1. **Criterio 5 y 6, de filtro a orden** (R7600). No tener Z₃, top cúbico o unificación ya no aparta.
2. **D con las raíces ocultas** (sección 219). El programa que había solo usaba las cargas; ahora D se resuelve con todos los generadores. Hizo falta: 26:1055 pasaba el filtro antiguo y cae con el completo.
3. **Goldstones.** Los multipletes comidos se descuentan con su carga, como ya pedía el criterio 2.
4. **Marco de las cargas.** La lista guardaba color, débil e hipercarga en coordenadas que dependen de la librería de álgebra lineal. En esta máquina 43 de las 284 entradas salían mal. Se han reconstruido en la misma clase, con el mismo contenido: `data/det192_filters_embed.jsonl`. Quien use `index_audit.json` en otra máquina debe pasar antes por ahí.
5. **No se hacen** el segundo motor del espectro ni el control con un contenido de a2cubed que pedía el criterio.

## Límites

* Solo las 284 entradas guardadas; contenidos repetidos se guardaron una vez, y en 41 entradas se tomó la primera inmersión con el contenido correcto.
* Cargas iguales para las tres familias y todos los pares con masa permitida. Una simetría que deje un par ligero protegido no entra en la cuenta.
* Paridades: hasta 20 por modelo y grupo, y tres intentos de D. Es una búsqueda.
* El espectro de 28:666 (clase 666) está comprobado con el motor exacto en R6412; la entrada 129 concreta no tiene un segundo código para su hipercarga. Un autor.
* F = 0, tamaños de acoplos, neutrinos, dilatón y supersimetría: nada.

## Títulos propuestos

- R7848 (`numerical`): Among the 284 stored det 192 entries at (2, 2, 10/3), 27 have an exact order-3 label symmetry that forbids udd, QQQL and uude; exactly two (28:666 and 31:773) were found to keep one at D = 0 with every generator and only the Standard Model left
- R7849 (`numerical`): 28:666 (entry 129) has an exact, anomaly-universal baryon triality with a cubic top, D = 0 leaving only the Standard Model, and masses allowed for all extra pairs but one octet within five vevs
- R7850 (`symbolic`): In 28:666 with that triality the octet gets no superpotential mass below 16 vevs, for any coefficients
- R7851 (`numerical`): 31:773 (entry 174) with baryon triality misses one-loop unification by 2.19 in 1/alpha with every pair mass free, without thresholds
- R7852 (`numerical`): In det 192 the labels give W order 3; 54 of the 284 entries have a lattice isometry with W to -W that fixes colour, weak and hypercharge, 28:666 among them; its action on the fields is not computed
- R7853 (`numerical`): Ranking of the 284 entries: 75 keep a matter parity at D = 0 with only the Standard Model, 91 undecided
- R7854 (`numerical`): The stored embeddings of index_audit.json depend on the linear algebra library; 43 of 284 had to be rebuilt
- R7855 a R7857: sin usar.

## Siguiente paso

Una pregunta finita: **¿prohíbe μ la isometría W → −W de 28:666, y puede conservarse junto con la trialidad?** Calcular sus fases sobre los 310 campos (como en R7380 a R7383), y ver si queda un conjunto de vevs invariante con D = 0. Sí: un modelo con protón y Higgs protegidos por simetrías exactas, y entonces merece la pena F = 0. No: el Higgs ligero de 28:666 pide un ajuste, como en el resto. Son ocho trialidades y una isometría.

Programas: `det192_filters_embed`, `_fields`, `_scan`, `_masses`, `_orders`, `_anomaly`, `_mirror`, `_action`, `_forces` y `_rank`. Datos: `det192_filters_ranking.json`, `_masses.jsonl.gz`, `_mirror.jsonl`, `_embed.jsonl`.

# Criterios originales, escritos y subidos antes de calcular (corregidos arriba)

**Entrada.** Todas las entradas (2, 2, 10/3) de `data/index_audit.json` (R6412): N = 1, tres familias netas, cargas enteras. No se
buscan redes ni desplazamientos nuevos. Lo que se diga vale para esas entradas; la lista guardó una sola vez los contenidos repetidos.

**Qué es una simetría aquí.** Un carácter χ del grupo de etiquetas exactas: las 22 cargas p, el momento derecho P_R en E6* (el giro derecho
escrito como desplazamiento de E6) y el momento H, módulo las relaciones de los osciladores ∂X bajados. W es (0; 0; 1,1,1).

**Adaptaciones respecto a a2cubed-filters-91** (@ ee601730):

1. *Color y débil son diagonales* de dos factores de nivel 1. χ tiene que valer 0 en las seis raíces simples de las dos mitades. Así conmuta con el
   Modelo Estándar y sobrevive a los vevs que unen las mitades. Un elemento que solo gire una mitad no cuenta.
2. *La rotura se come estados.* De los pares se descuentan las raíces rotas, con su carga bajo χ: con W neutro no cambian el neto; con W cargado sí.
3. *Neto con fases.* Para cada tipo: número con fase j menos número del conjugado con fase w − j. Familias: tres con **una** sola fase en Q, u, d, e y L;
   el resto, cero (todo par extra puede pesar). H_u y H_d: fases w − Q − u y w − Q − d; e y L compatibles con Q, d (Yukawas). μ puede estar permitido o no.
4. *Hipercarga.* Los caracteres se cuentan módulo la propia hipercarga (y con ella el centro del Modelo Estándar).
5. *D = 0* con los 22 Cartan y **todas** las raíces, incluidas las que rompen las mitades, el término de Fayet-Iliopoulos y solo singletes invariantes bajo χ.
   Pasa si quedan exactamente 12 generadores. «Sí» es numérico (residuo < 1e-12); «no» es una búsqueda, salvo que un programa lineal lo excluya.
6. *Fuerzas*, como en det192-tests: un lazo, masa propia por copia, fallo ≤ 0,5. Con Z₃ protectora el color puede bajar a 2,5 TeV; con paridad sola, Q, u y d ≥ 10¹⁶ GeV.
7. *Top*: acoplo cúbico Q u H_u permitido por todas las reglas, con Q, u y H_u en las fases ligeras de χ.

**Órdenes.** 2 y 3 completos. 6 como producto de una paridad y una Z₃ que ya cumplan 3. Otro orden solo si la fase de W lo permite.

**Clases que se buscan** (w = W, m = H_uH_d, x = L H_u, t = QQQL):
paridad de materia (orden 2: prohíbe udd, QLd, LLe, L H_u); trialidad bariónica (orden 3, w = m = x = 0, t ≠ 0); B + L − 2Y (orden 3, prohíbe udd, QQQL y
uude, con neto de singletes cargados N = +3 de la fase que da L H_u N); hexalidad (paridad × trialidad); y las R (w ≠ 0) por separado.

**(a)** Z₃ exacta (trialidad, o B + L − 2Y con N = +3) con top, D = 0 y fuerzas en el mismo carácter. **(b)** solo paridad con lo mismo. **Hexalidad** aparte.

**Pregunta de la fase de W.** Primero a mano: qué fases puede tener W. Si hay un elemento con 3w ≠ 0, se comprueba en todas las entradas.
Hay dos clases de elemento: los que son caracteres de las etiquetas, y los que además mueven la red izquierda (g_L; g_R). Los segundos se miran con una
condición exacta sobre V (Kac), no sobre los campos.

**Controles.** El espectro publicado de 26:1055 (det192-check); 28:684 (det192-36-1527); y un contenido de a2cubed con simetrías publicadas pasado
por el mismo contador de netos. Además, cada relación usada debe anular los acoplos cúbicos permitidos: Σ χ = w en todos.

**Segundo motor** para los supervivientes: espectro con `det192_check_spectrum` y órdenes de las masas de los pares.
Un negativo limpio, con su alcance exacto, es un resultado.
