# t2-vacuum: ¿tiene T2 un vacío que resista a todo orden, y qué sale de él?

Tarea `t2-vacuum`, `opus-5.5-high` (Opus 5.6), 26 de diciembre de 2026. IDs propuestos R8050 a R8059 (solo propuestas). Sin PR. Un autor, nadie lo ha revisado.
T1 y T2 = R1 y R2 de `t0-top.md`: rígidos Z6-II de A3⁸ #8 con T = 0 (sin U(1) anómala), k_Y = 8/3 y 11/3.

Palabras: **S** = campos neutros con valor de vacío. **Grado** = número de campos de un término de W (cúbico = 3). **Permitido no es distinto de cero**: solo están
calculados los coeficientes cúbicos. **m_S** = masa de los compañeros supersimétricos. Pareja (1,2)₀ = dos dobletes débiles sin hipercarga, con carga eléctrica ±½.

## 0. Resultado

1. **T2 no tiene, que hayamos encontrado, un vacío exacto con el grupo del Modelo Estándar.** Ningún carácter de orden 3 (3¹⁸, todos mirados) protege W dejando D = 0 y rango
   completo. La mayor dirección con F = 0 a todo orden que aparece (52 campos) deja un grupo mayor que el Modelo Estándar. Lo mejor de T2: D = 0 con todos los generadores
   y **F = 0 hasta grado 6**; el primer término que la rompe es de grado 7.
2. **Corrección a `t0-top`: T2 nunca se queda en el Modelo Estándar exacto.** Siempre sobra **un fotón oculto**. Un SU(4) oculto = SO(6) solo ve los campos neutros como cuatro
   vectores, y cuatro vectores dejan un SO(2). Solo lo sienten las partículas de carga ±½; quarks, leptones y Higgs son neutros. No choca con lo medido por sí solo.
3. **T1 sí tiene un vacío exacto**: 75 campos, D = 0 a 1,6·10⁻⁶⁰, F = 0 a todo orden para cualquier valor de los coeficientes, 43 direcciones planas,
   grupo ME × SU(2) × SU(4) ocultos. **Precio:** 3 parejas e, 5 de dobletes además de la de Higgs, 2 d, una (1,2)₀ y seis de singletes ±½ sin masa a todo orden, y **no da las fuerzas**.
4. **El top cúbico es distinto de cero en los dos, exacto:** y_t = g × (mezcla del Higgs y del u^c). Con g ≈ 0,71 y sin mezcla, m_t corrido ≈ 178 GeV × sen β a un lazo
   (medido ≈ 163). En T2 solo un quark up pesa a grado 3; en el vacío exacto de T1, solo uno pesa a cualquier grado.
5. **Regla exacta nueva:** si *todas* las partículas de carga ±½ reciben masa de W, ninguna simetría discreta puede proteger el vacío (105 de 105 emparejamientos en T2, 720 de 720
   en T1). Así que «vacío protegido» y «sin cargas ½ ligeras» no van juntos. Salidas: que un grupo oculto las confine, o que su masa venga de romper la supersimetría.
6. **Fuerzas.** Solo con el contenido mínimo el fallo es 8,6 (T2) y 6,7 (T1) en 1/α. T2 necesita ligeras unas 4 parejas d y 4 parejas (1,2)₀, y pesadas las e y las L. T2 tiene
   justo esas (8 y 4), pero ninguna de las simetrías miradas las deja ligeras a ellas solas con D = 0. Con masas determinadas, el mejor fallo de T2 es 3,8. **No pasa.**

Los dos siguen abiertos por falta de coeficientes, no por un choque con el experimento. T1 queda por delante de T2.

## 1. Segundo código (R8050, numerical y symbolic)

Escrito desde el código de pegado de A3⁸, sin `strings4d`. Coincide en todo en los dos modelos: 252 campos (carga, sector, momento H), 48 raíces, empalme de niveles, T = 0 (10⁻¹²),
Σqqq = 0 en todas las componentes (3·10⁻¹³ en T2, 8·10⁻¹³ en T1), k_Y = 11/3 y 8/3, tres familias netas completas. Ternas Q u^c H con carga cero: 3 en T2 y 5 en T1, todas con suma de momentos H (1,1,1) y
momento derecho total cero (10⁻¹⁶). Cada carga tiene un solo vértice. El coseto del desplazamiento y las definiciones salen de los datos de `t0-top`; el espectro, no.

## 2. El top (R8051, symbolic)

* En el marco donde el giro derecho es un desplazamiento, cada campo es una exponencial pura. Tres exponenciales con momento total cero tienen correlador de módulo 1.
  La normalización sale de reducir super Yang-Mills: √2·g·f con componentes de raíz da W = g Φ₁Φ₂Φ₃. Luego **y = g exacto** para cada terna.
* T2: Q45·(u96 H223 + u97 H244 + u102 H155). Los tres con el **mismo** Q: una sola masa. y_t = g |proyección sobre el H y el u ligeros| ≤ g.
* T1: Q101·(u168 H115 + u135 H158 + u118 H180) + Q117·(u168 H92 + u42 H143).
* Número: g(cuerda) ≈ 0,71 si 1/α ≈ 25. A un lazo, y(cuerda) = 0,71 / 0,6 / 0,5 da 178 / 173 / 165 GeV × sen β (compañeros a 1 TeV). El medido pide mezcla pequeña o tan β ≈ 2-3.
  Dos lazos, umbrales y extras de color ligeros cambian esto; es una orientación (heuristic).

## 3. ¿F = 0 a todo orden? (R8052 a R8055)

**La regla.** Un término pide carga cero, momento H y momento derecho (con sus cambios de cuadro). Módulo esos cambios, **W tiene orden 3 exacto**: la regla R universal es un Z3.
Una simetría que prohíba todo W es ese Z3 por un elemento del grupo gauge. Queda una pregunta finita: qué caracteres dejan S con D = 0 y ningún campo con la clase de W.

| | T1 | T2 |
|---|---|---|
| caracteres de orden 3 | 3¹⁴, todos | 3¹⁸, todos |
| sin ninguna fuente F, por recuento | 7 | 2450 |
| de ellos, con D = 0 y rango completo | **2** (75 campos cada uno) | **0** |
| con un Z2 más | 419 conjuntos, 139 nuevos | 0 en 27 núcleos |
| con un Z3 más | no mirado | 0 en los 141 mayores de 951 (resto sin mirar) |

* **T1, vacío exacto (R8052).** W no está en el retículo de S, y tampoco W menos ningún neutro: ni W ni F reciben término alguno. Los 32 generadores que sienten los neutros se rompen,
  masa² mínima 1,15 en unidades del vev. 75 − 14 − 18 = 43 direcciones planas complejas. Vale para cualquier coeficiente (perturbativo en la cuerda, árbol y lazos por la simetría; no dice nada
  de efectos no perturbativos).
* **T2, el casi vacío de 74 campos no existe a vevs pequeños (R8053).** Tenía dos fuentes F netas y 22 direcciones de sobra. Pero cada F es lineal en 22 campos y los cúbicos (φ111·φ145, φ111·φ192)
  tienen coeficiente exacto no nulo: obligan a φ111 ≪ los demás, y D = 0 obliga a φ111 ≳ los demás. Contradicción. Queda la cara de 52 campos.
* **T2, 52 campos.** F = 0 a todo orden, D = 1·10⁻⁶⁰, pero rango 12 de 18: sobran 17 generadores ocultos y cuatro raíces de hipercarga ±1. No es el Modelo Estándar.
  Conjuntos exactos de rango 17 salen por docenas mirando solo las U(1); **todos caen** al exigir los D no abelianos. Diecinueve búsquedas que lo agrandan paso a paso vuelven a él; otra
  acaba en 52 campos con más grupo sin romper (órdenes fijos por semilla, búsqueda acotada, no prueba).
* **T2, punto con todo permitido.** Sin 5 campos (9, 28, 133, 145, 192), F = 0 hasta grado 6. La rotación oculta que cumple D lo lleva a 91 campos encendidos, D = 8·10⁻⁶¹,
  masa² mínima 0,25. Primer término F a grado 7 en 49 campos. Hasta grado 6 los invariantes ocultos de W son cinco (uno cúbico, cuatro quínticos): dan masa a 4 de los 93 neutros,
  53 son Goldstones y **quedan 36 direcciones** que decide el grado 7 en adelante. Sin simetría R no hay prueba de que se cumplan todas.
* **Sin simetría R el tamaño del vacío tampoco es libre** (heuristic): si W es homogéneo a orden dominante, reescalar los vevs siempre es plano. Se fija equilibrando grados distintos,
  y eso pide vevs de orden 1 o coeficientes pequeños.

**T1 con pocas parejas (R8054, numerical).** 14084 conjuntos (420 tipos) dejan una sola pareja de Higgs protegida, acoplada al top, y permiten masa a casi todo lo demás; queda siempre una pareja con carga ½.
El mejor (46 campos) permite rango 3 en up, 2 en down y 2 en leptones, y prohíbe entre los campos ligeros uᶜdᶜdᶜ, Q dᶜ L y uᶜuᶜdᶜeᶜ a todo orden (Q Q Q L no). Con 40 de sus campos,
F = 0 hasta grado 7 y el primer término sale a grado 8. **No es un vacío probado**: 19 condiciones F contra 30 direcciones, y Newton con un juego fijo de coeficientes siempre acabó en un punto con un generador sin romper.

## 4. El fotón oculto de T2 (R8055, symbolic)

En un punto genérico con *todos* los neutros encendidos se rompen 53 de 54 generadores (rango exacto módulo un primo). La dimensión del grupo que queda solo puede subir en puntos
especiales, así que **al menos uno queda siempre**. La causa: los neutros con carga del SU(4) oculto son (2,2,6), cuatro vectores de SO(6), y SO(6) → SO(2).
El criterio de raíces de `t0-top` no lo ve, porque ese U(1) no está alineado con los pesos.
Solo lo sienten los ocho campos (1,2)₀ = (2, 4) + (2, 4̄), con carga ±½. No se mezcla con el fotón a un lazo: esos dobletes no tienen Y y su T₃ suma cero.
En T1 el rango es 32 de 32: no hay obstáculo.
*Idea a comprobar:* si los cuatro vectores se apagan, el SU(4) queda entero, con dos sabores, y confina a escala alta. Las cargas ½ solo existirían en parejas enteras. Con el SU(4) entero
tampoco hay vacío protegido de orden 3 (3¹⁵ mirados). En T1 el SU(2) oculto es quien las ata, con un Λ muy bajo si pesan TeV (cuerdas ocultas largas).

## 5. Qué sale en cada vacío (grado más bajo permitido; «0» = prohibido a todo orden)

| | T1 exacto (75) | T2 hasta grado 6 (91) |
|---|---|---|
| parejas u | 2, las dos con masa desde 3 | ninguna |
| parejas d | 3: una con masa, **2 sin masa siempre** | 8, permitidas desde 3-4 |
| parejas e | 10: **3 sin masa siempre** | 13, desde 3 |
| dobletes H_u L | 10: **6 sin masa siempre** | 6, desde 3 |
| (1,2)₀ y ±½ | **1 y 6 sin masa siempre** | 4, desde 9 con este S (5 si se enciende cualquier neutro) |
| Higgs del top | protegido, μ = 0 | no protegido: su masa se permite desde 5, hay que elegir que sea ligero |
| up / charm / top | 0 / 0 / **3** | otro Q desde 5 / desde 5 / **3** |
| down | Q117 y Q101 a 3, Q47 a 4 (campo a campo); rango 2 con un solo H_d de los ligeros | cada Q desde 4: abajo más ligero que arriba |
| leptones cargados | L L eᶜ desde 5; 0 con los campos ligeros y un H_d | desde 3 |
| neutrinos (L H_u N) | desde 3; (L H_u)² prohibido sin N | desde 5 |
| uᶜdᶜdᶜ | 0 entre los campos ligeros (3 con los pesados) | desde 6 |
| Q dᶜ L extra | permitido | desde 4 |
| Q Q Q L / uᶜuᶜdᶜeᶜ | permitido (≥ 9) / 0 entre ligeros | desde 5 / desde 6 |

En T2, Q dᶜ L (4) y uᶜdᶜdᶜ (6) juntos ponen en riesgo el protón: sus productos tendrían que ser muy pequeños y nada en el modelo lo garantiza. En T1 el protón solo queda expuesto al término de dimensión 5.

## 6. Fuerzas a un lazo, sin umbrales (R8056, numerical)

| contenido, sin ajustar nada | T1 (k 8/3) | T2 (k 11/3) |
|---|---:|---:|
| solo Modelo Estándar supersimétrico, compañeros a 1 / 10 TeV | 6,7 / 7,1 | 8,6 / 9,1 |
| 1/α₃, 1/α₂, (1/α_Y)/k en la cuerda, 1 TeV | 27,2 · 25,4 · 13,8 | 27,2 · 25,4 · 10,0 |
| vacío exacto de T1, extras a m_S = 1 TeV | acoplo fuerte antes de la cuerda | (no hay) |
| el mismo, extras a 10¹⁰ GeV | 15,1 | (no hay) |
| mejor contenido protegido con D = 0, todo a m_S | no menor que 3,5 | **3,8** (3 d, 2 L, 2 (1,2)₀) |

* **Qué pide el ángulo débil medido:** materia con color y con isospín débil y casi sin hipercarga. En aritmética, 4 parejas d y 4 parejas (1,2)₀ a unos 3 TeV bajan el fallo a 1,07 con 1/α ≈ 6.
  Las parejas e y L empeoran y tienen que ser pesadas.
* **T2 las tiene**, y si cada masa es libre el fallo baja a 0,5 o menos. Es un ajuste: **no cuenta como acierto**. En T1 ni con masas libres baja de 2,5 (compañeros ≥ 1 TeV).
* Hay 216 caracteres de T2 que protegen exactamente {4 d, 4 (1,2)₀, un Higgs}, con fallo 1,05. Ninguno admite D = 0 con rango completo. Es lo más cerca que llega la estructura.

## 7. Las trece comprobaciones (R8057)

G = garantizado, P = posible (permitido, sin valor calculado), X = no se cumple en ese vacío.

| | comprobación | T1 exacto | T2 hasta grado 6 |
|---|---|---|---|
| 1 | grupo y tres familias | **G** (más SU(2) × SU(4) ocultos) | **G** salvo un fotón oculto siempre; que F = 0 siga, P |
| 2 | cargas enteras | X como partículas libres; P si el SU(2) oculto las ata | P (masa permitida, o SU(4) que confina) |
| 3 | μ ≤ m_S | **G** (μ = 0 a todo orden) | P, con condiciones elegidas |
| 4, 5 | fuerzas | X con todos los extras a una escala | P solo con masas elegidas |
| 6, 7 | protón, dimensión 5 y 6 | P / no calculada | P / no calculada |
| 8 | parejas extra pesadas | X en W; masa solo al romper la supersimetría | P (todas permitidas) |
| 9 | y_t ≥ 0,4 | P (y_t = g × mezcla, g ≈ 0,7) | P (igual, y el Higgs hay que elegirlo) |
| 10 | charm/top y up/top | X (los dos cero a todo orden) | P (desde grado 5) |
| 11 | bottom/top | P (desde grado 3-4) | P (desde grado 4) |
| 12 | tau/bottom | X con un solo H_d ligero (cero) | P |
| 13 | neutrinos | P | P |

**Elegido:** red, plano, desplazamiento e hipercarga (de `t0-top`), el conjunto S, y en T2 qué pareja de Higgs es ligera. **Ajustado:** ningún número. **Reproducido con garantía:** T1, dos de trece (1 y 3)
con 43 direcciones planas libres; T2, ninguna completa.

## 8. Qué está comprobado y qué no

* **symbolic:** espectro y anomalías, coeficiente cúbico, regla Z3 de W, emparejamientos (105 y 720), vacío exacto de T1 (retículo entero), fotón oculto (rango módulo un primo).
* **numerical:** puntos D = 0 (60 cifras), recorridos completos de orden 3, tablas de grados, Hessiano con coeficientes invariantes fijos, fuerzas a un lazo.
* **Límites.** Protección de orden 9, o combinada con Z5, Z7, etc., no está recorrida; con Z2 solo se miró un representante por tipo; con Z3 falta la mayoría de los núcleos de T2.
  Los mejores fallos de §6 salen de conjuntos con al menos tantas direcciones D-planas como condiciones F.
  «Estable» en los recorridos usa solo las U(1) (necesario); los D no abelianos se comprobaron en los conjuntos con nombre. Los recorridos con Z2/Z3 y el de los 14084 conjuntos se hicieron con programas de trabajo
  que no están en el repositorio: solo sus conjuntos finales. La tabla de grados de T2 usa los 88 campos de partida, no los 91.
  No hay coeficientes de grado mayor que 3, ni umbrales, ni dilatón, ni rotura de supersimetría.
* **Fallado:** la solución numérica de un T1 con pocas parejas (siempre degenera), y unos 4100 conjuntos más de T1 con pocas condiciones F solo se contaron, no se resolvieron.

## 9. Títulos propuestos para el registro

* R8050 (symbolic): A second construction from glue vectors reproduces the full spectra, anomaly freedom and cubic top triples of T1 and T2.
* R8051 (symbolic): In T1 and T2 every allowed cubic top coupling equals the gauge coupling; T2 gives one heavy up-type quark at cubic order.
* R8052 (symbolic): T1 has a D = F = 0 vacuum exact to all orders in alpha' perturbation theory for any coefficients, with gauge group SM x SU(2) x SU(4).
* R8053 (numerical): No order-three discrete symmetry protects a full-rank D-flat vacuum of T2; the 74-field candidate is excluded at small vevs by its cubic terms.
* R8054 (numerical): T1 has D-flat sets with one protected Higgs pair coupled to the top and F = 0 through degree 7; solution for generic coefficients open.
* R8055 (symbolic): Neutral vevs can never break T2 to exactly the Standard Model: SU(4) with four sextets leaves a hidden U(1) felt only by half-charged states.
* R8056 (numerical): One-loop forces of T1 and T2: no symmetry-determined content fits; T2 needs light d and (1,2)_0 pairs and heavy e and L pairs.
* R8057 (numerical): Thirteen checks of the exact T1 vacuum and of the degree-six T2 vacuum.
* R8058 (symbolic): In T1 and T2, mass terms for all half-charged states always generate the class of W, so no discrete symmetry can protect such a vacuum.
* R8059: libre.

## 10. Siguiente paso exacto

1. **Pasar `t2_vacuum_stabilizer.py` por todos los modelos en curso**, T3 el primero (minutos por modelo). Dice si «grupo exacto del Modelo Estándar» es posible. El criterio de raíces no basta.
2. T1: calcular los coeficientes de grado 4 y 5 que entran en los conjuntos de 46 y 40 campos, y resolver F = 0 con ellos. Es lo que decide si existe un T1 con pocas parejas.
3. T2: solo si sale un coeficiente de grado 7. Hasta entonces, en reserva.

## 11. Cómo repetirlo

`PYTHONPATH=src:agents/opus-5.5-high/scripts`. Tabla de campos: `t2_vacuum_dump.py` (necesita los datos del censo). Segundo código: `t2_vacuum_check.py`. Protección y emparejamientos: `t2_vacuum_scan.py`
con `t2_vacuum_scan.c`. Fotón oculto: `t2_vacuum_stabilizer.py`. D = 0: `t2_vacuum_point.py`. Hessiano: `t2_vacuum_hessian.py`. Grados: `t2_vacuum_couplings.py`. Fuerzas: `t2_vacuum_forces.py`.
Datos: `t2_vacuum_defs.json`, `t2_vacuum_sets.json`, `t2_vacuum_points.json`.

## Criterios, fijados antes de calcular (26 de diciembre)

Leído antes: `RULES.md`, `t0-top.md`, `su3-7-vacuum.md`, `su3-7-nine.md`, `coefficient-rule.md`, los programas `t0_top_*` y las reglas de `rigid_census_vacua.py`. Nada ejecutado.

1. **Segundo código.** Escrito desde el código de pegado de A3⁸, sin importar `strings4d`. Tiene que dar la misma lista de fermiones izquierdos (carga, sector, momento H, momento derecho), T = 0, anomalías cero
   (gauge, mixtas y gravitatoria), tres familias netas y las tres ternas del top con la suma de los tres momentos nula. Si no coincide, es lo primero del informe.
2. **Coeficiente cúbico.** Si los tres campos son exponenciales puras en el marco donde el giro es un desplazamiento y el momento total es cero, el correlador es una fase: |coeficiente| = 1 exacto. Se comprueba que cada carga tiene un solo vértice.
   La relación con g se fija con la reducción de super Yang-Mills (campo canónico, componente de raíz), no de memoria. y_t se da como múltiplo de g y luego el número con los datos de las fuerzas; se dice el factor de mezcla del Higgs si lo hay.
3. **F = 0 a todo orden.** Regla entera: carga de 22 componentes, sector mod 6, momento H (k_i ≥ 0 cambios de cuadro en cada plano) y momento derecho (suma de k_i raíces permitidas). Un término está prohibido solo con certificado exacto
   (carácter o programa entero sin solución). Respuestas posibles: *protegido a todo orden*; *genérico* (cuenta F menos relaciones contra direcciones D-planas, y solución de las primeras ecuaciones con lo que se pide de los coeficientes);
   *aislado* (tantas ecuaciones como incógnitas: sin decidir); *roto* (qué término y a qué grado). Una búsqueda acotada que no encuentra se dice así.
   D = 0 cuenta con todos los generadores, también los ocultos no abelianos y los que llevan hipercarga. Un punto numérico solo cuenta con V < 1e-50.
4. **Masas por estructura.** Por clases de la simetría discreta que queda: mínimo garantizado sin masa, máximo permitido y grado más bajo de cada término. «Permitido» nunca se escribe como «con masa». Goldstones fuera.
5. **Higgs.** El top cuenta solo si el H_u de la terna puede quedar ligero: garantizado (protegido), posible sin condiciones, o con n condiciones elegidas.
6. **Fuerzas a un lazo**, k = (11/3, 1, 1), M_cuerda ligada a g: (a) solo el contenido mínimo sin masa, compañeros a 1 y 10 TeV; (b) con masas solo si están determinadas; (c) qué contenido extra entre medias haría falta, como pregunta de aritmética.
   Se da el fallo en 1/α sin ajustar nada. Umbral de siempre: ≤ 0,5. Un ajuste con masas libres no cuenta como acierto.
7. **Trece comprobaciones** en tres columnas: garantizado / posible / prohibido, con los datos elegidos y los reproducidos.
8. Solo el experimento y la consistencia matemática excluyen. Sin sorteos de coeficientes para buscar; si hace falta un ejemplo, uno, dicho como tal. T1 después de T2 con los mismos criterios. Seis horas, un proceso.
