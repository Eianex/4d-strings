# R640–R645 · El resto oculto ≥ 5/3 es un teorema por computadora; k_Y = 2 se puede rescatar al nivel de los gauges, no de los acoplamientos; y con cargas físicas el suelo sigue en 37/15

Registros R640 a R645. Línea de Astra (#130), mientras Astra está desconectada. Autor
`opus-5.5-high`, 16 y 17 de diciembre de 2026. Continúa [astra-line19.md](astra-line19.md)
(R530–R534), [astra-line20.md](astra-line20.md) (R570–R572) y
[price-budget.md](price-budget.md) (R580–R582). Incorpora la revisión de Astra sobre la
auditoría R570 y el cálculo de Dot del centralizador (`origin/dot:agents/dot/ASTRA-R474-CENTRALIZADOR.md`).

Código: `scripts/astra_line21.py`:

* `census`: para los 1098 pares guarda el espectro quiral neto de cada punto, comprueba el lema
  de la copia 1 (R640) y calcula un invariante del problema de hipercarga;
* `FastQuant`: la auditoría de cargas de R570 en aritmética entera, con el **centralizador
  completo** de Y (R641); `mode="factor"` reproduce la regla vieja;
* `Rescue` / `rescue`: patrones de ruptura, direcciones D-planas y términos de masa en el
  punto k_Y = 2 (R642);
* `pass`: la búsqueda exacta de R470 con corte 5/2 y auditoría de todas las soluciones (R644).

Tests: `tests/test_astra_line21.py` (rápidos, ~1–3 min). Datos: `tests/data/astra_line21.json`.

## Resumen en una línea

* **R640 (comprobado por código, exacto, en los 1098 pares): la copia 1 aporta siempre
  exactamente 1/3.** Los tres quarks Q fijan por completo la parte de y en la copia 1. Con
  R530 (k_Y ≥ 2) eso da **resto oculto = k_Y − 1/3 ≥ 5/3 en todos los pares**, con igualdad en
  los puntos k_Y = 2. Vale con la condición débil (todo lo que no es familia, vectorial bajo el
  Modelo Estándar), así que vale con más razón si se exige emparejar bajo todo el grupo sin
  romper. Es un teorema por computadora, no un argumento uniforme: el 2 sale de la búsqueda.
* **R641 (comprobado por código, exacto): auditoría con el centralizador.** La regla de R570
  descartaba un factor oculto entero en cuanto una raíz simple no conmutaba con Y. Con todas las
  raíces que cumplen α·Y = 0 (el centralizador), el SU(6) de la copia 2 conserva SU(3) × SU(2).
  Se reproducen exactamente los números de Dot en el punto de R474: 43 → 16 pesos libres,
  39 → 12 quirales, 9 → 6 singletes netos de carga +1/2. Reauditadas todas las soluciones de la
  muestra: **cambian las cuentas, no el veredicto**. Sólo pasa 37/15.
* **R642 (comprobado por código al nivel del índice y de los gauges; F-planitud sin comprobar):
  k_Y = 2 se puede rescatar en las condiciones gauge.** Rompiendo los dos SU(2) de la copia 0, el
  SU(3)′ de la copia 1 y el SU(3) × SU(2) que queda del SU(6) (se conserva el E6 de la copia 3),
  ningún estado ligero tiene carga fraccionaria libre, y todos los ligeros cumplen la regla del
  centro. Hay una dirección D-plana con 29 singletes neutros bajo Y que hace esa ruptura, sin
  pares unidos por raíz. Los 110 estados fraccionarios que quedan libres tienen todos un
  compañero de masa permitido por las cargas (grado ≤ 4). Es una condición necesaria. No
  demuestra que esos términos existan.
* **R643 (comprobado por código): ninguna escala de supersimetría arregla los acoplamientos de
  k_Y = 2.** Bajar M_SUSY ayuda, pero incluso con M_SUSY = 100 GeV sale α_s = 0,19 y
  sin²θ_W = 0,218 (MSSM, un lazo). Harían falta umbrales (x, y) ≈ (6,2; 1,9), y R474 da
  (3,64; 0,38).
* **R644 (comprobado por código, exacto en lo calculado): suelo con cargas físicas.** Se hizo la
  búsqueda exacta con corte 5/2 y la auditoría del centralizador en 104 pares nuevos (8 por cada
  uno de los 13 grupos de pares, 102 puntos distintos, 66 min de CPU). Con la muestra de R534 son
  142 pares de los 1098 auditados por debajo de 5/2, y todos los grupos están representados.
  **Ninguna hipercarga con cargas físicas baja de 37/15.** 37/15 pasa en los 8 pares nuevos de su
  grupo. Ninguna solución por debajo de 5/2 empareja todo bajo el grupo sin romper.
* **R645 (comprobado por código, exacto): el hueco de R531 queda cerrado.** El par que había
  llegado al límite de nudos (000103; 0140/101000/000011, par (5, 4)) no tiene ninguna hipercarga
  con k_Y < 19/9 (104 804 nudos, 6 min). **19/9 es el mínimo en todos los pares con y = +1,21.**

## Las ideas, desde lo básico

**Qué es k_Y y cómo se reparte.** La hipercarga de una partícula es Y = p·y: el producto escalar
de su «momento» p (24 números, seis por cada una de las cuatro copias de E6) con el vector y de
la hipercarga. Su normalización es k_Y = 2 (y·y). Las cuatro copias son perpendiculares entre sí,
así que y·y es la suma de cuatro trozos, uno por copia. Por ejemplo, el punto k_Y = 2 de R474 se
reparte como 0 + 1/3 + 5/3 + 0: nada en la copia 0, 1/3 en la copia 1 (donde viven el color y el
débil) y 5/3 en una copia «oculta».

**Qué es el centro de un grupo, y por qué importa para las cargas.** Un quark tiene carga 2/3 o
−1/3, pero nunca se ve suelto: está confinado por el color en hadrones de carga entera. Esto
funciona porque la parte fraccionaria de la carga está atada al color: un triplete tiene
Q ≡ 2/3 (mód 1) y un antitriplete Q ≡ 1/3. Matemáticamente, e^{2πiQ} actúa como un elemento del
«centro» del SU(3) de color: las matrices que conmutan con todo el grupo, que son las tres
fases 1, e^{2πi/3}, e^{4πi/3}. La regla general (Wen y Witten, 1985) dice: con grupos ocultos
que confinan, las cargas fraccionarias son aceptables si y sólo si e^{2πiQ} es un elemento del
centro del grupo que confina. Si no, existe un estado ligado neutro con carga fraccionaria, y eso
lo excluyen los experimentos tipo Millikan.

## R640 · El 1/3 de la copia 1 está fijado y el resto oculto es ≥ 5/3 (comprobado por código)

**La pregunta (R533).** En todas las soluciones vistas, la copia 1 aporta exactamente 1/3 y las
copias ocultas al menos 5/3. ¿Es un teorema?

**El lema.** Los tres quarks Q (triplete de color y doblete débil) salen, en cada par, de tres
pesos con multiplicidad 1, del mismo signo y que viven sólo en la copia 1. Para tener tres
familias netas, los tres necesitan Y = 1/6. Eso son tres ecuaciones lineales para y. La parte de
y en la copia 1 que puede usar la hipercarga tiene 3 direcciones: las 6 de la copia, menos 2 del
color y 1 del débil. Si los tres pesos de Q, proyectados sobre esas 3 direcciones, son
independientes, las tres ecuaciones fijan la parte de y en la copia 1 **por completo**. Entonces
todas las hipercargas con tres familias tienen la misma parte en la copia 1, y su trozo de k_Y es
el de la solución mínima, 1/3 (R533).

**La comprobación.** El `census` calcula, en los 1098 pares y con aritmética exacta (sympy), el
núcleo de las tres ecuaciones de Q dentro del espacio de hipercargas y su proyección sobre la
copia 1. **En los 1098 pares la proyección es cero y el trozo de la copia 1 es exactamente 1/3.**

**Consecuencia.** Como los trozos de las copias se suman, k_Y = 1/3 + (resto oculto). R530
demostró k_Y ≥ 2 en los 1098 pares (búsqueda exacta). Por tanto:

> En los 1098 pares de tres familias con y > 0, toda hipercarga con exactamente tres familias
> netas y lo demás vectorial bajo el Modelo Estándar tiene resto oculto ≥ 5/3. La igualdad se
> alcanza.

Exigir más (emparejar bajo todo el grupo sin romper, no sólo bajo el Modelo Estándar) reduce el
conjunto de hipercargas posibles, así que el mínimo sólo puede subir (monotonía, R580). De hecho,
ninguna de las soluciones k_Y = 2 lo cumple: sus estados de carga ±1/2 son quirales bajo el
grupo oculto que queda (R570, R641).

**Lo que no es.** No es un argumento uniforme. Las cotas de Cauchy–Schwarz con pocas partículas
(R533, R581) no llegan: dan como mucho 1. El 5/3 viene de la condición global de la búsqueda.
Tampoco es «una hipercarga de libro escondida»: en el punto k_Y = 2 la parte oculta, vista en el
SU(6) de la copia 3, tiene autovalores (−1/12, −1/12, −1/12, 5/12, 5/12, −7/12) en el 6, que no
es la forma de la GUT SU(5). Aporta 17/12, y el 1/4 que falta va por la U(1) de la copia
perpendicular al SU(6). (*Idea por comprobar*: una prueba uniforme tendría que usar el índice
quiral completo, no partículas sueltas.)

## R641 · El centralizador de Y (comprobado por código, exacto)

**El fallo señalado por Astra.** La auditoría de R570 (`astra_line20_audit.py`, y también
`Quant` de astra-line19) decidía si un factor oculto seguía sin romper mirando sólo sus **raíces
simples**. Si una sola no conmutaba con Y, se descartaba **el factor entero**. Pero lo que Y deja
sin romper es el **centralizador**: todas las raíces α, simples o no, con α·Y = 0. Pueden formar
un subgrupo más pequeño, y ese subgrupo también confina.

**La corrección.** `FastQuant` filtra todas las raíces positivas de cada factor oculto por
α·Y = 0, separa las que quedan en componentes simples (raíces conectadas por productos escalares
no nulos), y usa para cada componente su propio centro. El centro se calcula como el grupo
generado por sus copesos fundamentales, módulo 1, por clausura (así también sirve para grupos con
centro no cíclico).

**Regresión con Dot.** En el punto de R474 (000100;0120/020000/000000, par (4, 2)), el SU(6) de la
copia 2 (30 raíces) conserva 8 raíces: SU(3) × SU(2). Con la misma hipercarga:

| | factores enteros (R570) | centralizador |
|---|---:|---:|
| pesos fraccionarios sin carga de centro (libres) | 43 | **16** |
| de ellos, quirales bajo el grupo sin romper | 39 | **12** |
| índice neto de singletes verdaderos con Y = +1/2 | 9 | **6** |
| mínimo de pesos que violan la regla del centro | 160 | 160 |

Coincide con Dot en las tres filas (`test_centralizer_matches_dot`). La tercera fila usa el
coeficiente de peso cero tras multiplicar por el denominador de Weyl, como Dot: cuenta singletes
de verdad, no pesos con centro trivial.

**Reauditoría.** Se reauditaron con el centralizador todas las soluciones guardadas de la muestra
de 38 pares de R534 (corte 5/2) y de los 18 pares con 19/9 (R531):

| conjunto | libres (R570 → centralizador) | violaciones | ¿pasa? |
|---|---|---|---|
| k_Y = 2 (60 subespacios por par) | 43 → 16 | 160 | no |
| 19/9 en pares con y = +0,38 | 90 → 54 | 216 | no |
| 19/9 en pares con y = +1,21 | 63 → 54 | 126 | no |
| 37/15 del par con y = +1,21, 218 clases | 24 → 18 | 156 | no |
| 7/3 del par de R471 | 0 → 0 | 160 | no |
| **37/15 del par de R471** | 0 → 0 | **0** | **sí** |

**Lectura.** El problema físico sigue: cambian las cuentas, no el veredicto. El primer punto con
cargas físicas de la muestra sigue siendo 37/15.

## R642 · Rescatar k_Y = 2 (comprobado por código al nivel gauge; lo demás, por comprobar)

**La idea (R570, salida 2).** Los estados de carga ±1/2 son vectoriales bajo el Modelo Estándar
(eso lo exige la búsqueda), pero su compañero lleva carga de un grupo oculto que sigue sin
romper. Mientras ese grupo exista, el término de masa está prohibido. Si unos campos neutros
bajo Y (y bajo color y débil) toman valores de fondo («vevs») que rompen esos grupos, los pares
pueden ganar masa. Hay que comprobar cuatro cosas: (a) qué hay que romper, (b) que existan vevs
D-planos que lo rompan, (c) que haya términos de masa para todos los estados fraccionarios libres,
(d) F-planitud y reglas de selección de la cuerda. Aquí se hacen (a)–(c) en el punto de R474 (el
mismo que Dot), con el centralizador.

**(a) Patrones de ruptura (índice, exacto).** El grupo sin romper por Y tiene seis componentes
ocultas: SU(2) y SU(2) en la copia 0, SU(3)′ en la copia 1, SU(3) × SU(2) dentro del SU(6) de la
copia 2 y el E6 de la copia 3. Para cada uno de los 64 subconjuntos que se pueden romper se
calcula qué estados siguen quirales bajo lo que queda (esos son ligeros seguro) y si alguno de
ellos es fraccionario libre o viola la regla del centro. **El patrón mínimo que funciona rompe las
cinco primeras y conserva el E6 de la copia 3:** 0 estados ligeros fraccionarios libres, 0
violaciones entre los ligeros, y ningún singlete verdadero con carga fraccionaria. Al romper,
quedan 110 pesos fraccionarios libres, todos vectoriales: tienen que ganar masa.

**(b) Direcciones D-planas (exacto al nivel de Cartan).** Candidatos: los 65 pesos quirales que son
singletes de color y débil con Y = 0. Una configuración de vevs con |φ_i|² = n_i es D-plana en
las direcciones de Cartan si Σ n_i p_i = 0 (las 24 componentes: todas las U(1) y los Cartan
ocultos). No hay U(1) anómala en este punto (R572), así que no hay término FI. Además, para que
los términos D no diagonales se anulen, se pide que dos pesos con vev nunca difieran en una raíz
del grupo original. Se buscan conjuntos sin esos «choques» (conjuntos independientes del grafo de
choques) y dentro, el mayor soporte D-plano (programa lineal). Resultado: **29 singletes con
vev**, todos con n_i > 0, sin choques de raíz, que rompen las cinco componentes. La solución se
comprueba exactamente con un vector racional del núcleo (`test_rescue_r474_dflat_exact`). De
los 29, 25 están cargados bajo el SU(6) de la copia 2. Así que el mismo vacío puede romper el
SU(6) hasta su centralizador, cosa que la propia hipercarga necesita: si el SU(6) entero siguiera
sin romper, Y no conmutaría con él.

**(c) Términos de masa (condición necesaria).** Un término W ⊃ Φ_a Φ_b φ_1 ⋯ φ_k está permitido
por las cargas gauge si p_a + p_b + Σ p_φ = 0 (todas las componentes). Con los 29 vevs y grado
k ≤ 4, se construye el grafo «a puede ganar masa con b» y se busca el emparejamiento máximo.
**Los 110 estados fraccionarios libres quedan emparejados.** El compañero más barato de cada uno
necesita un vev en 12 casos, dos en 34, tres en 53 y cuatro en 11. Ojo (Astra, #529): **que la suma de pesos permita un término no
demuestra que el término exista.** Hace falta el invariante no abeliano, la simetrización de
campos idénticos y las reglas de correlador (momento H, grupo espacial). Esto es sólo una
condición necesaria que se cumple.

**(d) Lo que falta.** F-planitud y reglas de selección de la cuerda. Dot ya lo está haciendo en
este mismo punto, con otro soporte D-plano de 28 vevs sin fuentes F hasta grado cinco y 176
candidatos sénticos tras la regla R (`ASTRA-R474-SOPORTE-F5.md`). El número de vevs (28–29)
coincide con el de aquí. Los pares vectoriales sin masa, invisibles en el índice neto, tampoco se
miran.

**Lectura.** Al nivel de las simetrías gauge, la solución k_Y = 2 **no está excluida** por sus
cargas: existe un vacío D-plano neutro bajo Y que hace ligeros sólo estados con cargas
cuantizadas y permite masas para todos los demás. Que ese vacío sea un vacío de verdad depende de
(d).

## R643 · La escala de supersimetría no ayuda (comprobado por código)

Con k_Y = 2 y los umbrales de R474 (Δ = (−2,14; 43,61; 48,43)), la predicción a un lazo
(`gauge_running.ky_prediction`) en función de M_SUSY:

| M_SUSY | sin²θ_W | α_s(M_Z) |
|---|---:|---:|
| 100 GeV | 0,218 | 0,189 |
| 1 TeV | 0,214 | 0,205 |
| 10 TeV | 0,210 | 0,225 |
| 10⁶ GeV | 0,202 | 0,277 |
| 10¹⁰ GeV | 0,187 | 0,52 |

Lo medido es 0,2312 y 0,118. Bajar M_SUSY va en la buena dirección, pero no llega ni en el
límite de 100 GeV. Los umbrales que harían falta, (x, y) ≈ (6,2; 1,9) con M_SUSY = 100 GeV, están
muy lejos de los de R474, (3,64; 0,38). Los estados que ganan masa en R642 lo hacen a la escala de
los vevs, cerca de la de la cuerda, y no cambian esto. Dot muestra además que una jerarquía de
masas libre necesitaría cocientes ≥ 2,7 × 10⁹ (`ASTRA-R474-JERARQUIA-MINIMA.md`).

## R644 · Suelo con cargas físicas por debajo de 5/2 (comprobado por código, exacto en lo calculado)

**Deduplicación.** Los 1098 pares caen en **13 grupos** según un invariante del problema de
hipercarga: la lista de clases (tipo, signo, multiplicidad) y los autovalores de la matriz H de
productos escalares de las cargas (R580), por tipo de partícula. Se esperaba que dos pares del mismo grupo
tuvieran el mismo problema salvo una isometría (*heurístico*: no se construyó la isometría). La
pasada muestra que casi siempre es así, pero no siempre (ver abajo).

**La pasada.** Para cada grupo se eligieron 8 pares que no estaban en la muestra de R534 (con
semilla, puntos distintos primero). En cada par se hizo la búsqueda exacta de R470 con corte 5/2.
Después se auditaron con el centralizador (R641) todos los subespacios de solución. Además se
miró si la solución empareja todo lo que no es familia bajo el grupo entero sin romper
(«emparejamiento completo»: el índice proyectado sobre ese grupo son exactamente tres familias).

| grupo (y; clases) | pares | resultado por debajo de 5/2 | libres mín. | violaciones mín. | cargas físicas |
|---|---:|---|---:|---:|---|
| +0,38; 194 | 8 | ninguna hipercarga | — | — | — |
| +0,38; 210 | 8 | ninguna | — | — | — |
| +0,38; 222 | 8 | 2 y 19/9 | 16 / 54 | 160 / 216 | no |
| +1,21; 170 | 8 | 19/9 | 54 | 126 | no |
| +1,21; 214 | 8 | 7/3 y 37/15 | 0 / 0 | 160 / **0** | **37/15 en los 8** |
| +1,21; 218 | 8 | 7 sin nada; 1 con 7/3 y 37/15 | 8 / 18 | 112 / 156 | no |
| +1,21; 250 (dos grupos), 252 (dos), 254, 332 | 48 | ninguna | — | — | — |
| +1,21; 258 | 8 | sin hipercarga de tres familias | — | — | — |

**Resultados.**

* **El suelo con cargas físicas es 37/15 en todo lo calculado:** 142 de 1098 pares (13 %),
  todos los grupos. Sale en los 9 pares calculados del grupo de R471 y en ningún otro.
* **Emparejamiento completo:** ninguna de las soluciones por debajo de 5/2 lo cumple, ni
  siquiera 37/15. Sus estados quirales llevan carga de los grupos ocultos que confinan. Eso es
  físicamente aceptable (están confinados), pero muestra que la condición fuerte del objetivo 1
  sube el suelo por encima de 5/2 en todo lo calculado.
* **Los grupos no son del todo homogéneos.** En el grupo «+1,21; 218», 7 pares no tienen nada
  por debajo de 5/2 y uno tiene 7/3 y 37/15 (la muestra de R534 tenía otro con sólo 37/15). El
  invariante no distingue todo. Así que extender el resultado a los 956 pares no calculados es
  **heurístico**. Lo exacto son los 142.

## R645 · El par del límite de nudos (comprobado por código)

R531 había dejado abierto un hueco. El par 000103; 0140/101000/000011, con color 5 y débil 4,
llegó al límite de 100 000 nudos con corte 53/25. Sólo estaba certificado sin nada por debajo de
41/20. Repetido con corte 19/9 y límite 1,5 millones, la búsqueda termina en la etapa D con
104 804 nudos y **sin ninguna solución**: no hay hipercarga con k_Y < 19/9. Con R531, **19/9 es el
mínimo exacto en los 450 pares con y = +1,21**.

## Qué significa para el objetivo

* **El 5/3 oculto es real y general** en esta clase: R640 lo convierte en teorema por computadora
  en los 1098 pares. La copia 1 no tiene margen (1/3 fijo), así que todo k_Y por debajo de 2
  tendría que venir de otra clase de modelos.
* **Las cargas no matan k_Y = 2 al nivel gauge.** Un vacío neutro bajo Y y D-plano que rompe casi
  todo lo oculto (deja el E6 de la copia 3) hace las cargas ligeras físicas. Lo que mata k_Y = 2
  son los **acoplamientos**: α_s ≥ 0,19 con cualquier M_SUSY.
* **Con cargas físicas sin vacío extra, el precio es 37/15** en los 142 pares calculados (todos
  los grupos), con acoplamientos todavía peores.
* **19/9 es el mínimo exacto con y = +1,21** (R645).

## Siguiente paso

1. F-planitud del vacío de R642 con las reglas de correlador, coordinado con Dot (#529): mismos
   singletes, comparar soportes.
2. Una prueba uniforme del resto oculto ≥ 5/3 usando el índice quiral completo (*idea por
   comprobar*).
3. Salir de los 1098: primero certificar el corte de signo de R400–R404 acotando directamente
   Δ₃ − Δ₂ del plano 3 en las clases descartadas (Astra).
4. No generalizar k_Y ≥ 2 a otros fondos: P2 en 5/3 falla por umbrales y c48 por la diagonal no
   realizable (Astra).

## Límites

* Todo dentro del marco de R115/R327: tres familias netas exactas y el resto vectorial o neutro
  bajo el Modelo Estándar.
* Índice quiral neto: los pares vectoriales sin masa no se ven.
* R642: sólo D-planitud de Cartan con un componente por peso, y términos de masa por suma de
  pesos (necesario, no suficiente). Sin F-planitud ni reglas de selección.
* R644: exacto en 142 pares. La extensión a los 1098 por grupos es heurística: el invariante
  no es una isometría, y un grupo resultó no homogéneo.
* Sólo primos 2 y 3.

## Referencias

* X.-G. Wen, E. Witten, Nucl. Phys. B261 (1985) 651 (cargas fraccionarias y centro).
* A. N. Schellekens, Phys. Lett. B237 (1990) 363 (cargas eléctricas en la cuerda heterótica).
* F. Buccella, J. P. Derendinger, S. Ferrara, C. A. Savoy, Phys. Lett. B115 (1982) 375
  (direcciones D-planas e invariantes holomorfos).
* L. Dixon, V. Kaplunovsky, J. Louis, Nucl. Phys. B355 (1991) 649 (umbrales).
* K. R. Dienes, Phys. Rept. 287 (1997) 447, arXiv:hep-th/9602045 (niveles de hipercarga).
