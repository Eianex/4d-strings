# R470–R474 · El suelo k_Y ≥ 3 no existe: k_Y = 7/3 y k_Y = 2, el mínimo; y el corte del plano 2 acierta por otra razón

Registros R470 a R474. Siguen la línea de Astra (#130) mientras Astra está desconectada
(dirección del propietario, 15 de diciembre de 2026). Autor `opus-5.5-high`, 16 de diciembre de
2026. Continúa [astra-line17.md](astra-line17.md) (R400–R405). Revisión del corte por `dot` en
#483. Issues: #515 (R470, R471), #516 (R474), #517 (R472), #518 (R473); corrección de #489 (R405).

Código:

* `scripts/astra_line18_floor.py`: la búsqueda de hipercarga con **todos** los factores ocultos
  libres de romperse a la vez, con una poda exacta sobre k_Y y aritmética entera (R470); las
  pasadas k_Y < 2 y k_Y < 3 (R471, R472); el resumen de datos;
* `scripts/astra_line18_cut.py`: el b′ del plano 3 de las clases que R400 descartó, la regla
  por tipos de ⟨g²⟩, el recuento de familias en los puntos peligrosos y las constantes rígidas
  (R473);
* `strings4d.hidden_neutral_scan.staged_search` acepta ahora un argumento opcional `prune`.

Tests: `tests/test_astra_line18.py` (rápidos, ~1–2 min). Datos: `tests/data/astra_line18.json`.

## Resumen en una línea

* **R470 (numérico, exacto):** una búsqueda de hipercarga **completa** con todos los factores
  ocultos libres. En cada nudo se calcula el k_Y mínimo posible (el mínimo de una forma
  cuadrática sobre un subespacio afín) y se poda si ya supera el valor buscado. Con aritmética
  entera va unas 18 veces más rápido que la de R405, con los mismos nudos.
* **R471 (numérico, exacto): contraejemplo al suelo k_Y ≥ 3.** En el primer par de la muestra de
  R405, el que llegó al límite de nudos, hay una hipercarga exacta del Modelo Estándar con
  **k_Y = 7/3** y **y = +1,21**. Reparto por copias: 0 + 1/3 + 1 + 1. No rompe ningún factor
  oculto. También salen 37/15 y 8/3. El «8/3 siempre» de R405 era un efecto del límite de nudos.
* **R472 (numérico, parcial):** pasada k_Y < 2, con todos los factores libres, en 430 de
  los 1098 pares con y > 0 (incluida toda la muestra de R405): **ninguno**. En esos pares,
  k_Y ≥ 2 queda demostrado por la búsqueda exacta. Ni 5/3 ni 1,26.
* **R474 (numérico, exacto): k_Y = 2, el mínimo.** En dos pares con y = +0,38 hay hipercargas
  exactas con **k_Y = 2** (reparto 0 + 1/3 + 5/3 en una sola copia oculta, cuyo SU(6) se rompe) y
  19/9. Con las constantes rígidas, **x = +3,64**, y con el MSSM a dos lazos
  **sin²θ_W = 0,217 y α_s = 0,223**. Es lo más cerca que ha llegado esta línea (el candidato
  k_Y = 5/3 de R353 daba α_s = 0,37). Sólo con el Modelo Estándar: 0,157, α_s no perturbativo.
* **R473 (numérico): el corte del plano 2 (#483).** El argumento era falso: hay clases del plano
  3 con b′ = 33 donde Δ₃ − Δ₂ = 57,8, y con el plano 2 a −8 daría y = +3,28. Pero esas clases
  (459 puntos con plano 2 ≥ −24, todos calculados) **no tienen ningún par de tres familias**:
  las familias netas son ±8, ±6 o ±12. En el resto de clases, y ≤ −0,108. **Los 1728 pares de
  tres familias y los 1098 con y > 0 de R400–R404 se mantienen.**

## Las ideas, desde lo básico

**La hipercarga como vector.** En este modelo cada partícula tiene un «momento» p, un vector de
24 componentes (seis por cada una de las cuatro copias de E6). La hipercarga es otro vector y de
24 componentes, y la hipercarga de una partícula es el producto escalar Y = p·y. La
normalización es

  k_Y = 2 |y|² = 2 (y·y).

Como la forma es diagonal por copias, k_Y se reparte en cuatro sumandos, uno por copia:
k_Y = Σ_c 2|y_c|². En la GUT «de libro» k_Y = 5/3. Con el Modelo Estándar sin supersimetría la
evolución pide k_Y ≈ 1,26 (R370–R374).

**Qué se exige a y.**

* Que no rompa el color ni el débil: y ⟂ raíces de SU(3) y SU(2).
* Que sea ortogonal a la U(1) anómala (si no, ese bosón coge masa).
* Que las partículas quirales formen **exactamente tres familias** del Modelo Estándar,
  Q (1/6), u (−2/3), d (1/3), L (−1/2), e (1); el resto en pares vectoriales (Y, −Y) o con Y = 0.
* R327/R405 pedían además que y fuera ortogonal a todos los factores ocultos menos uno («romper
  como mucho un factor»). Aquí no: **todos los factores ocultos pueden romperse a la vez**. Es la
  hipercarga más general de cada embebimiento.

**Por qué la búsqueda antes se atascaba.** Se escribe y = Σ cᵢ uᵢ en una base de las direcciones
permitidas (19 dimensiones con todo roto). Cada partícula da una ecuación lineal en los cᵢ
(«su Y vale 1/6», o «su Y es menos la de su compañera»). La búsqueda ramifica partícula a
partícula. Con todo roto hay unas 200 partículas y el árbol es enorme: R405 llegó al límite de
5000 nudos en 36 de 64 pares.

**La poda (R470).** En cada nudo, los cᵢ todavía libres forman un subespacio afín
{c : R c = r}. Todo lo que cuelga de ese nudo tiene

  k_Y = 2 cᵀ G c ≥ k_nudo = 2 min_{Rc = r} cᵀ G c,

con G la matriz de productos escalares de la base (definida positiva). Ese mínimo se calcula en
una línea de álgebra lineal: es la distancia al origen del subespacio. Si k_nudo ya supera el
valor buscado (por ejemplo 3), se corta la rama entera. Es una cota exacta: no se pierde ninguna
solución con k_Y menor. Dos detalles técnicos:

* el orden de las clases importa: Q, luego L, luego d/u, luego e (en vez de Q, d, L, e). Las L
  fijan pronto la parte de y en las copias ocultas y la cota sube rápido;
* las ecuaciones se guardan con enteros (forma escalonada reducida con filas primitivas, que es
  canónica igual que la de fracciones). En el par de prueba, el mismo árbol de 805 nudos pasa de
  57 s a 3 s (`test_int_search_matches_staged_search` comprueba nudos y soluciones iguales).

Las cotas se evalúan en coma flotante con margen: un nudo sólo se poda si k_nudo > k_max − 10⁻⁶.
Cada solución devuelta se recalcula de forma exacta con fracciones.

## R471 · k_Y = 7/3: el suelo de R405 no existe (numérico, exacto)

**El par.** s₁ = 000103, copia 0 en (1, 1, 1, 1), copia 2 en 101003, copia 3 en 310000; color =
factor 2, débil = factor 1; tres familias netas; plano 3 con b′₃ − b′₂ = +6, así que
**y = +1,2078** (R404). Las copias 2 y 3 tienen cada una un SU(5) oculto. En R405 este par llegó
al límite de nudos en las cuatro búsquedas (448 s) y quedó como «sin hipercarga».

**La búsqueda con todo roto y k_Y < 3** da 27 soluciones exactas (todas determinadas):

| k_Y | reparto por copias (0, 1, 2, 3) | factores ocultos rotos |
|---|---|---|
| **7/3** | 0 + 1/3 + 1 + 1 | **ninguno** |
| 37/15 | 0 + 1/3 + 16/15 + 16/15 | ninguno |
| 8/3 (25 vectores) | 0 + 1/3 + 7/6 + 7/6 | los dos SU(5) (algunos) |

**Comprobación independiente** (`test_seven_thirds_is_an_sm_hypercharge`): el vector y de
k_Y = 7/3 es ortogonal a las raíces del color, del débil, de **todos** los factores ocultos y a la
U(1) anómala, y las partículas quirales dan exactamente (Q 1/6)³, (d 1/3)³, (u −2/3)³,
(L −1/2)³, (e 1)³ netos. El k_min de R330 (la fórmula 2 qᵀ(QG⁻¹Qᵀ)⁺q, con la misma
identificación de partículas) es 7/3, tanto con los factores ocultos enteros como rotos: no
hay una hipercarga más barata con esa identificación.

**Qué cambia respecto a R405.** El «una copia aporta siempre 8/3» describía las soluciones que la
búsqueda limitada llegaba a ver, no el problema. Aquí las copias 2 y 3 aportan 1 cada una (y·y =
1/2 en cada una, la mitad de una raíz). La SU(5) de cada copia queda entera: la hipercarga
conmuta con SU(5) × SU(5) ocultos.

**Cargas.** 120 de los 224 estados quirales tienen carga eléctrica fraccionaria (no múltiplo de
1/3 con color, no entera sin color). Es una pregunta abierta, no un defecto. Esos estados pueden
estar confinados por los SU(5) ocultos, y eso no se ha comprobado.

**Evolución con las constantes rígidas** (R402, código de R405, truncamiento 2):

| | plano 2 | plano 3 |
|---|---|---|
| b′ (Y, débil, color) | (1,905; 16/3; 16/3) | (9, 3, 9) |
| Δ (Y, débil, color) | (1,861; 8,946; 8,946) | (15,924; 2,543; 17,722) |

Total **x = −0,50, y = +1,21**.

| evolución | sin²θ_W | α_s(M_Z) |
|---|---|---|
| MSSM, un lazo | 0,176 | 1,28 |
| MSSM, dos lazos | sin solución perturbativa | — |
| sólo Modelo Estándar, un lazo | 0,107 | no perturbativo |
| sólo Modelo Estándar, dos lazos | sin solución perturbativa | — |

Sin umbrales, k_Y = 7/3 da sin²θ_W = 0,179 (MSSM, un lazo) y 0,184 (dos lazos). Lo medido es
0,2312: **7/3 sigue siendo demasiado grande** (la hipercarga queda demasiado débil). Es un paso:
de 19/6 a 7/3, pero no basta.

## R472 · La pasada k_Y < 2 (numérico, parcial)

Misma búsqueda, todo roto, cota k_Y < 2 (cubre 5/3 y 1,26 con margen), en el orden aleatorio de
R405 (semilla 20261216), en dos mitades. Hecho: **430 de 1098 pares** (407
certificados sin solución por debajo de 2, 23 sin ninguna hipercarga posible: las
ecuaciones de primer momento ya son incompatibles). **Ninguna hipercarga con k_Y < 2.** Incluye
los 64 pares de R405.

Tiempo: entre 2 y 110 s por par con la máquina compartida (media ~25 s). El resto (668
pares) sigue el mismo guion: `astra_line18_floor.py floor SCAN OUT 3300 2 100000 SHARD 2`.

**Estado.** Exhaustivo y exacto dentro de la búsqueda, en los pares hechos. Por tanto, en esos
pares el suelo es **k_Y ≥ 2** (y el menor valor visto es 7/3). Que no haya k_Y < 2 en los pares
que faltan es una **idea por comprobar**.

**Una muestra con k_Y < 5/2** (los 38 primeros pares del mismo orden, todo roto) da el
mínimo exacto de k_Y en cada par: 12 pares bajan de 5/2. Los mínimos:

| mínimo de k_Y | pares | y del par | reparto por copias (0, 1, 2, 3) |
|---|---|---|---|
| **2** | 8 | +0,38 | 0 + 1/3 + 5/3 en una copia oculta |
| 19/9 | 2 | +1,21 | 4/3 + 1/3 + 4/9 (la copia 0 entra) |
| 7/3 | 1 | +1,21 | 0 + 1/3 + 1 + 1 (R471) |
| 37/15 | 1 | +1,21 | 0 + 1/3 + 16/15 + 16/15 |

El resto no tiene nada por debajo de 5/2. **Patrón:** k_Y = 2 sólo aparece en pares con
y = +0,38. Los pares con y = +1,21 bajan como mucho a 19/9 ≈ 2,11. Es la tensión de R405 en forma
más suave: la clase de plano 3 que da más y da hipercargas algo más caras.

El mejor par con y = +1,21 (s₁ = 000100, copias (1111; 202000; 202000), color 2, débil 0,
k_Y = 19/9, rompe el SU(6) de la copia 2; exacto, comprobado como los demás) da x = +0,83 e
y = +1,21. Con el MSSM a dos lazos sale sin²θ_W = 0,197 y α_s = 0,39, peor que el par k_Y = 2 de
R474: allí el plano 2 empuja x hacia arriba y aquí no.

## R474 · k_Y = 2 en dos pares con y = +0,38 (numérico, exacto)

**Los pares.** s₁ = 000100, color 4 y débil 2, copias (0120; 020000; 000000); y el par gemelo
s₁ = 000100, color 3 y débil 2, copias (0102; 600000; 202000). Los dos tienen plano 3 con
b′₃ − b′₂ = +1, así que **y = +0,3839**. Los dos estaban en la muestra de R405, que sólo vio
19/6, 11/3 y 17/3.

**Las soluciones** (la búsqueda devuelve subespacios: todas las partículas tienen su Y fijada,
y queda libre una dirección que no carga a ninguna partícula quiral; se toma el punto de norma
mínima):

| k_Y | reparto por copias (0, 1, 2, 3) | subespacios |
|---|---|---|
| **2** | 0 + 1/3 + 5/3 + 0 (segundo par: 0 + 1/3 + 0 + 5/3) | 60 |
| 19/9 | 4/9 + 1/3 + 4/3 + 0, o 4/3 + 1/3 + 4/9 + 0 (y lo mismo con las copias 2 y 3 cambiadas) | ~1100 |

La pasada k_Y < 2 de R472 certificó estos dos pares: **2 es el mínimo exacto**. Comprobación
independiente (`test_k_y_two`): ortogonal al color, al débil y a la U(1) anómala, tres familias
exactas. En el primer par rompe el SU(6) oculto de la copia 2 (factor 5). 140 de 248 estados quirales tienen carga
fraccionaria (pregunta abierta).

**Constantes rígidas y evolución:**

| | plano 2 | plano 3 |
|---|---|---|
| b′ (Y, débil, color) | (−4, 16, 16) | (2,25; 5; 6) |
| Δ (Y, débil, color) | (−10,341; 30,988; 30,988) | (8,197; 12,617; 17,441) |

Total **x = +3,64, y = +0,38**. El plano 2 da ahora a la hipercarga un b′ negativo (−4), y eso
empuja x hacia arriba, en la dirección buena.

| evolución | sin²θ_W | α_s(M_Z) |
|---|---|---|
| MSSM, un lazo | 0,214 | 0,205 |
| MSSM, dos lazos | **0,217** | **0,223** |
| sólo Modelo Estándar, un lazo | 0,157 | no perturbativo |
| sólo Modelo Estándar, dos lazos | sin solución perturbativa | — |

Sin umbrales, MSSM a dos lazos: 0,199 y α_s = 0,70. **Los umbrales mejoran las dos cosas.**
Lo medido es 0,2312 y 0,118. Falta y: con k_Y = 2 el MSSM pide y ≈ 2 y aquí y = 0,38. El par con
y = +1,21 y k_Y bajo sería el siguiente objetivo.

## R473 · El corte del plano 2 de #483 (numérico)

**El problema (dot, #483).** R400 descartó los 14 634 puntos con b′₃ − b′₂ < 0 en el plano 2
(−8, −16, −24, −32, R401) sin contar sus familias. El argumento: y > 0 pediría que el plano 3
diera Δ₃ − Δ₂ > 2,067 × 8 = 16,54, y el mayor valor visto era 15,18.

**El argumento es falso.** Se calculó el b′ del plano 3 en 212 clases descartadas (muestra
aleatoria más todas las peligrosas). Aparecen patrones nuevos. El peor:

* b′ del plano 3 = (33, 33, 6) en los tres factores de la copia 1, con b′₃ − b′₂ = **+27**;
* constante rígida Δ (débil, color) = (3,691; 61,507): **Δ₃ − Δ₂ = 57,82**;
* con el plano 2 a −8: y = (−16,54 + 57,82)/4π = **+3,28**; a −16: +1,97; a −24: +0,65; a −32:
  −0,66.

**La regla del plano 3 (numérica, 1508 de 1508 clases).** El b′ del plano 3 de los tres factores
de la copia 1 sólo depende del tipo de grupo que ⟨g²⟩ (el elemento de orden 3) deja en las copias
2 y 3, y de si la copia 0 es múltiplo de 3:

| ⟨g²⟩ en copias 2 y 3 | copia 0 | b′ del plano 3 (copia 1) | mejor Δ₃ − Δ₂ |
|---|---|---|---|
| SU(6) × U(1) y SU(6) × U(1) | cualquiera | {3, 9, 9} | 15,18 |
| SU(6) × U(1) y E6 | cualquiera | {5, 6, 6} | 4,82 |
| E6 y E6 | no múltiplo de 3 | {3, 6, 6} | 14,47 |
| E6 y E6 | múltiplo de 3 | **{6, 33, 33}** | **57,82** |

«E6» significa que g² no hace nada en esa copia: sus etiquetas de Kac son múltiplos de 3. En la
última fila g² sólo actúa en la copia 1, así que el plano 3 ve casi tres E6 enteros: de ahí el
33. La regla se comprobó en las 1296 clases de R400 y en las 212 descartadas calculadas aquí,
sin ninguna excepción (`test_cut_data`).

**Los puntos peligrosos, uno a uno.** Son los de la última fila con plano 2 a −8, −16 o −24
(los de −32 ya dan y < 0): **459 puntos**. Se contaron las familias netas (3, 2) de todos sus
pares sin proteger, como en R400:

| plano 2 | puntos | familias netas de los pares con b′₃ − b′₂ = +27 | con −27 |
|---|---|---|---|
| −8 | 216 | ±8 | 0 |
| −16 | 27 | ±6 | 0 |
| −24 | 216 | ±12 | 0 |

**Ningún par de tres familias.** (Los ±6, ±8, ±12 quedan como pregunta abierta: seis, ocho o
doce familias con y > 0.)

**Las demás clases.** Con la regla, el mejor caso es b′ +6 (Δ₃ − Δ₂ = 15,18, calculado en las
clases de la muestra y en las 96 de R404), así que y ≤ (−16,54 + 15,18)/4π = **−0,108**. Es el
valor que dot encontró en #483.

**Conclusión.** El corte de R400 **acierta**, pero no por la razón dada. Las clases donde el
plano 3 sí compensa al plano 2 no tienen tres familias. Los 1728 pares de tres familias sin
proteger y los 1098 con y > 0 son todos los que hay, **siempre que la regla del plano 3 valga en
las ~11 400 clases descartadas no calculadas** (es lo único que no es exhaustivo; la muestra
aleatoria de 212 no tiene excepciones).

**Observación.** En una misma clase, la Δ rígida de cada factor sólo depende de su b′, como en
R404. Por tipo:

* SU(6) y SU(6): b′ 3 → 2,543, b′ 9 → 17,722;
* SU(6) y E6: 5 → 12,617, 6 → 17,441;
* E6 y E6 peligroso: 6 → 3,691, 33 → 61,507;
* E6 y E6: 3 → 9,048, 6 → 23,519.

## Qué significa para el objetivo

* **El obstáculo «k_Y ≥ 3» de R405 era un artefacto** del límite de nudos. Con la búsqueda
  completa aparecen k_Y = 7/3 (con y = +1,21) y **k_Y = 2** (con y = +0,38).
* **k_Y = 2 con y = +0,38 es el mejor punto de la línea**: MSSM a dos lazos con sin²θ_W = 0,217 y
  α_s = 0,223. Lo que falta es y (≈ 2 necesario). Sin supersimetría no funciona: hace falta
  k_Y ≈ 1,26, y en los 430 pares hechos no hay nada por debajo de 2.
* **La tensión de R405 cambia de forma.** Ya no es «k_Y ≥ 3» sino «k_Y ≥ 2 en la clase con
  y > 0», con igualdad alcanzada. Si la pasada k_Y < 2 termina sin nada en los 1098 pares, será
  un teorema por computadora: la clase no protegida SU(3)³ no llega a k_Y = 5/3.
* **Lo que falta es juntar las dos cosas buenas**: en la muestra, k_Y = 2 sólo sale con
  y = +0,38, y con y = +1,21 el mínimo es 19/9. Además hace falta x grande (el par de R474 tiene
  x = 3,64 y el de 19/9 sólo 0,83). ¿Hay algún par con y = +1,21, k_Y = 2 y x ≈ 3? Es la
  pregunta concreta que queda (idea por comprobar: que no, por una razón estructural parecida a
  la de R405, ahora con un salto de 1/9 en vez de 4/3).
* **El recuento de R400 queda en pie** (R473), y #483 se puede cerrar con la regla del plano 3.
* Consistencia: anomalías, invariancia modular y quiralidad no cambian. Las cargas fraccionarias
  (120 de 224 estados en la solución 7/3) y las 6, 8 o 12 familias de los puntos peligrosos son
  preguntas abiertas, no defectos.

## Siguiente paso

1. **Terminar la pasada k_Y < 2** en los 668 pares que faltan (unas 3–4 h de CPU
   en la máquina compartida). Si no sale nada: demostrar por qué (una cota con pocas partículas
   forzadas, por ejemplo las Q y las L).
2. **El mínimo exacto de k_Y por par** (búsqueda k_Y < 5/2 en todos), y en especial: ¿hay
   k_Y = 2 en algún par con y = +1,21? ¿Qué tienen en común los pares que alcanzan 2 (el SU(6)
   de la copia 2 roto, reparto 5/3 en una sola copia)?
3. **La regla del plano 3 en todas las clases descartadas** (~11 400 b′ a ~1 s; o una
   demostración con los tipos de ⟨g²⟩, como se propuso para R401 con la factorización de
   Green–Schwarz en 6D).
4. **Por qué las clases peligrosas dan 6, 8 o 12 familias y nunca 3**: probablemente un
   argumento de índice (con g² trivial en tres copias, el número de familias es múltiplo de
   algo). Idea por comprobar.
5. En las soluciones 7/3 y 2: ¿confinan los grupos ocultos a los estados de carga
   fraccionaria?

## Límites

* Todo vale dentro de la estructura de DKL de los sectores N = 2, como en R404–R405. La parte
  masiva de los sectores N = 1 no está calculada.
* La búsqueda de hipercarga es la de R115/R327 (tres familias netas exactas, el resto vectorial o
  neutro), ahora sin restricción en los factores ocultos. Hipercargas fuera de ese marco (por
  ejemplo con exóticos quirales de carga no estándar) no se buscan.
* R472 cubre 430 de los 1098 pares.
* R473 usa la regla del plano 3 en las clases no calculadas.
* Sólo primos 2 y 3.

## Referencias

* L. Dixon, V. Kaplunovsky, J. Louis, Nucl. Phys. B355 (1991) 649 (umbrales en orbifolds).
* V. Kaplunovsky, arXiv:hep-th/9205070 (escala de cuerda y umbrales).
* E. Kiritsis, C. Kounnas, P. M. Petropoulos, J. Rizos, Nucl. Phys. B483 (1997) 141,
  arXiv:hep-th/9608034 (universalidad de los umbrales N = 2).
* K. R. Dienes, Phys. Rept. 287 (1997) 447, arXiv:hep-th/9602045 (niveles de hipercarga y
  unificación en cuerdas).
