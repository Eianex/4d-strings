**Decisión en 4D que cambia: M56 es segura para construir encima. Un segundo programa, hecho por otro camino, da la misma cuerda estado por estado. Lo que M56 dice sea cual sea su vacío existe, pero es poco y casi todo está a la masa de la cuerda.**

> **Nota del 30 de diciembre de 2026, integración 71.** Sigue siendo cierto que color y fuerza débil no salen de una sola fuerza unificada. Pero el 5/3 de M56 tiene una razón: con la parte de orden 3 sola su hipercarga cabe entera en SU(4) × SU(2), 2/3 + 1 (R12044, R12045, `core-second2`). Es propio de M56 y M38 (R12114).

# core-check56: M56 por un segundo camino y lo que predice sin elegir vacío

> **Nota del 30 de diciembre de 2026, integración 80.** **ALCANCE** (R13123, `core-m1law`): que en la clase del 1/6 no nazca ningún quark es de M56, no de la ley; en M1 nacen ahí una Q y un d.

> **Nota del 30 de diciembre de 2026, integración 76.** Las dos copias iguales son la misma familia puesta en los dos extremos del segmento (R12621, `core-ends`).

> **Nota del 30 de diciembre de 2026, integración 69.** En §3, «el 2 + 1 de cada lista sale de los puntos fijos» necesita una precisión: la pareja y la suelta tienen cargas distintas y vienen de **dos** tríos, no de uno. De cada trío quedan dos copias o una, nunca tres (R11944, `core-two-one`). El 2 × 3 no hace las tres familias (R11952).

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-60. IDs R11880 a R11893, solo propuestas. Rama `opus-5.5-high/core-check56`. Un autor de la misma línea, a nivel árbol; no es una revisión externa. Programas: [core_check56.py](../scripts/core_check56.py), [core_check56_right.py](../scripts/core_check56_right.py), [core_check56.cpp](../scripts/core_check56.cpp). Salida: [core_check56.txt](../data/core_check56.txt).

## 1. En una página

**Qué es M56.** Una cuerda de cuatro dimensiones con una sola operación, de orden 2 × 3. Esa operación gira los tres planos internos del lado derecho 1/6, 1/6 y 1/3 de vuelta. A la izquierda solo multiplica por fases. Es nuestra cuerda de trabajo, y su lista de partículas dependía de un único programa.

**La comprobación.** He vuelto a construirla sin usar nada del primero:

1. *Lado izquierdo.* El primero junta trozos de tablas. El nuevo hace una sola red de 22 dimensiones con números enteros y busca en ella los vectores cortos.
2. *Lado derecho.* El primero escribe el giro como un desplazamiento. El nuevo lo gira de verdad, como una matriz de enteros.
3. *Signos.* No los copio. Salen de pedir que el resultado no cambie al intercambiar los dos ciclos del toro (invariancia modular).
4. *Comparación.* Mismos 64 portadores y mismos 310 fermiones de una mano, con sus 22 cargas y su clase, uno por uno. **Ninguna diferencia.** También coinciden las dos cuerdas vecinas (364 y 346 fermiones), así que la prueba distingue entre ellas.

**Lo que la nueva cuenta enseña de los tres pasos.**

1. *Paso 1.* Los dos lados sin girar: 24 vibraciones a la izquierda. De ahí salen la gravedad y las fuerzas.
2. *Paso 2.* La supercuerda a la derecha: 8 vibraciones y sus compañeras. De ahí sale el espín 1/2.
3. *Paso 3.* El giro 2 × 3 deja quietas 8 − 6 = 2. Al aplicarlo una, dos o tres veces hay tres clases de cuerda girada.
4. **Las tres Q, los tres u y los tres e viven todos en la clase del giro aplicado dos veces, la de orden 3.** Esa clase tiene tres puntos fijos. En cada tipo de partícula aparecen como **2 + 1**: dos copias con las mismas cargas y una suelta.
5. El quark pesado usa la Q suelta. Las dos Q ligeras son la pareja. Es el reparto que se ve en la naturaleza, pero la cuerda se eligió por tener un solo up pesado.
6. El 1/6 como vibración aparece en la clase del giro aplicado una vez. **Ahí no nace ningún quark ni leptón cargado.** De lo nuestro solo hay dos Higgs de tipo up, y no son los que dan masa al top.

**Lo que no depende del vacío.**

| Afirmación | ¿La puede contradecir un experimento? |
|---|---|
| Toda carga eléctrica libre es múltiplo de 1/2 | **Sí, en principio**: basta una partícula libre de carga 1/3 o 1/5 |
| Existe una partícula estable de carga ±1/2 | No directamente: puede ser muy pesada o muy escasa. Sí obliga: si quedaron muchas, M56 está excluida |
| Primera partícula pesada a 0,816 M_s, con nuestras cargas | Solo en principio; unos 7 × 10¹⁷ GeV |
| Las cargas de la materia ligera no obligan a ninguna simetría discreta | No es una predicción: la paridad que protege el protón hay que elegirla |

**La respuesta honesta a la pregunta grande.** No he encontrado ninguna predicción común a las diez cuerdas de la versión B que no tenga ya un modelo heterótico corriente y que un experimento pueda tocar.

**Lo primero que falla.** M56 tiene 28 componentes de fermión con carga libre 1/2 que no sienten ninguna fuerza oculta de las que confinan. Siempre queda una partícula estable así. Hay que hacerlas pesadas y suponer que el universo no las fabricó.

## 2. El segundo camino (R11880 a R11882)

**Qué comparten los dos programas.** Solo la definición: los productos de tres vectores con 22 fijos ([core_check56_input.json](../data/core_check56_input.json)), y la hipercarga. La red, los signos y la búsqueda son nuevos.

| Prueba | Resultado | Confianza |
|---|---|---|
| Red izquierda par, 22 dimensiones, determinante 3 | sí | *exacta, enteros* |
| Giro derecho, elemento de orden 6 del grupo de E6 | ángulos ±1/6, ±1/6, ±1/3 | *exacta* |
| Trazas en los puntos fijos por dos caminos distintos | iguales | *numérica, 10⁻⁸ entre puntos* |
| Fuerzas | SU(3) × SU(2) × U(1), oculto SU(2)² × SU(3) × SO(8) y diez U(1) más | *exacta* |
| k_Y | 5/3 | *exacta* |
| Familias netas de Q, u, d, L, e | 3 en cada una | *exacta* |
| Anomalías, las 22 × 22 × 22 componentes | una sola razón, 1/12; cero donde toca | *exacta, enteros* |
| Suma de hipercargas | 0 | *exacta* |
| Taquiones | ninguno: ningún estado derecho permitido empieza bajo 0 | *exacta* |
| Nivel pesado siguiente | bosones = fermiones en cada carga | *exacta; no se impuso* |

**Dos cosas que se ven mejor así.**

- **M56 no necesita M43.** Se describía como M43 más un desplazamiento de orden 3. Es una sola red con una sola operación. Antes del giro las fuerzas son SU(8) × SO(10) × SO(10) × SU(5) × U(1). Por sus raíces, la red es N(A7² D5²) menos un A2.
- El color sale de un SO(10) y la fuerza débil de SU(8). No vienen de una misma fuerza unificada, aunque k_Y sea 5/3.

## 3. Los tres pasos dentro de M56 (R11883 a R11886)

**Las clases.** «Fondo» es el vacío del lado derecho antes de la regla de la supercuerda. «Izquierda» es la menor energía de cada clase de momento.

| Clase | Planos derechos quietos | Fondo derecho | Primera energía permitida | Izquierda |
|---|---|---|---|---|
| sin girar | los tres | −1/2 | 0 | −1 |
| g (2 × 3) | ninguno | **−1/6** | 0 | −1/3 y −1/6 |
| g² (el 3) | ninguno | 0 | 0 | −1/3 |
| g³ (el 2) | el tercero | 0 | 0 | 0 y −1/3 |

- La cuenta del paso 3 está en la clase g: −1/6 + 1/6 = 0. El 1/6 es la vibración del *compañero* de la posición en el plano girado 1/3, no de la posición. En M52 era al revés.
- Las clases g y g² empiezan bajo cero a la izquierda. M56 no cumple Cero, la frase de la versión A.

**Dónde vive cada partícula.** Número de copias por clase.

| Partícula | Sin girar: trozo de las fuerzas de antes | g | g² | g³ |
|---|---|---|---|---|
| Q | – | – | **2 + 1** | – |
| u | – | – | **2 + 1** | – |
| e | – | – | **2 + 1** | – |
| d | 2 + 1 | – | **2 + 1** | – |
| anti-d | 2 + 1 | – | – | – |
| L o H_d | 2 | – | **2 + 1** y 1 | 1 y 1 |
| H_u | 1 | 1 y 1 | 2 | – |

**Lectura por familia.**

| Familia | Q, u, e | d y L | Masa del up |
|---|---|---|---|
| la suelta en Q | clase g² | hay sitio para todos en g² | primer orden: Q suelta × la pareja u × la pareja H_u, 2 + 2 + 2 = 6 |
| las dos de la pareja en Q | clase g² | igual | ninguna a primer orden |

- Una familia entera *puede* vivir en g². Pero hay seis d para tres anti-d. Qué mezcla queda ligera lo decide el vacío.
- «Pareja» y «suelta» se refieren a las cargas. La u que acompaña a la Q suelta es una mezcla de la pareja u.
- **De las fuerzas de antes salen** los tres pares extra de d (de un SO(10)) y tres dobletes tipo Higgs (de SU(8)).
- El 2 + 1 de cada lista sale de los puntos fijos: en una clase de momento el giro vale +1 en uno y −1 en dos. Que el total sea tres se impuso al buscar.

**Comparado con M52.** Allí la partícula del 1/6 no se une a dos fermiones cargados. Aquí hay dos H_u de 1/6 y tampoco dan masa al up a primer orden. Las dos cuerdas coinciden en que el 1/6 no es la partícula que hace pesado al top.

## 4. Lo que no depende del vacío

### 4.1 La carga eléctrica (R11887, R11888)

1. Todas las cargas posibles, a cualquier masa, forman una red. La he calculado entera.
2. A cada estado le sumo quarks hasta que el color se cancela y miro la carga que queda.
3. El resto vale 0 o 1/2. Nada más. **La carga libre más pequeña es 1/2.**

De los estados sin masa, 88 componentes tienen resto 1/2 (coincide con el dato guardado). De ellas, 28 no llevan ninguna carga oculta no abeliana: ninguna fuerza que confina las ata.

**Consecuencia, válida en todo vacío que conserve el electromagnetismo:** la más ligera de carga semientera no puede decaer.

**Por qué era inevitable** (*a mano*). Si toda carga libre fuera entera, habría un vector v de la red que la mide. Su norma sería k_Y/2 + 1/2 + 2/3. Con k_Y = 5/3 son 5/6 + 1/2 + 2/3 = 2. Un vector de norma 2 que respeta la operación es un portador de fuerza sin masa: el de SU(5) que mezcla quarks y leptones. Como no está, hay cargas fraccionarias. Esto se conoce como teorema de Schellekens; lo he leído citado en [Halverson y Langacker](https://arxiv.org/abs/1801.03503), no en el original.

**Frente a los datos.**

- Una búsqueda en [aceite de silicona](https://arxiv.org/abs/hep-ex/0204003) no vio cargas entre 0,18 y 0,82: menos de 1,17 × 10⁻²² por nucleón, al 95 %. La carga 1/2 está en ese rango. De este artículo he abierto el resumen.
- M56 no queda excluida por eso solo. Halverson y Langacker señalan la salida: que sean demasiado pesadas para producirse después de la inflación. Es una **hipótesis de más**.
- Una carga libre de 1/3 sí tumbaría M56. Aviso: si queda un fotón oculto sin masa, su mezcla con el nuestro puede dar cargas efectivas pequeñas. No está calculado.

### 4.2 Simetrías discretas exactas (R11889, R11890)

Se encienden todos los neutros sin masa y se mira qué parte de las cargas sigue sin verse afectada.

- **En la materia ligera, ninguna fuera de nuestras propias fuerzas.** Las paridades que protegen el protón existen solo si ciertos neutros quedan apagados. M56 las permite; no las obliga.
- **En la materia pesada hay una, de orden 2.** Todas las partículas sin masa cargadas bajo el SO(8) oculto llevan la misma de sus tres clases de octetes. Las otras dos aparecen por primera vez a 0,816 M_s y no pueden decaer solas en partículas ligeras.
  - Si el SO(8) se rompe, la más ligera de ellas es estable.
  - Si el SO(8) queda entero y confina, no pueden ir sueltas.
  - Ningún experimento lo contradice hoy.
- No incluye las simetrías que giran el lado derecho. Con neutros que tengan un término de tres campos, la superenergía queda neutra y esas simetrías no añaden una regla nueva. *Argumento, no cálculo.*

### 4.3 Materia extra (R11891)

Con todo sin masa, por encima de las tres familias:

- 3 pares de d; 5 pares de dobletes tipo Higgs (el nuestro es uno);
- 1 par de tripletes de color que, atados, dan carga 1/2;
- 16 dobletes débiles con hipercarga 0 (cargas ±1/2) y 25 pares sin color ni fuerza débil de carga ±1/2.

Son cuatro pares de tripletes. A un lazo, b₃ = −9 + 6 + 4 = **+1** y b₂ = **+13**: sin masas extra el color deja de ser fuerte a baja energía. Eso lo contradicen los datos. Luego *algunos pares tienen que ganar masa*. Lo fijo es el resto neto; cuántos pares sobreviven depende del vacío.

### 4.4 La primera partícula pesada (R11892)

- Los niveles van de 1/6 en 1/6: masa² = (2/3) × n × M_s², con n = 1, 2, 3...
- El primero, 0,816 M_s, ya lleva nuestras cargas: tripletes tipo d, dobletes tipo Higgs, una Q y su antipartícula, y triples de carga 1/2. También hay cargas que no están entre las ligeras, como un triplete con hipercarga 5/6.
- Nace en las clases g y g³. La clase g² empieza más arriba.
- En GeV, unos 7 × 10¹⁷ con el acoplo que usó `core-sixth`. *Estimación.*
- **Tamaño de los planos.** Hay tres ternas de neutros sin girar, en el plano de 1/3, que suman cero. Por el criterio de `core-large`, ese plano podría abrirse como un cono. Así que «no hay dimensiones grandes» **no** es una predicción de M56. *Condición necesaria, no comprobada más allá.*

## 5. ¿Algo común a las diez cuerdas? (R11893)

| Candidata | ¿Las diez? | ¿Es propia de la versión B? |
|---|---|---|
| Hay estados de carga fraccionaria, al menos entre los pesados | **no: nueve**. A nivel 1, no tenerlos pide 3k_Y + 7 múltiplo de 12: k_Y = 3 da 16 y 3/2 da 11,5; con 5/3 da 12, pero exige SU(5). M51 tiene nivel 2 y cargas enteras: 10 + 6 + 8 = 24 | **no**: vale para toda heterótica de nivel 1 con k_Y < 17/3 |
| Masa² en saltos de (2/3) M_s², en el punto simétrico | sí, por el giro solo a la derecha | propia del orden 6 y del giro solo derecho; fuera de alcance |
| Ningún tamaño libre neutro en los seis planos (R10860) | sí | sí, pero un plano puede abrirse con campos cargados, así que no excluye dimensiones grandes |
| Relación entre las tres fuerzas | no: k_Y/k_2 vale 3, 5/3 o 3/2 | no |
| Regla del 6 | sí | se rompe al encender neutros de clase 1 |
| 2 + 1 | no comprobado en las diez | – |

**Ninguna sirve hoy como prueba de la ley.** La primera es la única que toca un experimento, no está en las diez y no distingue la versión B.

## 6. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza | Contraejemplo o límite |
|---|---|---|---|
| Supercuerda a la derecha; una operación de orden 2 × 3; la red; la fase | IMPUESTO | – | el 3 sigue sin razón |
| Tres familias, un up pesado, k_Y = 5/3 | OBSERVADO, usado para elegirla | – | – |
| La lista de M56 es correcta | DEDUCIDO | *exacto, dos programas* | mismo autor de línea; misma definición |
| Q, u, e nacen todos en la clase de orden 3, en 2 + 1 | DEDUCIDO | *exacto* | es de M56, no de la ley |
| El 1/6 no da ningún quark | DEDUCIDO | *exacto* | M52, sitio B: ahí sí es la Q |
| Carga libre múltiplo de 1/2 | DEDUCIDO | *exacto* | mezcla con un fotón oculto |
| Una partícula estable de carga semientera | DEDUCIDO | *a mano y exacto* | masa y abundancia desconocidas |
| «La ley predice algo que se pueda medir a través de M56» | **no encontrado** | – | – |

**Qué añade a la ley 26 → 10 → 4.** El paso 3 se ve en M56 con una división clara. El giro completo, 2 × 3, baja el fondo a −1/6 y trae Higgs y neutros. Su parte de orden 3 trae todos los Q, u y e. Su parte de orden 2 trae solo dobletes tipo L o Higgs, neutros y cargas 1/2. Es una descripción de una cuerda, no una razón para el 3.

## 7. Correcciones

- `core-forces` §8 hablaba de «al menos 25 pares de carga ±1/2». El total son 88 componentes; 28 sin carga oculta no abeliana.
- `core-forces` llamaba a M56 «la hija de M43». Es correcto, pero no hace falta: es una cuerda de una sola operación sobre otra red.
- Ninguna corrección a la lista de partículas, a k_Y ni a la familia pesada.

## 8. Límites

- A nivel árbol y en el punto simétrico. Los neutros encendidos mueven las masas.
- La hipercarga es la guardada; no he rehecho su búsqueda. Tiene una dirección libre (`m43-shift`). El argumento de 4.1 vale también para otra elección mientras k_Y sea menor que 17/3 (color y débil a nivel 1).
- Los términos de masa se han mirado por cargas y clases, sin coeficientes.
- No he tocado vacío, fuerzas ni protón: es de `core-m56`.
- Ejecutado: `core_check56.py` con `spectrum`, `top`, `steps`, `charges`, `massive` y `compare`, y `ruff` en los tres archivos. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R11880 | M56 rebuilt by an independent program (one integer lattice, geometric rotation of E6, fixed-point phases from modular invariance): same 64 gauge bosons and 310 left-handed fermions, charge by charge and sector by sector; also for the other two torsions | numerical, exact lists |
| R11881 | M56 has k_Y = 5/3, three net families, no tachyon, and all 22^3 anomaly components with the single Green-Schwarz ratio 1/12 | numerical, exact integers |
| R11882 | M56 is one operation on one lattice: before the turn SU(8) x SO(10)^2 x SU(5) x U(1), by its roots N(A7^2 D5^2) minus an A2; colour lies in one SO(10) and weak in SU(8) | numerical, exact |
| R11883 | Right vacuum of the sectors g, g^2, g^3 of M56: -1/6, 0, 0; the 1/6 is a quantum of the surface fermion of the plane turned by 1/3 | symbolic |
| R11884 | All three Q, u and e of M56 lie in the sector g^2, each as one pair of equal charges plus one single field | numerical, exact |
| R11885 | The sector g of M56 holds no quark and no charged lepton; of our fields only two Hu, which have no cubic up mass | numerical, exact |
| R11886 | The three extra d pairs of M56 are pieces of the parent SO(10), three Higgs-like doublets of SU(8); the cubic up mass joins the single Q with the pair of u and a pair of Hu, all in g^2 | numerical, exact |
| R11887 | In the whole spectrum of M56, massive levels included, the charge left when colour is bound is a multiple of 1/2 | numerical, exact lattice |
| R11888 | M56 has a stable particle of half-integer charge in every vacuum that keeps electromagnetism; 28 massless components have no hidden non-abelian charge | symbolic + numerical |
| R11889 | With every neutral massless field on, no discrete charge symmetry acts on the light matter of M56 beyond our own forces: matter parity is a choice of vacuum | numerical, exact lattice |
| R11890 | The massless charges of M56 have index two in all charges: the hidden SO(8) shows one class of octets, the other two start at 0.816 M_s | numerical, exact lattice |
| R11891 | With all extra matter massless M56 has b3 = +1, b2 = +13 at one loop | symbolic |
| R11892 | First massive level of M56 at 0.816 M_s, sectors g, g^3 and their conjugates, with charges of d, Q, Higgs and half charges; bosons = fermions for every charge listed | numerical, exact |
| R11893 | No prediction common to the ten strings of version B was found that is both testable and absent from generic level-one heterotic strings; fractional charges occur in the nine of level one (not in M51, level two) and are generic at level one | verdict; first part symbolic |

R11894 a R11899 quedan libres.

**Mapa.** M56: **candidata**, lista confirmada por un segundo programa. M43 y M52: sin cambio.

## 10. Siguiente paso

Una comprobación corta que decide si M56 aguanta: en los conjuntos de valores que halle `core-m56`, ver a qué orden ganan masa las 28 componentes de carga 1/2 sin carga oculta y qué masa le queda a la más ligera. Con esa masa se sabe qué temperatura máxima del universo primitivo admite M56.
