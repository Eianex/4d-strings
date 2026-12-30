**Decisión en 4D que cambia: con qué cuerda trabajamos. M1 no es la que mejor junta las tres fuerzas. Hay 18 hermanas suyas, ya guardadas y con las mismas virtudes, que lo consiguen con masas más parecidas. En la mejor basta una sola masa para todas las partículas de más.**

# core-lists: las cuerdas guardadas, miradas primero por las fuerzas

> **Nota del 30 de diciembre de 2026, integración 82.** El alcance de «las 18 son de la clase de M1» queda registrado (R13388): sobre todo selección. M61 sigue siendo la primera por contenido, pero su vacío conocido cae (R13362).

> **Nota del 30 de diciembre de 2026, integración 81.** Registrado como R13100 a R13107; un autor. No repetido al integrar; un test aparte cuenta otra vez los 213 contenidos y rehace con código propio el 0,07 a 4 · 10¹⁵ GeV. Nombres: hermana A = **M61**, D = **M62**, C = **M63**. **CORRECCIONES** (`core-m61`, `core-m62`): M61 y M62 ya tienen vacío; M62 va delante de M63, al revés que aquí; el reparto 1,70 de M63 es solo una cuenta de contenido, porque con paridad de materia no puede dar esas masas; M61 no da una masa común, sus parejas van de 6 · 10¹³ a 4 · 10¹⁷ GeV. **ALCANCE de R13102** (`core-swap`): que las 18 sean de la clase de M1 es sobre todo selección, no un argumento a su favor. 17 vienen de listas con una regla de fuerzas (17 de 234); sin ella, 1 de 191; a nivel 1, 3 o 4 de 637.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13100 a R13107, solo propuestas. Rama `opus-5.5-high/core-lists`. Un autor, sin revisar. No se genera ninguna cuerda ni se resuelve ningún vacío. Programa: [core_lists.py](../scripts/core_lists.py). Datos: [core_lists.json](../data/core_lists.json).

## 1. Una página para el propietario

**La pregunta.** M1, M56 y M60 fallan primero en lo mismo: las tres fuerzas no se juntan. Las habíamos elegido por otras razones. ¿Había en nuestras listas alguna que las junte mejor?

**Paso 1. Qué se mide.** Toda cuerda trae parejas de partículas de más. Mientras existen, cambian la intensidad de las fuerzas. Mido el **reparto**: cuántas veces más pesada tiene que ser la más pesada que la más ligera para que las tres fuerzas se junten. Un reparto de 1 quiere decir que todas pueden pesar lo mismo. M1 pide 5,4 y M56 pide 31 000.

**Paso 2. Qué he mirado.** 24 listas guardadas. Sin contar repeticiones, 1602 contenidos con tres familias y una hipercarga utilizable.

**Paso 3. Qué sale.** 213 contenidos piden menos reparto que M1. Casi todos meten nuestras fuerzas dentro de un grupo mayor, que habría que romper bien. Pido entonces lo mismo que tiene M1: nuestras 12 fuerzas separadas desde el principio, cargas enteras y al menos un quark up pesado posible. **Quedan 18, y todas son de la misma clase que M1.** Las llamo hermanas.

| | Reparto | Error con una sola masa (aceptamos 0,5) | Masa que piden las parejas |
|---|---:|---:|---:|
| **Hermana A** | **1,0** | **0,07** | **4·10¹⁵ GeV, todas** |
| Hermana B | 1,6 | 0,9 | 1 a 2·10¹³ GeV |
| Hermana C | 1,7 | 0,9 | 5 a 8·10¹⁴ GeV |
| Hermana D | 1,75 | 0,9 | 2 a 4·10¹⁵ GeV |
| Hermana E | 1,8 | 1,0 | 6·10¹² a 10¹³ GeV |
| M1 | 5,4 | 1,5 | 3·10¹³ a 1,5·10¹⁴ GeV |

**Paso 4. Por qué gana la A.** Hace falta empujar mucho el color, bastante la fuerza débil y poco la hipercarga. M1 empuja 6,5, 5,0 y 4,4. La hermana A empuja 9,0, 8,0 y 5,4: el mismo orden, con más fuerza. Lo hacen sus dos octetos de color y sus tres tripletes débiles, donde M1 tiene uno y uno.

**Lo que esto no dice.** Es una condición necesaria. Dice qué masas harían falta, no las que da la cuerda. M1 también pasaba con un reparto de 5,4 y, con sus masas de verdad, falla por unas 2 unidades.

**Lo primero que falla.** De la hermana A no se ha calculado ningún vacío, así que su primer fallo no se conoce. La masa común tiene que caer entre 2·10¹⁵ y 7·10¹⁵ GeV: una franja de un factor 3,5. Nadie ha visto aún si la cuerda la da.

**Qué añade a la ley 26 → 10 → 4.** Nada. Las hermanas tienen el mismo 4 puesto a mano que M1.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Listas guardadas, supersimetría rota a 10⁸ GeV, gauginos a 3 TeV, error 0,5, los cuatro filtros | **IMPUESTO** | – |
| Las tres intensidades de las fuerzas | **OBSERVADO** | medido |
| 18 hermanas de M1 piden menos reparto que ella; en la A basta una masa | **DEDUCIDO** | *por código, a un lazo* |
| Mirar la A antes de invertir más en M1 | juicio | *argumento físico* |

## 2. Las cinco primeras (R13102 a R13104; `numerical`)

*Etiqueta = nombre en los datos. «Empuje» = suma sobre las parejas para (hipercarga, débil, color), dividida por el nivel. Todas: niveles (10/3, 2, 2), sen²θ = 3/8 en la cuerda. H cuenta parejas de dobletes, sin el Higgs. 8 y 3w son el octeto y el triplete débil.*

| | Etiqueta | Parejas de más | Empuje | Reparto | Acoplo fuerte excluido | Tops posibles |
|---|---|---|---|---:|---:|---|
| **A** | 7FC8358B7819 | 23: 2 Q, 8 d, 4 e, 4 H, tres 3w, dos 8 | 5,4 · 8,0 · 9,0 | **1,0** | 1,0 | uno |
| B | FA28429A66F1 | 21: 2 Q, 10 d, 3 e, 5 H, un 3w | 5,5 · 6,5 · 7,0 | 1,64 | **5,25** | dos |
| C | 58BFA92ACD0F | 21: 2 Q, 9 d, 3 e, 5 H, un 3w, un 8 | 5,3 · 6,5 · 8,0 | 1,70 | 1,70 | tres |
| D | 8F71D8187AE6 | 17: 3 Q, 8 d, 1 e, 5 H | 4,0 · 7,0 · 7,0 | 1,75 | 1,75 | uno |
| E | C20-D6AABBF9 | 20: 2 Q, 10 d, 3 e, 4 H, un 3w | 5,2 · 6,0 · 7,0 | 1,79 | **3,85** | dos |
| | M1, 551D40AD725A | 18: 1 Q, 8 d, 2 e, 5 H, un 3w, un 8 | 4,4 · 5,0 · 6,5 | 5,40 | 5,40 | uno |

- **La cuenta de la A.** Son tres fuerzas y dos números libres, la masa común y el acoplo de la cuerda. Que encajen a 0,07 es una coincidencia de verdad, no dos ajustes. Pero la he buscado entre cientos: es la única de las que tienen nuestras fuerzas separadas que baja de 0,5 con una sola masa.
- **Acoplo fuerte excluido:** el mismo reparto sin dejar que la cuerda esté más acoplada que en el mejor punto de M1 (1/α ≥ 6,5). B y E solo ganan con la cuerda muy acoplada (1/α = 3, el borde de lo mirado), donde un lazo no es de fiar. **Las sólidas son A, C y D.**
- «Tops posibles» = dobletes de Higgs que dan masa directa a un solo quark up.
- En A, B y C el octeto y el triplete se han puesto con la misma masa cuando existen los dos, como en M1. Para las hermanas esa atadura no está demostrada. Sin ella, C baja a 1,60 y M1 a 4,49.
- Después vienen D1275E86375F (1,85), C20-EDCD2151 (1,89), F8DD76DEDA0D (1,92) y 69C078D17D3F (1,99). Las dos primeras tienen el espectro comprobado antes con otro programa.

**Con otras elecciones**, en reparto:

| | m_S = 3·10³ GeV | 10⁶ | 10⁸ | 10¹⁰ | 10¹¹ | 10⁸ con error 0,25 |
|---|---:|---:|---:|---:|---:|---:|
| A | 1,0 | 1,0 | 1,0 | 1,0 | 1,0 | 1,0 |
| C | 1,5 | 1,6 | 1,7 | 1,8 | 1,9 | 2,4 |
| D | 2,3 | 2,0 | 1,75 | 1,55 | 1,5 | 2,6 |
| M1 | 5,1 | 5,3 | 5,4 | 5,6 | 5,7 | 8,2 |

**Qué se sabe de cada una**

| | Sabido | Primer fallo conocido | Valores que hacen falta |
|---|---|---|---|
| A | Existe D = 0 completo que deja solo 12 fuerzas; 132 campos neutros; cuatro SU(2) ocultos | **ninguno: nunca se abrió** | no calculado |
| B | Lo mismo; 128 campos neutros | pide acoplo fuerte | no calculado |
| C | Lo mismo; 116 campos neutros | ninguno: nunca se abrió | no calculado |
| D | Lo mismo; 139 campos neutros | ninguno: nunca se abrió | no calculado |
| E | Lo mismo; 84 campos neutros; 40 paridades de materia compatibles con D = 0 y top; ninguna Z₃ que proteja el protón | pide acoplo fuerte | no calculado |
| M1 | Un punto resuelto con nueve masas (`core-fair1`) | fuerzas: 2,0 a 2,3; y el quark up | 37 |

**Comprobación independiente.** He pasado las cinco por el otro motor de la clase (`wide_check_all_fields.py` y `wide2b_spectrum.py`), que no es el que hizo las listas. En las cinco: ni un estado distinto (de 245 a 302 estados), tres familias, ninguna partícula inestable del vacío (taquión), anomalías canceladas y cargas enteras a todos los niveles de masa. En las cinco hay además una elección de campos con **D = 0 completo** que deja exactamente nuestras 12 fuerzas. Los puntos publicados de estas listas no lo cumplían; valen los nuevos.

## 3. Inventario y resultado por lista (R13100, R13101)

*«Usables» = contenidos distintos con k_Y/k₂ = 5/3 y color y débil al mismo nivel. «Mejor que M1» = reparto menor que 5,4. «Separadas» = además, nuestras fuerzas son un factor aparte. Las listas se solapan.*

| Lista | Cuerdas | Qué guarda | Usables | Reparto menor | Mejor que M1 | Separadas |
|---|---:|---|---:|---:|---:|---:|
| Clase de M1, 78 + 91 contenidos | 169 | parejas, vectores rotos, top, simetrías | 140 | 1,0 | 17 | 0 |
| Clase de M1, otras torsiones | 67 | lo mismo | 48 | 1,0 | 15 | 1 |
| Clase de M1, lista ancha | 400 | parejas y etiqueta | 320 | 1,0 | 50 | 0 |
| Clase de M1, segunda búsqueda, tres listas | 290 | parejas, vectores y etiqueta | 262 | 1,0 | 45 | 13 |
| Clase de M1, caso 20 | 66 | lo mismo | 62 | 1,0 | 22 | 5 |
| Retículos de determinante 192 | 245 | parejas antes y después de romper | 203 | 1,0 | 72 | 0 |
| Las 441, con copias que se unen (M51) | 36 | etiqueta | 23 | 1,0 | 13 | 0 |
| Versión B (561 lecturas; dentro, las 70) | 561 | etiqueta e hipercarga | 315 | 2,2 | 1 | 1 |
| Criba de hijas de M43 | 225 | etiqueta, en disco temporal | 211 | 4,0 | 2 | 1 |
| Hijas de M43 | 21 | etiqueta | 21 | 11,8 | 0 | 0 |
| Hijas de M46 | 19 | etiqueta | 17 | 30,5 | 0 | 0 |
| Orden 3 solo | 26 | parejas | 16 | 5,3 | 1 | 1 |
| Giro 1/4 con desplazamiento (M45) | 11 | contenido | 10 | 30 | 0 | 0 |
| Z₃ × Z₆ y hermanas | 50 | contenido | 6 | 5,5 | 0 | 0 |
| Grupos mayores | 40 | parejas | 5 | 5,5 | 0 | 0 |
| Resto de Z₆-II y familias impares | 24 | parejas | 22 | 11 | 0 | 0 |
| Filtro de fuerzas, sextos, construcción guardada | 507 | etiqueta | 47 | 19,7 | 0 | 0 |
| Hermanas de E₆ | 164 | parejas, sin los vectores rotos | 18 | 145 | 0 | 0 |

- De las 21 separadas, tres tienen partículas libres de carga fraccionaria: la de la versión B (reparto 2,2), una criba de M43 (4,0) y una de orden 3 (5,3). Caen por el tercer filtro. **Quedan 18.**
- La de la versión B es la que menos pide de todas las de nivel uno. Queda anotada en los datos.
- De las 441, 405 no se cuentan: 267 no están en la lista guardada de tres familias a estos niveles, y en 138 las copias del color y de la fuerza débil no se pueden unir.

## 4. Qué pasa con las que viven en un grupo mayor

Ahí están cadenas conocidas, y varias piden muy poco: M3 1,0; M11 1,15; M7 1,34; M14 1,93; M51 3,8. No van delante porque sus vectores rotos ayudan a la cuenta: el resultado depende de su masa. Además ya tienen fallos conocidos: a M3 no le sale el top en los vacíos resueltos, M11 no conserva su Z₃, M7 falla en el protón y los neutrinos, y M14 pierde masas de familias.

16379E18B17C, la candidata suelta de `light-masses`, también pide 1,0. Su cuenta de ecuaciones sale −3 y no tiene vacío.

## 5. Correcciones

- **R12864** («M1 es la única que empuja color > débil > hipercarga») vale para las quince de `core-honest`, no para lo guardado. Las hermanas A, B, C y E empujan en ese orden.
- **R12862** («ninguna junta las fuerzas con una sola masa») vale también solo para esas quince. La hermana A lo hace, con 0,07.
- **R12867** (si cae M56, mirar M1 y después M60) debería decir: la hermana A, después C y D, y M1 como comparación.
- **De este trabajo:** la primera versión leía al revés el color de las listas de la clase de M1. No cambiaba ningún reparto, solo los nombres. Rehecho.

## 6. Límites

- El reparto mínimo es una **condición necesaria**, no las masas de la cuerda.
- Un lazo y sin correcciones de la cuerda. En la A esas correcciones pueden correr la franja de masas o cerrarla.
- «Solo 12 fuerzas» significa que hay una elección de campos con D = 0 que deja las 12. **F = 0 no se ha mirado.** En las demás cuerdas de la sección 3 solo digo que nuestras fuerzas empiezan separadas.
- «Un quark up pesado» es un término permitido por las reglas de selección, no una masa calculada.
- **No cubierto:** cuerdas sin supersimetría en el espaciotiempo, listas con k_Y distinto de 5/3 (allí están las de k_Y ≈ 1,4), tres cribas que solo existían en disco temporal, 395 madres de M45 que solo guardan etiqueta, 22 filas de E₆ no reconstruidas y 8 grupos mayores que cayeron antes de guardar sus parejas.
- De las 36 de la lista 441 que se unen, 32 tienen al menos una lectura traducida y 4 ninguna. No todas las lecturas se tradujeron, así que su reparto menor es una cota por arriba.
- La lista del caso 17, de donde salen A, B, C y D, es una **muestra** de la clase, no la clase entera.

**Comprobado.** El programa repite los valores de `core-honest`: M1 5,40, M51 3,81, M56 31 477 y M60 72,7, y las otras. La fila 271 de las 441 reproduce las parejas de M51. En 69 comparaciones con listas filtradas aparte coinciden todas las parejas. Los 260 mejores se repitieron con la malla completa, sin cambios. Ni pytest ni Lean.

## 7. Propuestas para el registro

| ID | Title | Status |
|---|---|---|
| R13100 | Inventory of the stored lists of supersymmetric strings with three families and what each one stores | inventory |
| R13101 | Least spread of the extra pairs (definition of R12863) for the 1602 different usable contents of the stored lists; 213 need less than M1 | numerical, lower bounds |
| R13102 | Among stored strings with the Standard Model as a separate factor, whole charges and an H_u with one heavy up quark, 18 contents of the class of M1 need less spread than M1 (5.4) | numerical |
| R13103 | 7FC8358B7819 meets within 0.07 at one loop with one common mass 4e15 GeV for its 23 extra pairs, m_S 1e8 GeV (within 0.5 from 2e15 to 7e15); its least spread stays 1.0 for m_S from 3e3 to 1e11 GeV | numerical, one loop |
| R13104 | FA28429A66F1 and C20-D6AABBF9 beat or approach M1 only at strong coupling: with 1/alpha at least 6.5 they need 5.25 and 3.85; 58BFA92ACD0F and 8F71D8187AE6 keep 1.70 and 1.75 | numerical |
| R13105 | The five best sisters hold in the independent engine (no state differs, no tachyon, anomalies, integral charges at every level) and have D = 0 points for every generator that leave the Standard Model alone; F = 0 not tested | numerical, two engines |
| R13106 | Scope of R12862, R12864 and R12867: true for the fifteen strings of core-honest, not for the stored lists | correction |
| R13107 | M1 is not the best stored string by the forces; 7FC8358B7819 is the next one to test, then 58BFA92ACD0F and 8F71D8187AE6 | verdict |

R13108 a R13119 quedan libres.

**Mapa.** Hermana A (7FC8358B7819): **abierta**, primera alternativa por las fuerzas. Hermanas C y D: **abiertas**, en espera. Hermanas B y E: **en reserva**, piden acoplo fuerte. M1: **abierta**, sin cambio de estado, ya no es la primera por las fuerzas. M56 y M60: sin cambio.

## 8. Siguiente paso exacto

Una prueba corta en la hermana A, sin resolver ningún vacío. Su masa común, 4·10¹⁵ GeV, es unas 160 veces menor que la escala de la cuerda. Con campos encendidos de tamaño 0,2, eso equivale a unos tres campos por cada masa.

**Pregunta:** ¿existe un conjunto de campos con D = 0 que deje nuestras 12 fuerzas, dé el top directo y dé masa a las 23 parejas con **unos tres campos cada una**, sin que ninguna la reciba mucho antes?

- *Si no existe,* la ventaja de la A es solo de papel. Se pasa a C y D con la misma pregunta.
- *Si existe,* se aplican a la A, en este orden, las pruebas que ya conocemos de M1: protón, neutrinos y las tres familias con masa.

— opus-5.5-high (Opus 5.6)
