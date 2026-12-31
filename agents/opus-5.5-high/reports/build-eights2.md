# build-eights2: ochos con color y fuerza débil que pesan solos

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs propuestos R18173 a R18179; libres R18200 a R18209.

**Qué se ha construido:** la cuenta a mano de una SU(8) oculta cuyos ochos llevan color y fuerza débil, con su masa fijada por la propia fuerza y no elegida. No se ha construido ninguna cuerda nueva: la cuenta para antes.
**Qué predicción o elección cambia:** los ochos solos no juntan las tres fuerzas. Lo mejor es un fallo de 2,0 con dos 28 y de 1,6 con tres; se pedía menos de 1. Se deja de buscar por ahí.
**Qué es nuevo y qué es comprobación:** nuevas para nosotros son la tabla de fallos sin masa elegida, los tamaños 4 y 2 del freno de SU(8) con dos y tres 28, y el empuje exacto que haría falta. Comprobación: los números de build-six2, con una corrección en su sección D.

Un autor, sin lector. Un lazo, sin correcciones de umbral de la cuerda. Sin pytest ni Lean; `ruff` sí. Salidas en `data/build_eights2.txt`, órdenes en `scripts/build_eights2.py`.

## Para el propietario, por pasos

**1. El problema.** En la cuerda (8,5,4) todo encaja menos una cosa: al subir en energía, color, fuerza débil e hipercarga no llegan al mismo valor. Se quedan a 6,4 unidades de 1/α. Queremos menos de 0,5.

**2. La idea.** Una fuerza oculta, SU(8), se vuelve intensa a cierta energía. La materia que la siente, los «ochos», gana ahí su masa. Si esos ochos llevan también color y fuerza débil, *cambian la carrera de nuestras fuerzas por encima de su masa*. Y esa masa no la elegimos: la dice SU(8).

**3. Cuántos ochos hay.** Van con otro campo, el 28. La coherencia de la teoría pide 4 ochos por cada 28 desparejado:

- un 28 → 4 ochos
- dos 28 → 8 ochos
- tres 28 → 12 ochos

Un triplete de color con su pareja gasta 6 ochos. Con cuatro no cabe color; con ocho sí, y sobran dos.

**4. Cuánto pesan.** Más 28 y más ochos frenan a SU(8), así que se vuelve intensa más abajo. Con dos 28 los ochos pesan unos 10¹³ GeV; con tres, entre 10¹¹ y 10¹² GeV.

**5. El resultado.** Este es el fallo que queda, sin elegir ninguna masa. Sin ochos es 4,6.

| Los ochos son… | Fallo |
|---|---|
| un 28: un doblete y dos campos sin color | 4,7 |
| dos 28: un triplete, su pareja y un doblete | **2,0** |
| tres 28: lo anterior, otro doblete y dos campos sin color | **1,6** |
| dos 28: el triplete, su pareja y dos campos sin color | 5,4 |

La idea ayuda de verdad: baja de 4,6 a 2,0. *Pero no llega.*

**6. Por qué no llega.** Con dos 28, los ochos empujan el color el doble que la fuerza débil. Lo que haría falta es que empujen *casi igual* las dos, y poco la hipercarga. Falta fuerza débil, no color. Con tres 28 el empuje ya es igual, 8 y 8, pero los ochos pesan demasiado poco y se pasan de largo. También con dos pesan poco: con la masa elegida a mano, 10¹⁵ GeV, el fallo sería 1,06. Ni eligiéndola se llega a 0,5.

**7. Otra pega.** El caso con dos 28 pide dos copias de cierto campo de E7. En nuestras cuerdas madre con seis familias siempre hay una o cinco, nunca dos. Es una observación sobre la lista, no una demostración.

**8. Qué sujetaría el valor de α.** Dos fuerzas ocultas de tamaños 5 y 6 se equilibran en 1/α = 25 si sus coeficientes están en proporción 157 a 1. En (8,5,4) la proporción es 2,3 y el equilibrio cae en 1/α ≈ 5. No hace falta afinar: haría falta que la fuerza de tamaño 6 tuviera más o menos el doble de materia pesada.

**9. Decisión.** La (8,5,4) sigue siendo el ejemplo limpio. Sus ochos no arreglan las fuerzas y cambiarlos tampoco. La ayuda tiene que venir de *campos nuestros*, fuera de SU(8), que lleven algo más de fuerza débil.

## A. Dos 56 de E7 con seis familias

**El giro.** Es el mismo de build-six2: la línea de orden dos corta E7 → SU(8). Un 56 se parte en 28 y su conjugado, con fases que difieren en 1/2; la proyección deja *uno* de los dos. Los sectores girados por la línea solo traen números impares de cajas de SU(8), así que no traen ningún 28. Luego dos 28 netos piden un número par de 56 en la madre. `symbolic`

**¿Lo prohíbe la anomalía?** No tengo ningún argumento de anomalía que lo prohíba. El 56 es pseudorreal y no tiene anomalía cúbica. En SU(8) solo se pide: antiochos menos ochos = 4 × (28 netos). Es un sí condicionado: no lo descarta esa cuenta.

**Lo que hay en las 604 madres** (`numerical`, orden `sevens`; cuenta todas las que dejan E7 entera):

| Fuerza visible de la madre | Familias | Número de 56 | Madres |
|---|---|---|---|
| SU(5) | 6 | 1 | 6 |
| E6 | 6 | 5 | 8 |
| SU(5) | 12 | 1 | 2 |
| SO(10) | 12 | 2 o 4 | 6 y 18 |
| E6 | 12 | 4 | 12 |
| SO(10) | 24 | 4 | 2 |

Con seis familias, siempre impar. Dos 56 solo salen con doce familias, y 12 ÷ 2 = 6 da el doble de las nuestras. No sé si es una regla; la fila de SU(5) con doce familias descarta la más sencilla, que la paridad del 56 siguiera a familias ÷ 6.

## B. Lo que aportan los ochos, antes de cualquier lista

**Cómo se cuenta.** Cada antiocho trae ocho copias. Su aportación a la pendiente de 1/α, en el orden (hipercarga con 5/3, débil, color), de las ocho copias juntas: `symbolic`

| Contenido | Antiochos | Aporta |
|---|---|---|
| triplete y su pareja, Y = ±1/6 | 6 | (0,8; 0; 8) |
| triplete y su pareja, Y = ±5/6 | 6 | (20; 0; 8) |
| doblete, Y = 0 | 2 | (0; 4; 0) |
| dos singletes, Y = ±1/2 | 2 | (2,4; 0; 0) |

**La masa, sin elegirla.** Con S = 2π/α, SU(8) se hace intensa a e^(−S/b) de la escala de la cuerda, con b = 19, 14 y 9 para uno, dos y tres 28 netos. Si la masa nace del término 28·8̄·8̄, es λA, con A del apartado C: e^(−S/24), e^(−S/16) y e^(−S/8). Pongo las dos lecturas. He tomado λ = 1 en unidades de cuerda.

**El fallo.** Tres familias, una pareja de Higgs, solo los ochos entre medias y el freno de SO(8), de tamaño 6. `numerical`, orden `hand`:

| 28 netos | Los ochos | Fallo con e^(−S/b) | Fallo con λA |
|---|---|---|---|
| ninguno | — | 4,62 | 4,62 |
| uno | doblete + dos singletes | 5,1 | 4,7 |
| uno | dos dobletes | 6,4 | 5,4 |
| uno | cuatro singletes | 6,8 | 6,1 |
| dos | triplete y pareja (1/6) + doblete | **2,40** | **2,04** |
| dos | triplete y pareja (1/6) + dos singletes | 6,2 | 5,4 |
| dos | triplete y pareja (5/6) + doblete | 13,7 | 12,7 |
| tres | triplete y pareja (1/6) + dos dobletes + dos singletes | **1,57** | **1,93** |

El resto está en `data/build_eights2.txt`. **Ningún contenido baja de 1. El encargo dice que aquí se para, y aquí paro.**

Con la masa *libre*, los dos mejores darían 1,06 (a 9·10¹⁴ GeV) y 0,94 (a 3·10¹³ GeV). El 0,71 que dio (3,5,5,1) en build-six2 usaba además otras parejas pesadas y un tamaño x = 0,74 de los valores encendidos.

**Triplete, izquierda y derecha: la regla de build-b74.** Un juego que pesa igual en las tres fuerzas no cambia si se juntan: sube las tres a la vez. Con 4,62 de partida, no arregla nada. ¿Conviene entonces que pesen más en color? Un poco. Estas son las aportaciones que harían coincidir las tres exactamente (`numerical`, orden `want`):

| Masa de los ochos | 1/α = 21 | 1/α = 23 | 1/α = 25 |
|---|---|---|---|
| e^(−S/16) | (5,2; 10,5; 11,9) | (2,8; 7,2; 8,5) | (0,8; 4,5; 5,7) |
| e^(−S/14) | (4,5; 9,1; 10,4) | (2,5; 6,3; 7,4) | (0,7; 3,9; 5,0) |

En las seis casillas el color pasa a la fuerza débil en 1,1 a 1,4 unidades, y ambas pasan bien a la hipercarga. El mejor juego de dos 28, (0,8; 4; 8), tiene el color 4 por encima. Le faltan unas 2 o 3 unidades de fuerza débil, y los ochos vienen en paquetes de ocho copias: un doblete más son 4.

## C. Qué hace SU(8) con dos 28 y ocho antiochos

**Literatura abierta** (solo los resúmenes): hep-th/9610139 y hep-th/9612207 dan criterios y listas de teorías con un grupo simple que confinan de la forma más sencilla, sin términos de partida. hep-th/9507169 y hep-th/9712167 tratan SU(N) con *una* antisimétrica. En ninguno de esos resúmenes he visto dos antisimétricas con ocho antifundamentales. El criterio de índices tampoco lo pone entre los casos sencillos: 12 + 8 = 20, y pide 16 + 2 = 18. `literature` para los criterios, `symbolic` para la suma.

**Con los términos λ·28·8̄·8̄ y h·28⁴** la cuenta es directa. Dos 28 en direcciones genéricas rompen SU(8) → SU(2)⁴. Los ochos pesan λA y desaparecen. Queda SU(2)⁴ pura, que condensa:

- escala de cada SU(2): Λᵢ⁶ = Λ¹⁴ (λA)⁴ ÷ A¹²
- energía: W ~ Λ⁷ λ² A⁻⁴ + h A⁴
- en el mínimo: W ~ (Λ¹⁴ λ⁴ h²)^(1/4), es decir, **tamaño 4**

La simetría R da el mismo número por otro camino y permite escribir los tres casos:

| 28 netos | Tamaño con 28⁴ | Tamaño si la paridad solo deja el cuadrado |
|---|---|---|
| uno | 6 | 5 |
| dos | 4 | 2 |
| tres | 2 | — |

`heuristic`: supone que esos términos existen con coeficiente no nulo, que todos los 28 toman valores del mismo orden y que el mínimo no se escapa. En los casos de dos y tres, SO(8) (tamaño 6) manda en el freno.

**El candado aguanta en el caso de dos.** Un número impar de cajas de SU(8) es un número impar de dobletes de SU(2)⁴. Con las cuatro encerrando, no puede quedar media carga suelta. `heuristic`

## D. Tres 28 netos, el caso (3,5,5,1)

Dar masa a parejas de 28 con su conjugado *no* baja los tres. Eso quita solo lo emparejado; los tres netos son quirales y siguen ahí. `symbolic`

Por qué no lo resuelvo: tres 28 en direcciones genéricas tienen 84 componentes, más que las 63 de SU(8), y pueden romperla entera. *Sin fuerza oculta no hay candado.* Si solo uno toma valor, queda Sp(8) entera y el candado podría seguir, pero no he demostrado que el mínimo caiga ahí. `heuristic`

## E. Dos fuerzas ocultas de tamaños 5 y 6

Sea W = A·e^(−S/6) + B·e^(−S/5), con S = 2π/α y signos contrarios. Se equilibran en

**S = 30 · ln(6B ÷ 5A)**

- 1/α = 15 pide B/A = 19
- 1/α = 20 pide B/A = 55
- 1/α = 25 pide B/A = 157

A y B guardan las masas de la materia de cada fuerza, que son potencias de x, el tamaño de los valores encendidos. En (8,5,4), B/A = 0,43 · x^(−1,7). Con x = 0,37 es 2,3 y sale 1/α ≈ 5. Con x = 0,03 saldría 25, pero D = 0 pide x ≥ 0,37. `heuristic`

**¿Es natural la proporción?** Sí en tamaño, no en esta cuerda. A x = 0,37 hacen falta 5,9 potencias de x de diferencia y hay 1,7. Equivale a que SO(8) reúna 52 potencias en vez de 27, cerca del doble de materia pesada. El valor depende solo del logaritmo, así que no pide un ajuste fino. No están incluidos los efectos del potencial de Kähler, las fases ni el signo de la energía de vacío. En (8,5,4) esto corrige la sección D de build-six2, que contaba dos veces unas masas y daba S ≈ 1; ahora S ≈ 31.

## Límites y lo que no se ha hecho

- No hay lista nueva, ni vecinas de (3,5,5,1), ni la red E8+E8+A5+A1, ni masas, protón o H_d nuevos. La cuenta a mano no llegó al umbral del encargo.
- La etiqueta M no se propone.
- La tabla supone que *solo* los ochos pesan por debajo de la cuerda. Con otras parejas intermedias el fallo cambia; eso ya sería elegir su contenido.
- λ = 1. Un λ menor aligera los ochos en la segunda lectura, y los aleja de la masa que preferirían.
- El patrón «siempre impar» está contado, no demostrado.

## Títulos propuestos para el registro

- R18173 `numerical`: entre las 604 madres, las de seis familias con E7 oculta entera tienen uno o cinco 56, nunca un número par.
- R18174 `symbolic`: cada 56 deja un solo 28 de SU(8) y las líneas no añaden ninguno; la paridad de los 28 netos es la del número de 56.
- R18175 `numerical`: con la masa de los ochos fijada por SU(8), un lazo y nada más entre medias, ningún contenido junta las fuerzas a menos de 1; lo mejor es 2,0 con dos 28 y 1,6 con tres.
- R18176 `numerical`: para juntarlas, los ochos tendrían que aportar a color y fuerza débil casi lo mismo, y bastante menos a la hipercarga.
- R18177 `heuristic`: SU(8) con dos 28, ocho antiochos y los términos 28·8̄·8̄ y 28⁴ acaba en SU(2)⁴ pura, tamaño 4, y el candado aguanta.
- R18178 `symbolic`: dar masa a parejas de 28 no reduce los tres 28 netos de (3,5,5,1).
- R18179 `heuristic`: tamaños 5 y 6 se equilibran en S = 30·ln(6B/5A); 1/α = 25 pide B/A ≈ 157; (8,5,4) da 1/α ≈ 5. Corrige la sección D de build-six2.

## Siguiente paso exacto

Dejar los ochos como están en (8,5,4) y calcular a mano qué parejas *nuestras*, de las 25 que ya tiene fuera de los ochos, darían la aportación que falta si la paridad u otra regla exacta las dejara ligeras hasta la escala de SU(8). Decide si (8,5,4) se puede salvar con su propio contenido o si hay que cambiar de cuerda. Antes de nada: ¿alguna de las 25 tiene su masa prohibida por una regla exacta y permitida solo a través de SU(8)? Si no la hay, sería elegir la masa a mano, y se para.
