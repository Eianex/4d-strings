**Qué se ha construido:** la regla que dice cuándo una cuerda conserva su constante después de resolver F = 0, y un filtro que la aplica con *todos* los productos permitidos hasta 8 o 12 campos. Ninguna cuerda mirada la conserva al añadir los productos siguientes.
**Qué predicción o elección cambia:** el freno del dilatón con una sola fuerza oculta necesita una constante, y *todavía no tenemos ninguna cuerda que la dé*. La escala de las supercompañeras sigue siendo elegida. La mejor candidata es la clase 53-4, sin decidir.
**Qué es nuevo y qué es comprobación:** nuevos en este repositorio, contar en invariantes del grupo oculto encendidos, la necesidad de *dos* productos de peso distinto y las falsas constantes que salen de cortar F demasiado pronto. Conocido: que con una simetría R exacta W = 0 cuando F = 0, y que la constante nace del producto que la rompe (Kappl y otros, [0812.2120](https://arxiv.org/abs/0812.2120), leído entero).
**Elegido y calculado:** elegidos, las cuerdas (ya guardadas), un mínimo de 0,05 para las dos uniones, un tope de 0,8 y los coeficientes, sorteados entre 0,7 y 1,4. Calculados, qué campos se encienden, el orden en que se rompe la simetría y su tamaño. *No* calculados, los coeficientes verdaderos.

# build-const: ¿qué cuerda tiene una constante cuando F = 0?

> **Ampliado ([build-longweak](build-longweak.md), 31 de diciembre de 2026).** La regla «un solo producto especial deja la constante en cero» (R17652) tiene ahora su razón: queda siempre una dirección libre (R17960). Con dos productos de peso distinto la constante es A xⁿ (1 − n₁/n₂) (R17961).

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17651 a R17658 y R17673 a R17677, solo propuestas. Un autor, un programa, sin lector. Programa: [build_const.py](../scripts/build_const.py). Salida: [build_const.txt](../data/build_const.txt). Usa `build_quiet.py` y `build_sixthree.py` de la rama `build-planefam` (@ 20d182e5; para M69, @ 82813a8f). Sigue a [build-brake](build-brake.md) y [build-lift](build-lift.md).

## 1. Una página para el propietario

**Paso 1. Para qué queremos una constante.** El dilatón es el campo que fija lo fuertes que son nuestras fuerzas. Una fuerza oculta lo empuja y un número pequeño, W₀, lo para. Para un gravitino de 10⁶ a 10⁸ GeV, W₀ debe estar entre 10⁻¹⁰ y 10⁻⁸ en unidades de Planck.

**Paso 2. De dónde saldría.** W₀ es la suma de productos de campos encendidos. Si cada campo vale 0,3, un producto de 18 campos ya vale 4 × 10⁻¹⁰. No hace falta poner a mano un número pequeño: basta con que el primer producto útil sea largo.

**Paso 3. Por qué casi siempre sale cero.** Los campos no pueden valer cualquier cosa. En el vacío, W no debe cambiar cuando se mueve cualquiera de ellos: es la condición F = 0. Supongamos que todos los productos crecen a la vez, con el mismo peso, al estirar los campos. Entonces W crecería al estirar. Como no puede cambiar, *tiene que valer cero*.

**Paso 4. Un producto distinto no basta.** Con uno solo, el vacío lo apaga también. Hacen falta dos, y el tamaño de la constante lo marca el *segundo*. Un ejemplo que se hace a mano:

- W = X · (a − b) + a⁶ + c · b⁹
- F = 0 pide a = b, y después a³ = −2/(3c)
- Queda W = a⁶/3. Si quitamos b⁹, queda a = 0 y W = 0

**Paso 5. Las parejas ocultas.** Un campo con flecha en la fuerza oculta solo cuenta dentro de un paquete sin flecha total. Si una ecuación pide que dos flechas sean paralelas, el paquete que las cruza vale cero. Por eso hay que contar *paquetes encendidos*, no campos sueltos.

**Paso 6. La trampa.** Resolviendo F = 0 solo con los productos de tres a cinco campos, varias cuerdas parecían perfectas. M69 daba 1,4 × 10⁻¹⁰, justo lo pedido. *Es falso.* Los productos de seis a ocho campos también empujan, y ese punto deja de ser un vacío. Al resolver de nuevo, casi siempre se apagan más campos y la constante cae.

| Cuerda o clase | Constante si se corta en 5 campos | Cortando en 8 | Cortando en 12 |
|---|---:|---:|---:|
| 53-4 | no mirada | hasta 3,5 × 10⁻¹⁰ | hasta 3,8 × 10⁻¹⁰ |
| M68 | no mirada | hasta 4 × 10⁻¹³ | no se encuentra vacío |
| 53-1 | hasta 2 × 10⁻⁹ | menos de 2 × 10⁻¹³ | no mirada |
| 53-5, la clase de M69 | hasta 8 × 10⁻⁹ | 7 × 10⁻²⁰ | no mirada |
| 70-0 | hasta 2 × 10⁻¹⁹ | ninguna | no mirada |
| M67 | no mirada | – | ninguna |

**Paso 7. ¿Y 53-4?** Es la mejor. Pero son *dos vacíos distintos*. El primero se deshace al añadir los productos de 9 a 20 campos, y el segundo, con los de 13 a 20. Cerca de ellos no he encontrado otro vacío. *No está probado que no lo haya.*

La razón es sencilla. Los mismos pocos campos forman los productos cortos y los largos. Cuando los cortos obligan a apagar algunos, los largos pierden sus piezas.

**Paso 8. Qué habría que pedir.** Una cuerda con *más campos de peso cero que ecuaciones*, y dos productos de longitud parecida, entre 18 y 24, con pesos distintos. Los campos de peso cero podrían entonces quedarse encendidos.

## 2. La regla, a mano (R17651 a R17654)

**Regla 1. Un peso común da W = 0** (simbólico; en la literatura, Kappl y otros). Sean Tⱼ los productos y nⱼₖ el número de veces que entra el campo φₖ. F = 0 implica φₖ ∂W/∂φₖ = Σⱼ nⱼₖ Tⱼ = 0 para cada k. Si hay pesos rₖ con Σₖ rₖ nⱼₖ = 1 en todos los productos, sumando queda W = Σⱼ Tⱼ = 0. Si algunos tienen peso pⱼ distinto de 1:

W = Σⱼ (1 − pⱼ) Tⱼ

Solo aportan los que rompen el peso.

**Regla 2. Contar en letras** (simbólico; R17651). Una *letra* es un invariante de todo el grupo oculto con valor distinto de cero en el punto. Los pesos se asignan a letras.

- La alineación *mata* una letra si una ecuación F tiene una sola contracción. Para una SU(2): X (b × c) da b × c = 0, los dos dobletes quedan paralelos y su letra desaparece.
- *No* la mata si la ecuación tiene dos o más contracciones que se compensan, X (b × c + d × e), o si el producto que rompe el peso usa otras letras.
- En una SU(6) rota a SU(3), los valores viven en tres de las seis direcciones. El invariante de seis índices da cero, y quedan solo las contracciones.

**Regla 3. Un producto que rompe no basta** (simbólico; R17652). Por cada estiramiento s que los demás productos dejan libre, F = 0 pide Σⱼ pⱼ(s) Tⱼ = 0. Con un solo producto de peso p distinto de 0, eso da T = 0. Hacen falta dos productos con pesos distintos, o uno con peso cero en todos los estiramientos libres. Dos es *necesario*, no suficiente.

**Regla 4. Por qué el vacío prefiere apagar** (heurístico; R17653). Sin los productos que rompen, W es homogéneo en m combinaciones libres. Son m ecuaciones para m − 1 cocientes, así que en general la salida es apagar campos. La excepción son campos X de peso uno que multiplican funciones de campos de peso cero: X = 0 y f(peso cero) = 0. Si hay más campos de peso cero que ecuaciones f, pueden quedar encendidos.

**Regla 5. Las tres simetrías de orden tres** (simbólico; R17654). Girar un plano un tercio de vuelta es exacto. Los campos torcidos en ese plano toman 2/9, −1/9 o −1/9 de vuelta según su clase. Una suma de fases iguales para las tres clases sería otra regla, más dura.

- He comprobado las fases en 230 productos de un plano, de hasta 8 campos, permitidos por la regla de la cuerda: *0 fallos*. Con fases iguales se prohibirían 132.
- El momento de un producto es (1, 1, 1) con tres campos, y 1 más un entero en cada plano en los más largos. *No* tiene que ser múltiplo de tres en cada plano.
- La corrección de `build-color` (tres campos de una misma clase, prohibidos) ya se cumplía en mi lista.

**Comparación con Kappl y otros.** Sus vacíos con constante tienen todos los campos fijados y rompen el peso con 9 y 26 campos. Son de otra familia, Z6-II. No he encontrado en su texto las reglas 2 y 3 dichas así. Por eso las llamo nuevas aquí, no en el campo.

## 3. El filtro (R17655 a R17658 y R17673 a R17676, numérico)

**Cómo.** Se resuelven a la vez D = 0 y F = 0, con error menor de 10⁻¹¹, desde puntos al azar y con una unión de cada tipo encendida. En el punto se construyen las letras, y programas enteros buscan la primera longitud, hasta 40, a la que ningún reparto de pesos sirve.

| Clase | Tipos con vacío | Vacíos | Primer producto que rompe (campos) | Tamaño mayor |
|---|---:|---:|---|---:|
| 53-1 | 12 de 16 | 57 | ninguno hasta 40 en 49; 35 en 8 | 1,6 × 10⁻¹³ |
| 53-5 | 3 de 8 | 4 | 23, 28, 30 y ninguno | 4,8 × 10⁻²⁵ |
| 53-5, desde tres de los puntos guardados | 2 | 2 | 16 y 23 | 7,4 × 10⁻²⁰ |
| 70-0 | 1 de 2 | 4 | ninguno hasta 40 | – |
| 53-4 | 14 de 14 probados (hay más de 50) | 33 | ninguno en 15; los demás, de 18 a 40 | 3,5 × 10⁻¹⁰ |
| M68 | 2 de 39 (en los otros 37 no hay punto ni con productos cortos) | 30 | de 25 a 38 en un tipo; 35 o ninguno en el otro | 3,8 × 10⁻¹³ |

**La prueba de los productos largos (R17675).** A los candidatos les he añadido los productos siguientes que no son despreciables, y he vuelto a resolver desde el mismo punto, con dos sorteos de coeficientes.

| Candidato | Hasta 8 o 12 campos | Productos añadidos | Lo que falla F al añadirlos | Tras resolver de nuevo |
|---|---:|---|---:|---:|
| 53-4, tipo 10 | 3,5 × 10⁻¹⁰, rompe a 18 y 19 | 9 a 20 | 5 × 10⁻⁴ | 8 × 10⁻⁶ y 2 × 10⁻⁶ |
| 53-4, tipo 8 | 3,8 × 10⁻¹⁰, rompe a 25 y 25 | 13 a 20 | 6 × 10⁻⁴ | 3 × 10⁻⁵ y 5 × 10⁻⁶ |
| 53-4, tipo 8, otro | 1,4 × 10⁻¹³, rompe a 25 y 28 | 13 a 20 | 6 × 10⁻⁵ | 6 × 10⁻⁶ y 1 × 10⁻⁶ |
| M68, tipo 48 | 3,8 × 10⁻¹³, rompe a 27 y 36 | 9 a 24 | 0,03 | 4 × 10⁻³ y 9 × 10⁻⁵ |
| M69, desplazada | 10⁻¹¹, rompe a 15 y 15 | 9 a 20 | 2 × 10⁻⁵ | 10⁻⁷ |

Un vacío pide 10⁻¹¹. *Ninguno llega*, y por eso los valores de W que da el programa en esos puntos no significan nada. Desde puntos al azar, el tipo 10 con todos los productos hasta 12 tiene un vacío, que rompe a los 37 campos, con tamaño 10⁻³⁴. El tipo 11 no da ninguno en 6 arranques, y M68, ninguno en 4.

**Los errores que evita.** (a) Cortar en cinco campos: los productos siguientes dejan F entre 3 × 10⁻⁵ y 0,03. Cortar en ocho tiene el mismo defecto, más pequeño. (b) Olvidar letras de cuatro campos: en 70-0 un vacío parecía sobrevivir, roto con 21 y 22 campos, y su tamaño podía llevarse a 10⁻⁸. Con las 17 letras que faltaban, F falla ahí por 0,07. *Fue un error mío, corregido antes de publicar.*

**M69 (R17674).** Es el punto guardado por el sitio 2, con sus signos corregidos.

- *Con productos hasta cinco campos*, el peso se rompe a los 14, con tamaño 1,4 × 10⁻¹⁰.
- *Con todos hasta ocho*, F falla en ese punto por 2 × 10⁻⁴. En el intento hecho queda en 2 × 10⁻⁷ y no llega a vacío.
- *Con el segundo sorteo de coeficientes* sí hay vacío. Rompe a los 16 campos, con dos productos, y mide 7,4 × 10⁻²⁰. Moviéndolo por sus direcciones libres llega a 10⁻¹¹, pero F solo se cumple hasta 10⁻¹⁰. *Es un indicio, no un vacío.*

**M67 (R17655).** Con todos los campos encendidos, los productos tienen 3, 3, 3, 6, 6, 9, 12 y 12 campos, y el peso se rompe a los 12. Con todos los productos hasta 12 sí hay un vacío con las dos uniones, de 19 campos, lo que *corrige* a `build-su4`, que no lo encontraba. En él no hay ningún producto que rompa hasta 40 campos.

**Si la regla fuera la de fases iguales** (no lo es, por la regla 5), en 53-1 habría 6 vacíos en 5 tipos: cuatro se rompen a los 24 campos, con tamaños de 10⁻²¹ a 10⁻¹⁶. Tampoco bastaría.

**Las 69 cuerdas.** Dentro de 53-0, 53-1, 53-2, 53-3 y 53-5 todas tienen la misma materia oculta y el mismo número de productos cortos, así que una representa a su clase *como indicio*. En 53-4, 53-6 y 53-7 hay dos grupos. No están resueltas 53-0, 53-3, 53-6 ni 53-7: suman 33 cuerdas.

## 4. La mejor cuerda

*No hay ninguna que pase la prueba.* La que más se acerca es 53-4. Si uno de sus dos vacíos sobreviviera, con W₀ cerca de 4 × 10⁻¹⁰ y una SU(3) oculta vista dos veces, mi tabla de `build-brake` daría 1/α entre 22 y 26 y un gravitino de unos pocos millones de GeV. *Es un condicional, no un resultado.*

En esos vacíos de 53-4 quedan además tres tripletes ocultos sin masa con productos cortos. No he mirado si los productos largos los hacen más pesados que la fuerza oculta. En M69 el sitio 2 ya sabe que sí pesan más, pero le falta la constante y sus fuerzas no se encuentran.

**Qué la daría** (juicio, sin calcular):

1. Una cuerda que cumpla el paso 8. Se puede preguntar antes de resolver nada: contar campos de peso cero y ecuaciones de peso uno en las listas de cargas.
2. Una fuente que no sea un producto de valores. La conocida es una segunda fuerza oculta, la carrera de `build-race`.

## 5. Dos elevadores de carga opuesta (R17677, simbólico la primera línea, heurístico el resto)

Con dos elevadores de cargas q y −q, los escalares no se desplazan si |F₁| = |F₂|, porque Σ q |F|² = q |F₁|² − q |F₂|² = 0.

*¿Quién iguala los dos empujones?* Sean f₁ y f₂. Si una dirección libre los estira al revés, la energía es V = r² |f₁|² + |f₂|² / r². Su mínimo está en r² = |f₂|/|f₁|, y ahí los dos términos *son iguales*. Pero la gravedad añade a esa dirección un empujón del mismo orden que V, y la igualdad queda solo aproximada.

Eso no basta. Sin compensar, el desplazamiento es del orden de 3 m² · (M_P/v)², unas 3 000 veces m² para v = 0,03 M_P. Para que quede por debajo de m², la igualdad debe cumplirse a unas pocas partes en diez mil. *Hace falta una simetría exacta que cambie un elevador por el otro.* Es una condición que se puede mirar en la lista de campos.

## 6. Límites

- «No aparece» no es «no existe». Hay pocos arranques por tipo, y el programa tiende a caer en vacíos con campos apagados.
- Los productos llegan a 8 campos (12 en M67 y en tres tipos de 53-4). Los más largos mueven los vacíos. *Tampoco un «ninguna» de la tabla es definitivo*. Quedan entre 5 y 16 direcciones libres, que son campos sin masa.
- La prueba de los productos largos es local: busca cerca del punto. Que se quede en 10⁻⁶ puede ser también un fallo del método.
- Faltan las letras que no se reducen a otras de cuatro campos o menos. Con la SU(3) sin romper, las de cinco y seis campos del tipo 6 se anulan (argumento a mano).
- Los coeficientes son sorteados, no los de la cuerda.
- En los filtros de clase se ata el tamaño de las piezas de una unión, pero no su signo. Importa si hay dos uniones de color a la vez. En M69 sí se atan los signos.
- La búsqueda entera se da por probada solo donde la salida dice `proved`.
- De 53-4 faltan más de la mitad de los tipos. Hay cuatro clases sin resolver.

## 7. Títulos propuestos para el registro

| ID | Título | Estado |
|---|---|---|
| R17651 | La constante se cuenta en invariantes ocultos encendidos; cuándo la alineación los apaga | symbolic |
| R17652 | Un solo producto que rompa el peso deja W = 0; hacen falta dos pesos distintos | symbolic |
| R17653 | Sin más campos de peso cero que ecuaciones, F = 0 se resuelve apagando campos | heuristic |
| R17654 | Las tres simetrías R de orden tres dan fases 2/9, −1/9 y −1/9 según la clase | symbolic |
| R17655 | M67 tiene vacío con dos uniones y todos los productos hasta 12; sin constante hasta 40 campos | numerical |
| R17656 | 53-1: 57 vacíos, 49 sin producto que rompa hasta 40 campos y 8 que rompen a los 35 | numerical |
| R17657 | 53-5: cortando en 8 campos, la constante no pasa de 7 × 10⁻²⁰ | numerical |
| R17658 | 70-0: cuatro vacíos, ninguno con producto que rompa hasta 40 campos | numerical |
| R17673 | Cortar F en cinco campos da constantes falsas de hasta 8 × 10⁻⁹ | numerical |
| R17674 | M69: la constante de 1,4 × 10⁻¹⁰ del punto guardado no pertenece a un vacío | numerical |
| R17675 | 53-4: constante de 3,5 y 3,8 × 10⁻¹⁰ cortando en 8 y 12 campos; sin vacío cercano al añadir hasta 20 | numerical |
| R17676 | M68: constante de hasta 4 × 10⁻¹³ cortando en 8; sin vacío encontrado con todos hasta 12 | numerical |
| R17677 | Dos elevadores opuestos se igualan solo de forma aproximada sin una simetría exacta | heuristic |

**Línea para el mapa:** *Freno con una fuerza y una constante: ninguna cuerda mirada conserva la constante al añadir los productos largos. 53-4, sin decidir. Hace falta una cuerda con más campos de peso cero que ecuaciones, o una segunda fuerza oculta.*

**Siguiente paso exacto:** en 53-4, tipos 8 y 10, resolver desde puntos al azar con todos los productos hasta 16 y ver si algún vacío rompe el peso entre 18 y 25 campos. Si no aparece, contar campos de peso cero y ecuaciones de peso uno en las cuerdas nuevas del sitio 2 *antes* de resolverlas.
