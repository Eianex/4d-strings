**Decisión en 4D que cambia: «familias 2 + 1» y «tamaño de las seis» siguen siendo dos preguntas, no una. En M56 el tamaño del segmento dice dónde vive cada familia, pero no hace pesada a una y ligeras a las otras dos.**

**Lo que falla primero: la dirección no da jerarquía. A tres campos el tamaño no cambia ninguna masa de quark frente a nuestras fuerzas. Y en el punto de trabajo el efecto va al revés de lo buscado: el Higgs ligero da la misma masa a las dos familias de los extremos y ninguna, con un valor, a la que vive a lo largo. Salen dos pesadas y una ligera.**

# core-ends: la familia del segmento y las dos de los extremos

> **Nota del 30 de diciembre de 2026, integración 76.** Registrado como R12620 a R12629; un autor. Repetido al integrar, con la misma salida. Las 74 parejas de los extremos se han contado también con otro código en la prueba de la integración.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12620 a R12629, solo propuestas. Rama `opus-5.5-high/core-ends`. Un autor, sin revisar. Nivel árbol y supersimetría exacta. Programa: [core_ends.py](../scripts/core_ends.py), menos de un minuto; salida en [core_ends.txt](../data/core_ends.txt). Sigue a `core-open`.

## 1. Una página para el propietario

**La pregunta.** Cuando M56 abre una quinta dirección, lo que aparece es un segmento. Una familia vive a lo largo y dos en los extremos. ¿Es esa la razón de que una familia pese mucho y dos poco?

**Dónde vive cada una.** Más ordenado de lo que creíamos:

        una a lo largo  +  una en un extremo  +  una en el otro  =  tres

No es «2 + 1», es **1 + 1 + 1**. Las dos copias iguales son la misma familia puesta en los dos extremos.

**La regla del tamaño, por pasos.** Un campo repartido por una longitud L se nota en cada punto con intensidad 1/√L. Uno que vive en un extremo, con intensidad 1.

| Campos repartidos | Campos en un extremo | Factor | ¿Existe en M56? |
|---:|---:|---|---|
| 0 | 3 | 1 | no |
| 1 | 2 | 1/√L | **sí: es el top** |
| 2 | 1 | 1/√L × 1/√L = 1/L | no |
| 3 | 0 | 1/√L × 1/√L × 1/√L | no para nuestros quarks |

Solo queda una fila, porque *los campos de los extremos entran siempre de dos en dos*. Y nuestras fuerzas también viven a lo largo: llevan el mismo 1/√L.

        top ÷ fuerza  =  (1/√L) ÷ (1/√L)  =  1

**El top pesa lo mismo, frente a las fuerzas, a cualquier tamaño.** Con una sola fila no hay nada que comparar, y no nace ninguna jerarquía.

**La fuente que sí separa: la distancia.** Dos campos en extremos distintos solo se tocan mediante una cuerda tendida entre los dos. Cuanto más largo el segmento, más cuesta. Con el tamaño multiplicado por 1, 2, 3, 4, 5, el factor es 1, luego 0,68, luego 0,29, luego 0,09, luego 0,02.

**¿Quién usa esa cuerda tendida?** Depende del Higgs ligero, y hay dos casos:

| Higgs ligero | Quién pesa primero | Cuando el segmento crece |
|---|---|---|
| Uno de los extremos (182, 183) | **una** familia: el top | el top no cambia; charm y up siguen en cero a tres campos |
| El repartido (100), **el de nuestro punto** | **dos** iguales, las de los extremos | las dos bajan a la vez: *el cociente no cambia* y el top se pierde |

El primer caso tiene la forma que vemos en la naturaleza, pero no la da el tamaño: ya estaba con el segmento cerrado. El segundo es el de nuestro punto de trabajo, y va al revés.

**Un aviso sobre la palabra «familia».** El top no es una familia entera del mismo sitio. Su mitad izquierda (Q) vive a lo largo; su mitad derecha (u) y su Higgs, en los extremos.

**Qué añade a la ley 26 → 10 → 4.** Nada a la cuenta. Sí quita una esperanza: que el tamaño de las seis explique por qué una familia es distinta.

| Enunciado | Tipo | Confianza |
|---|---|---|
| M56, su giro, supersimetría exacta, cuerda débil | **IMPUESTO** | – |
| Encender el par 289 + 297 y su tamaño | **IMPUESTO** | – |
| Un quark muy pesado y dos ligeros | **OBSERVADO** | – |
| La intensidad de nuestras fuerzas | **OBSERVADO** | – |
| Una familia a lo largo y una en cada extremo | **DEDUCIDO** | *a mano; pasó una prueba exacta que podía fallar* |
| A tres campos, los de los extremos entran de dos en dos | **DEDUCIDO** | *exacto, los 174 términos* |
| Top ÷ fuerza no depende del tamaño | **DEDUCIDO** | *a mano, exacto a nivel árbol con lo demás apagado* |
| La cuerda tendida entre extremos baja con el tamaño | **DEDUCIDO** para el número de tres campos; **PROBABLE** para la masa | *a mano* |
| El tamaño explica una pesada y dos ligeras | **no** | *con lo demás apagado* |

## 2. Quién vive dónde (R12620, R12621)

*Exacto.* Un número por componente. «Clase» es la potencia del giro donde nace.

| | A lo largo | Gemelos, uno en cada extremo | Pesado con el par |
|---|---|---|---|
| Q | 270 (clase 2) | 220, 221 | – |
| u | 132 (2) | 140, 141 | – |
| e | 234 (2) | 244, 245 | – |
| d | 8 (0), 243 (2) | 42, 43 y 239, 240 | – |
| espejo de d | 39 (0) | 9, 10 | – |
| L o H_d | 212 (2), 232 (2), 299 (3) | 17, 18 y 277, 278 | 292 (3) |
| H_u | 100 (1), 102 (1) | 182, 183 | 60 (0) |

*Las parejas (99, 100), (101, 102), (60, 61), (182, 184) y (183, 185) son las dos componentes débiles de un mismo doblete.*

- **La suelta es la del segmento.** La copia suelta de Q, u y e es la que vive a lo largo; la pareja, la de los extremos. Para d y L hay espejos: el resto neto es también 1 a lo largo y 1 en cada extremo.
- **El Higgs 60 no vive en ningún sitio ligero.** Lleva carga 1 a lo largo del par: pesa en cuanto el par se enciende, unido al 292. El 100 vive a lo largo. Los 182 y 183 viven en los extremos.

**Por qué los gemelos se reparten (a mano).**

1. El plano derecho del segmento tiene seis pasos cortos puramente derechos, de longitud² 2, en forma de hexágono (`core-open`, R12605).
2. El segmento crece a lo largo de uno, N. Otro, N′, está a 60 grados: el producto de los dos es 1, impar.
3. Un paso con producto impar lleva un campo de un extremo al otro.
4. N′ es puramente derecho. No toca ninguna carga izquierda. Luego **cada campo de un extremo tiene en el otro un gemelo con todas sus cargas**.

**La prueba que podía fallar.** Si es así, ningún campo de los extremos puede ir solo, y a los del segmento nada los obliga a tener pareja. Los 148 de los extremos forman **74 parejas, sin sobrar ninguno**. De los 162 del segmento, **ninguno** la tiene.

*Límite:* los números 220 y 221 son una elección de ejes. El campo que vive en un extremo es una mezcla de los dos, y esa mezcla depende de cuál de los pasos del hexágono crece.

## 3. Por qué solo hay una fila en la tabla (R12622, R12623)

*Exacto a tres campos.* Cada campo tiene una carga bajo el giro del plano que se abre: 0 los repartidos corrientes, 1/2 los de los extremos, 1 los de tipo fuerza y el par. Un término de masa tiene que sumar 1:

        1/2 + 1/2 + 0 = 1        se permite
        1/2 + 1/2 + 1/2          no
        0 + 0 + 0                no
        0 + 0 + 1 = 1            se permite, pero pide un campo de tipo fuerza

Los 174 términos de tres campos de M56 cumplen esto:

| Términos | Dónde viven |
|---:|---|
| 62 | repartido · extremo · extremo |
| 48 | repartido · repartido · tipo fuerza |
| 26 | extremo · extremo · tendido |
| 38 | con dos campos tendidos |

Ningún Higgs ni quark nuestro es de tipo fuerza. En otras cuerdas sí: en el [modelo Z₆ de Buchmüller y otros](https://arxiv.org/abs/hep-th/0606187) hay dos familias en puntos fijos, y su top pesado sale de las fuerzas. *He abierto solo el resumen.* La idea de separar masas con la distancia tampoco es nuestra: [Arkani-Hamed y Schmaltz](https://arxiv.org/abs/hep-ph/9903417), también leído en resumen.

**Una segunda comprobación.** Repartido significa «mismo extremo», y tendido, «extremos opuestos». Seguí las cadenas de los 88 términos con dos campos de extremo: **cero contradicciones**, y ninguna cadena une a dos gemelos.

**Los términos de nuestra materia a tres campos:**

- Quark up: Q 270 (a lo largo) × u 140 × H_u 183, y con 141 × 182. Es el top.
- Leptón: 212 (a lo largo) × e 244 × 276, y con 245 × 275. Si el Higgs down fuera el 212, serían **dos leptones iguales**; si fuera uno de los extremos, uno solo.
- Quark down: ninguno.

## 4. El tamaño, con las fuerzas fijas (R12624, R12625)

*A mano.* L es la longitud del segmento en unidades de la inicial.

1. Un término de tres campos en un extremo vale g₅ ÷ (√L por cada campo repartido).
2. Nuestras fuerzas valen g₄ = g₅ ÷ √L. Las medimos: g₄ es fijo.
3. Con dos campos en los extremos el cociente es 1. *Es exacto a nivel árbol: el campo repartido no lleva movimiento en esa dirección, y no puede notar su longitud.*

**Términos más largos (heurístico).** Cada valor encendido alarga el término. Si todo ocurre en un mismo extremo:

| Campos en ese extremo | Factor frente a las fuerzas | Con L = 4 |
|---:|---|---:|
| 2 | 1 | 1 |
| 4 | L | 4 |
| 6 | L × L | 16 |

*La regla: dos campos más en el extremo, un L más.* Va en contra de lo buscado: los términos largos, que son los del charm y el up, **crecen** frente al top.

**La cuerda tendida.** Con el tamaño multiplicado por G, el número de tres campos lleva el factor 2 elevado a −s², con s = (G − 1/G) ÷ 2. *Comprobación en G = 1:* la fórmula de partida da 4^(−1/4) = 1/√2, lo mismo que un espín 1/2 medido en dos ejes perpendiculares.

| G | 1 | 1,5 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Factor | 1 | 0,89 | 0,68 | 0,29 | 0,087 | 0,018 | 0,0027 |

El campo tendido es pesado, así que pasar de este número a una masa es un argumento, no un cálculo.

## 5. Top, charm y up cuando el par crece (R12626, R12627)

**Con lo demás apagado.** Top constante si el Higgs vive en los extremos. Charm y up son cero a todo tamaño a tres campos. *Ningún cociente cambia.*

**En el punto de 28 valores.** El Higgs ligero es el 100 en un 99 %. Se une a los quarks a través del 110, que está *tendido*:

        Q 220 · u 140 · H 100 · 110      y      Q 221 · u 141 · H 100 · 110

- Los dos con el mismo coeficiente: dos masas iguales. Son las familias de los extremos.
- La familia a lo largo no recibe nada del 100 con un solo valor.
- Al crecer el par, el 110 pesa más y su valor tiende a cero (`core-stop`), y la cuerda tendida se debilita. Las dos masas bajan juntas. *Con ese Higgs, un top pesado pide un segmento corto.* Es una cota, no una causa.

**Con los productos de tres valores.** Repetí la cuenta de `core-check70` haciendo crecer el par, con D = 0 y F = 0 en cada paso. Coeficientes sorteados y **congelados**: no llevan la dependencia del §4. Medianas de 24 casos:

| X del par | × 1/4 | × 1/2 | **× 1** | × 2 | × 3 |
|---|---:|---:|---:|---:|---:|
| X del 110 | 4,8 | 3,8 | **2,1** | 0,95 | 0,89 |
| charm / top | 0,87 | 0,79 | **0,55** | 0,36 | 0,32 |

Un tamaño mayor separa algo el charm del top: un factor 1,7 donde el cálculo aún vale. Hace falta un factor 180, hasta 0,003. *Lo que separa no es el tamaño, sino que el producto 164 · 267 · 297 deja de ser pequeño frente al 110.* En X × 3 el top ya crece solo porque los términos largos pesan demasiado: ahí se acaba la cuenta.

**¿Es la dirección de `core-check70`?** En parte. Las dos bajan el 110 y suben el 289. Pero allí el charm baja a 0,04–0,19 por una **cancelación**: hay que elegir también la fase. Crecer solo no la elige.

## 6. ¿Cuánta jerarquía cabe? (R12628)

- **Por reparto, 1/√L:** ninguna a tres campos, con cualquier techo.
- **Por reparto, términos largos:** van al revés. Con el techo de `core-room`, unas cien longitudes, harían crecer el charm y el up.
- **Por distancia:** bastaría G = 6 para un factor 0,003. Cabe de sobra bajo el techo, pero está fuera de la zona donde sabemos calcular (1,5; allí el factor es 0,89). Y en M56 **no encuentro qué separa**: con el Higgs 100 bajan las dos familias a la vez; con los Higgs de los extremos no hay ningún término tendido a tres campos ni con un valor.

**Veredicto: ningún efecto a tres campos, y sentido contrario en el punto de trabajo. Paro aquí, como pedía el encargo.**

## 7. Correcciones

- **A `core-open` y `core-check56`, «una en el segmento y dos en los extremos».** Es cierto, y se puede afinar: una en cada extremo. Cierra la pregunta que `core-open` §5 dejó abierta.
- **Al encargo.** «La copia del top pesado» es la suelta solo para Q. El u del top es de la pareja, y el u suelto (132) queda ligero.
- **Al encargo, punto 2.** «Una en un extremo no lleva factor» vale con g₅ fijo. Lo medido es g₄. El cociente entre dos masas no cambia por eso, pero sí lo que se dice del top solo.
- **A `core-check70` §6.** El 60 no llega a ser el Higgs ligero por una razón sencilla: es uno de los campos que el par hace pesados.

## 8. Límites

- Un solo autor. Todo descansa en `core-open` (R12600 a R12609), también sin revisión externa.
- El §4 y la fila «exacta» son con los demás valores apagados. En el punto de trabajo no conozco los coeficientes como función del tamaño.
- El factor de la cuerda tendida cuenta un solo campo. No he sumado la torre ni otros caminos entre los dos extremos; esos podrían bajar más despacio, como una exponencial de L.
- Es propio de M56 con este par. No he mirado el plano de M60.
- **Ejecutado:** las órdenes `place`, `steps` y `walk` de `core_ends.py`, y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12620 | On the segment opened by the pair 289 + 297 of M56 the unpaired copy of Q, u and e lives along it and the two equal copies at its ends; the same holds for the net d and L | numerical, exact |
| R12621 | The two equal copies sit one at each end: a purely right-moving lattice step with odd product with the growing one links the ends without touching any left charge; the 148 end fields are exactly 74 pairs of equal charges and none of the 162 others has a partner | symbolic, by hand (uses R12605) + exact test |
| R12622 | The charge under the turn of the open plane is 0, 1/2, 1 for ordinary spread, end and force-like fields and must add up to 1: a three-field term has two end fields or none, and three ordinary spread fields never couple | symbolic + numerical, all 174 terms |
| R12623 | Spread fields join equal ends and wound fields opposite ends: the 88 three-field terms with end fields have no contradiction, and no chain of them links two equal copies | numerical, exact |
| R12624 | The three-field top coupling of M56 over the gauge coupling does not depend on the size of the segment | symbolic, by hand, tree level, other fields off |
| R12625 | Terms with 2, 4, 6 fields at one end scale as 1, L, L^2 at fixed gauge coupling, so longer terms grow relative to the top | heuristic |
| R12626 | A wound field between opposite ends carries the factor 2^(-s^2), s = (G - 1/G)/2, in its three-field number | symbolic, by hand; its use for masses is heuristic |
| R12627 | At the 28-value point the light Higgs 100 is spread and couples with one value only to the two end families, with equal masses: two heavy and one light, falling together as the segment grows; with three-value terms and frozen drawn coefficients charm / top goes from 0.55 to 0.36 when X of the pair doubles | symbolic for the equality, numerical with draws |
| R12628 | The size of the segment of M56 does not explain one heavy and two light families | verdict |
| R12629 | Same question for the open plane of M60 | open |

R12630 a R12639 quedan libres. **Mapa.** M56: **candidata**, sin cambio.

## 10. Siguiente paso

No seguir por el tamaño en M56. Si se quiere una prueba más, es corta: en M60 y en M1, mirar solo qué Higgs vive a lo largo y cuál en las puntas, con la regla «suma 1» del §3. *Una cuerda donde el Higgs ligero sea de tipo fuerza tendría dos quarks repartidos y otra fila de la tabla; sería el único caso en que el reparto puede distinguir familias.*
