**BORRADOR CONDICIONAL. core-review18 ha cerrado (@ 35dbbd70): el paso 1 nuevo aguanta con hipótesis, y este texto ya las recoge. Falta un lector de otro modelo. La ley en vigor sigue siendo la tercera edición de [core-law](core-law.md).**

- **Eslabón de la ley:** la lista entera de premisas. **Decisión en 4D que cambia:** la premisa 3 («la superficie es la misma para todos los observadores») deja de imponerse. *Pasa a ser consecuencia* de otras tres condiciones, la 9, la 11 y la 12. Las reglas de superficie sí se van.
- **Impuesto:** nueve condiciones sobre la cuerda (sección 1).
- **Deducido, con esas hipótesis:** los lados de 24 y de 12, los topes 26 y 10, y el 4 a partir de hechos medidos.
- **Seguir o cerrar:** el borrador está listo. La sección 8 dice qué falta para sustituir a la tercera edición, y la 6, qué se salva si algo cae.

# core-law4: la ley 26 → 10 → 4 con la premisa 3 como consecuencia

> **Nota del 31 de diciembre de 2026, integración 94.** *Sigue siendo un borrador condicional: la ley en vigor es la tercera edición de [core-law](core-law.md).* Registrado como R15200 a R15206. Programa repetido. Se ha aplicado el texto de la sección 5 de [core-lasttwo](core-lasttwo.md) (R15240 a R15247): **la condición 10 pasa de impuesta a deducida, y el recuento es 12 condiciones, 9 impuestas y 3 extrapoladas** (antes 13, con 10). El número 10 se queda libre para no mover los demás. R15206 queda contestada por R15242. *Un autor, a mano, sin revisar.* Los dos pasos más débiles son de core-lasttwo: que la matriz del choque se pueda invertir (1.2, paso 1) y que lo que hay en el punto de unión no dependa del momento (2.2, paso 4). *Sin comprobar aquí:* que {G, G} = 2T en el interior salga con un solo observador rápido; lo usa la prueba nueva contra 12 + 12 (R15261, R15266), no la de este texto. **De [core-attack2](core-attack2.md) (R15282, R15283):** se escriben a la vista «D ≥ 4» en el paso 1 y «de esa misma cuerda» en la condición 7; «caben 24» habla de sitio, no de número de direcciones.

## Una página para el propietario

**La ley en una frase.** *Si la gravedad, las fuerzas y los quarks son vibraciones de una cuerda cerrada que se une en un punto, y la gravedad tira de toda cuerda como de cualquier partícula, un mundo con quarks como los nuestros solo puede tener 4 dimensiones.*

**La ley en cuatro líneas.**

1. **26.** La gravedad tira de la masa y del giro de toda cuerda, también de las pesadas. Como las cuerdas se unen en un punto, eso ata cada lado por separado. Con 4 dimensiones o más solo quedan dos clases: sitio 24 o sitio 12. Una posición ocupa 1. Caben 24, y 24 + 2 = **26**, como mucho.
2. **10.** Hay partículas que giran 1/2, como el quark. Piden un lado de 12. Allí cada posición trae pareja y ocupa 1 + 1/2 = 3/2. Caben 12 ÷ 3/2 = 8, y 8 + 2 = **10**, como mucho.
3. **No 8.** En 8 dimensiones hay 6 posiciones a lo ancho, que ocupan 6 × 3/2 = 9. Quedan 12 − 9 = 3. El color tiene 8 portadores y pide 8 ÷ 2 = 4. *No cabe.* Va entero al otro lado, y entonces las cargas no cuadran.
4. **4.** La fuerza débil siente al quark zurdo rápido y a ningún antiquark zurdo rápido. En dimensiones impares no hay zurdos rápidos. En 10, 6 y 2 el antiquark tiene la misma mano que su quark. El 8 ya ha caído. Queda el **4**.

**Qué cambia.** Antes se imponía cómo ve la superficie *cualquier* observador. Ahora eso *sale* de tres frases:

- un solo observador, muy rápido, ve la cuerda como una suma de trozos;
- las cuerdas se unen en un punto;
- la gravedad tira de toda cuerda según su momento. *Que tire igual del giro, y que no lea un segundo «giro», se deduce.*

*La premisa 3 no desaparece gratis: cambia de impuesta a deducida, y el precio son esas frases.*

| | Tercera edición | Este borrador |
|---|---:|---:|
| Condiciones impuestas | 15 | **9** |
| Medidas en 4D y extrapoladas | 2 | 3 |
| Hechos medidos de los quarks | 3 | 3 |

*La cuenta depende de cómo se agrupen las frases.* Lo que de verdad desaparece son las reglas de superficie y la forma de los descartes.

**¿Es mejor?** *Explica más; no es gratis.* Antes el giro de cada lado se ponía a mano, y ahora tiene una causa. Pero «una suma de trozos» y «se unen en un punto» siguen hablando de algo que nadie ha visto.

**Lo que no dice.** No explica *por qué* hay 4 dimensiones: compara nuestros quarks, medidos en 4, con otros mundos. No usa el 1/6.

**Confianza.** *Demostrado a mano con hipótesis, por partes. El paso 1 nuevo y el 8 tienen un segundo lector cada uno, de la misma línea. Ninguno de otro modelo.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15200 a R15206, solo propuestas. Programa: [core_law4.py](../scripts/core_law4.py), menos de un segundo; salida: [core_law4.txt](../data/core_law4.txt). *El programa lleva la cuenta de quién usa qué, según una tabla escrita a mano. No demuestra los lemas.*

**Textos que junta, leídos en su rama:** [core-partner @ 2048403e](https://github.com/Eianex/4d-strings/blob/2048403edc7a11fd67a214d7f3327cd91145564e/agents/opus-5.5-high/reports/core-partner.md), [core-d8join @ c64711ef](https://github.com/Eianex/4d-strings/blob/c64711ef9f604f769b363408268a9295e78c223e/agents/opus-5.5-high/reports/core-d8join.md), [core-review17 @ 5454f3b5](https://github.com/Eianex/4d-strings/blob/5454f3b5fa279dadccb363c2a53bd3b68cf6bc96/agents/opus-5.5-high/reports/core-review17.md), [core-review18 @ 35dbbd70](https://github.com/Eianex/4d-strings/blob/35dbbd70/agents/opus-5.5-high/reports/core-review18.md) y core-review15 @ fe9c1399.

## 1. La lista más corta

### 1.1 Las condiciones

*Impuesto:* se pone. *Extrapolado:* medido en 4D a baja energía, y llevado más allá.

| | En palabras | Dicho exacto | Marca |
|---|---|---|---|
| **1** | cerrada y orientada | sin extremos; los dos lados no se identifican | impuesto |
| **2** | interactúa poco | orden más bajo, también por dentro | impuesto |
| **3** | espacio plano, igual en todas partes, un tiempo; *el paso 1 pide además D ≥ 4* | X libre; sin paredes; misma fuerza siempre | **extrapolado** |
| **4** | lo pequeño va aparte | X y un resto ajeno a X; energías del resto separadas; un vacío | impuesto |
| **5** | probabilidades positivas | normas positivas en la cuerda a lo ancho, *también en el interior y en las vibraciones que luego se descartan* | impuesto |
| **6** | cada partícula trae su antipartícula | el mundo grande es local y de energía positiva | **extrapolado** |
| **7** | la gravedad es una vibración *de esa misma cuerda* | el gravitón es un estado de ella, no de otra | impuesto |
| **8** | las fuerzas y los quarks también | gluones, W y quarks son estados de la misma cuerda | impuesto |
| **9** | la gravedad tira de toda cuerda según su momento | los choques cumplen la relatividad con cualquier masa, y la gravedad tira de toda cuerda según su momento. *Que tire igual del giro se deduce* | **extrapolado** |
| **11** | un observador muy rápido ve una suma de trozos | superficie local, sin escala propia, con longitud = p⁺; girar a lo ancho es una simetría | impuesto |
| **12** | las cuerdas se unen en un punto | un operador local fijo, sin marca, también con una cuerda corta de p⁺ pequeño *no nulo*. *Solo en 12 + 12:* toda la regla de emisión vuelve con un mismo signo al rodear una cuerda. No sale de que la gravedad quieta toque en puntos (2a): 6 + 6 lo cumple y no se une así. Es 2b y 2c de la tercera edición, vistas por el observador rápido. *No es una premisa nueva* | impuesto |
| **13** | las cuentas cierran | las sumas de cargas con un lazo son cero. *Solo se usa en D = 8* | impuesto |

**Condición 10, fuera de la lista.** *Deducido, antes impuesto (R15240, R15241):* la gravedad no lee un segundo giro. Un segundo tensor conservado tendría que ser cero, por la 2, la 3, la 5, la 7, la 9 y las energías separadas de la 4: basta un número finito de cuerdas de cada masa. No hace falta suponer que la gravedad es geométrica. A mano, un autor.

- **La 12 pide más que la 2a de hoy, pero no más que 2b y 2c.** En la 2a la gravedad tocaba en puntos con momento cero.
- **Quién hace qué en el paso 1.** *La gravedad ve solo la suma* de los giros de los dos lados (9 y 10). *El reparto por lados sale de la 11 y la 12:* lo que lee el giro vive en un punto de la superficie y pesa 1, y algo así va por un solo lado.

### 1.2 Los hechos

| | Hecho | Marca | Dónde trabaja |
|---|---|---|---|
| **F1** | los quarks giran 1/2 | observado | tope 10 y D = 8 |
| **F2** | la W siente al quark zurdo rápido y a ningún antiquark zurdo rápido | observado | 4 contra impares, 2, 6, 10; y el 8 |
| **F3** | color SU(3), débil SU(2); tantos quarks como antiquarks zurdos; color con mano, solo 3 y 3̄ | observado | solo el 8 |
| **F4** | quarks y W pesan poco frente a la cuerda; F2 y F3 se leen con la débil sin romper | extrapolado | solo el 8 |

*F4 está también en la tercera edición* desde la integración 93 (R15065). No es un precio de este borrador, y no entra en la cuenta de ninguno. Llevar F1 a F4 a otra D es comparar mundos, no dar una causa.

### 1.3 Qué vuelve si quito una

| Quito | Quedan sin excluir |
|---|---|
| 1, 2, 4, 5, 7, 9, 11 o 12 | 4, 8, 12, 16, 20, 24… |
| 3, o F2 | la mano deja de servir: desde 2 |
| 6 | 2, 4, 6, 8 y 10 |
| 8, o F1 | 4, 8, 12, 16, 20 y 24 |
| 13, F3 o F4 | 4 y 8 |

«Queda» quiere decir que *esta prueba* no lo excluye. No dice que exista esa cuerda. *Si solo se quita «cerrada» para los quarks,* por cuerdas abiertas, vuelve solo el 8, como en la tercera edición.

**Un coste que hay que decir.** «El camino no importa» solo trabajaba en el 8. Su heredera, la 12, trabaja también en el paso 1: *ahora sostiene más peso.*

## 2. La tercera edición, línea a línea

### 2.1 ¿Usa la premisa 3 o la 3′?

| Lugar | ¿La usa hoy? | Con el camino nuevo |
|---|---|---|
| 1.1, 1a a 1d | no | igual |
| 1.1, 1e | no | *más corta:* a lo ancho toda vibración es física, y no hace falta pedir normas «al girar el tiempo» |
| 1.1, 2a | no | *sale* de la 7, la 9 y la 12: la gravedad toca con ∂X en cada lado (R15080) |
| 1.1, 2b y 2c | no | *más cortas:* sin representantes ni fantasmas; basta la 12 |
| 1.1, 3 | **sí** | *consecuencia* de 9, 11 y 12, en la forma del observador rápido (R15186) |
| 1.1, 3′ y 4a a 4e | **sí** | *no se usan* |
| 1.3, J, G y S sobreviven | **3′** | *sobra;* ver 2.2 |
| 1.4, «linealmente» | la 4 | *sobra:* no hay reglas de superficie |
| 2.1, giro y empujón locales | **sí** | *se deducen* de 9, 11 y 12, los dos y por lados (R15080, R15081, R15180) |
| 2.2, P4, lemas 1 y 2, paridad, no mezcla | **sí** | sobran en 24 + 12; ver 2.2 |
| 3.1, quién usa qué | – | 1.3 de aquí |
| 4, línea 1 | **sí** | R15082 |
| 4, línea 2 | **sí** | lados nuevos, 8 y F1 |
| 4, línea 3a | solo en el 8 | R15161 en 24 + 12, R15163 en 12 + 12 |
| 4, línea 3b, el 1/6 | no la nombra (R14741) | fuera de la ley. *No la he repasado* |

### 2.2 Lemas que sobran, y qué queda

| Lema | Veredicto | Qué hace falta en su lugar |
|---|---|---|
| J, G y S sobreviven a los descartes | **sobra** | se trabaja sobre las cuerdas físicas. Lo que ellas no notan no hace falta que sea cero (core-review18, 2.1) |
| P4, «cada lado hace su cuenta» | **sobra** | las cargas ya salen partidas: Q = J₀ + J̃₀ (R15160) |
| Lema 1, portadores libres | sobra en 24 + 12 | portadores ÷ 2: 4 > 3. *En 12 + 12 queda en versión corta* |
| Lema 2, caben 2 | sobra en 24 + 12 | *en 12 + 12, su semilla:* 3/16 > 1/8 |
| Paridad | sobra en 24 + 12 | *en 12 + 12,* signos alrededor de la unión (R15122) |
| No mezcla | **sobra** | la parte de los gluones en cada clase es 0 u 8 |
| Lema de álgebra (Astra) | **se queda** | solo en 12 + 12 |
| La suma de D = 8 | **se queda** | igual |
| «Linealmente» | **sobra** | nada |
| «Orientada» | **se queda** | ver abajo |

**«Orientada».** Lo que la gravedad lee, ∂X⁺∂̄X⁺ y la suma de los dos giros, no cambia al cambiar un lado por el otro. *Parece* que la palabra podría irse del paso 1. Nadie lo ha escrito, y en D = 8 tampoco. **No lo cuento.**

**Un ahorro que no estaba escrito (R15203).** core-d8join y core-review17 descartaban un segundo giro propio escondido en el interior, y para ello pedían que tuviera corrientes. *Con el paso 1 nuevo no hace falta*, gracias a R15241. Allí S es *todo* el giro que no viene de las posiciones, y su nivel sale de la cuenta entera:

- en el lado de 24, nivel 0: no hay giro propio;
- en el lado de 12, nivel 1: ocupa 1/2 por dirección, y no queda otro.

Así queda un solo campo de dos índices en D = 8. *Con el paso 1 antiguo, el argumento de los otros informes sigue haciendo falta.*

## 3. Usos que nadie había mirado

1. **Tope 10.** No usa la premisa 3. El lado de 24 no tiene giro propio, y las posiciones giran en unidades enteras. Un giro 1/2 pide un lado de 12. Las direcciones caben por sitio: so(n) de nivel 1 ocupa n/2, y n + n/2 ≤ 12.
2. **10, 6, 2 y los impares.** Es solo teoría de partículas en D dimensiones: relatividad, localidad y energía positiva (3 y 6), más F2. *La cuerda no entra.* No hace falta que el quark sea una vibración, ni el paso 1.
3. **12, 16, 20 y 24.** Las quita el tope 10, y nada más. Aquí la 9 se usa en mundos que no son el nuestro. *No es una extrapolación ciega:* ver la sección 4. Lo que se supone es que en ese mundo la gravedad también es relativista.
4. **28, 32…** Las quitan los dos topes.
5. **«Contenido 12 ⇒ giro propio 1/2».** *Son dos frases mezcladas.* El 1/2 de «1 + 1/2» es *sitio*: lo que ocupa el giro propio de nivel 1 por dirección. Que haya *partículas* de giro 1/2 no sale de tener un lado de 12. La ley usa solo la dirección contraria: *si hay giro 1/2, hay lado de 12.* Por eso F1 es un hecho y no un resultado.
6. **La suma de D = 8.** Pide un solo campo de dos índices (2.2) y nivel de color positivo. Lo segundo sale de normas positivas, porque el color va entero en el lado de 24. No usa la premisa 3.
7. **La suma de los dos lados.** La gravedad lee el giro *total*. *Mientras no se sepa qué lados hay,* el reparto lo da la 12, no la gravedad. Una vez en 24 + 12 no hay nada que repartir: un lado no tiene giro propio.

## 4. Una fuente para la 9, y una pista para la 10 (R15202)

*Sección anterior a core-lasttwo. Sus dos huecos están contestados allí (1.2 y 1.6): basta la relatividad de los choques, y el giro que lee la gravedad es el que medimos, porque no hay otro.*

core-partner usaba la 9 en cuerdas pesadas sin una fuente que lo dijera. core-review18 pregunta si hay una prueba de la 10 que valga con infinitas partículas pesadas. He abierto Laddha y Sen, [arXiv:1706.00759](https://arxiv.org/abs/1706.00759): resumen, introducción y sección 2.

- Vale para partículas de *cualquier masa y giro*, y a orden árbol en *cualquier dimensión*.
- A primer orden, el giro solo entra por el generador J de los giros locales (sus ecuaciones 2.8 y 2.32).
- Lo que depende de la teoría va con la curvatura: **dos** potencias del momento del gravitón (1.1 y 2.33). Ahí, y no antes, puede mezclar estados de igual masa.

**Para la 9:** con gravedad *geométrica*, el tirón igual a primer orden se deduce.

**Para la 10, una pista.** En esa clase no hay sitio para un segundo giro T′ a primer orden. *No se cuentan partículas:* la razón es la geometría, y no que haya pocas cargas. **No la quito de la lista,** por dos huecos:

1. El teorema *supone* una acción que respeta los cambios de coordenadas. Poner eso en lugar de la 10 es cambiar una frase por otra. *Puede ser mejor frase,* porque la gravedad de Einstein sí se mide.
2. Si existiera un T′ conservado, habría dos maneras de llamar «giro» a algo. El teorema usa el que lee la gravedad; F1 usa el que medimos. *Hay que probar que son el mismo.*

*Límite común:* el teorema habla de choques completos con un gravitón de poca energía. Pasar a tres cuerdas es el residuo de su polo, y ese paso lo hago yo. Tampoco reparte nada por lados.

## 5. ¿Más corta y mejor?

**La cuenta.** Mismas marcas para las dos. *Trozos* = cada cosa distinta dentro de una fila; el reparto está en el programa.

| | Tercera: filas | trozos | Borrador: filas | trozos |
|---|---:|---:|---:|---:|
| Impuesto | 15 | 30 | **9** | **17** |
| Extrapolado | 2 | 2 | 3 | 3 |
| Total | 17 | 32 | **12** | **20** |

- **No hay que leer los números finos.** core-d8join contaba 16 y 16. De su lista de 16 salen tres de verdad: el lazo de bosones y fermiones, la partícula sin giro ajena al giro, y el producto de lados. La 10 entraba y ha vuelto a salir (R15241). *Son 13 con su reparto;* aquí salen 12 porque agrupo dos parejas de filas y separo la antipartícula.
- **Lo sólido** es la clase de lo que se va: reglas de superficie, fantasmas, Q, representantes y descartes.

**¿Es la 11 más débil que la premisa 3?** *Sola, sí. Con 9 y 12, no en lo que da.*

| | Premisa 3, con la 4 | 9, 11 y 12 |
|---|---|---|
| Quién mira | todos los observadores | uno, muy rápido |
| Giro y empujón locales por lados | el giro se impone, también hacia el tiempo | *los dos se deducen,* en la forma del observador rápido |
| Reglas de superficie | impuestas | no se nombran |
| Relatividad | impuesta a la superficie | pedida a los choques |
| Unión en un punto | con momento cero | impuesta, también con p⁺ pequeño no nulo |
| ¿Alguien lo ha visto? | no | la 9, a baja energía; la 11 y la 12, no |

- **La 11 sola pide menos,** y hay un ejemplo: 6 + 6 la cumple y no cumple la premisa 3 (R15186).
- **Las tres juntas devuelven la premisa 3 en la forma del cono de luz.** *Por eso no digo que desaparezca: pasa a ser consecuencia.* Que devuelvan la forma para todos los observadores no está probado, y no se usa.
- «Longitud = p⁺» ya lleva dentro la relatividad a lo largo del vuelo. *Es la premisa 3 vista por un observador, no un hecho nuevo.*

**Veredicto (R15204).** Es una lista *mejor explicada,* no una ley gratis. Impone menos y pone más en la relatividad de los choques. *Las condiciones 1, 2, 4, 11 y 12 siguen diciendo a mano qué es la cuerda.* Y tiene menos lectores que la tercera edición: Astra ha leído partes de aquella y ninguna de esta.

## 6. Qué hacer según lo que venga

| Resultado | Qué pasa con este borrador |
|---|---|
| Astra no encuentra un fallo | sustituye a la tercera edición |
| core-lasttwo deduce la 10 o la 12 | *hecho con la 10* (R15241); la 12 se queda impuesta |
| Cae la lista de operadores de core-review18, 2.1 | *cae el paso 1 nuevo.* La premisa 3 se vuelve a imponer para el 24 y el 12 |
| Aparece un mundo con un segundo giro conservado | R15241 cae, la 10 vuelve a la lista y el paso 1 queda como «alternativa con hipótesis» |

**Lo que se salva en todo caso (R15205).** Estos cambios valen para la tercera edición tal como está, con su propio paso 1:

1. **D = 8 con 24 + 12:** la prueba de tres líneas, 4 > 3, en lugar de lemas 1 y 2, paridad y no mezcla. Hay que citar [SLAC-PUB-4282](https://www.slac.stanford.edu/pubs/slacpubs/4250/slac-pub-4282.pdf): su ecuación 2.12 da la cota en la escritura habitual, y la he comprobado en el texto.
2. **D = 8 con 12 + 12:** 3/16 > 1/8 en lugar del lema 2 y de la no mezcla. *La paridad y el lema de álgebra se quedan.*
*Las tres frases de core-review15 (F4, «la W», «respeta las reglas») ya entraron con la integración 93.*

*La premisa 3 quedaría entonces impuesta en un solo sitio:* el paso 1.

## 7. Qué la tumbaría

| | Lo que la refuta o la deja sin objeto |
|---|---|
| 1 | que los quarks sean extremos de cuerdas abiertas en un mundo que dure: vuelve el 8 |
| 2 | que la cuerda real sea de unión fuerte: la prueba deja de aplicarse |
| 3 | ver que la fuerza cambia con el lugar o el momento, o un segundo tiempo |
| 4 | un interior con energías sin separar: vibraciones con masas seguidas |
| 5 | una vibración descartada de norma negativa en una cuerda por lo demás buena |
| 6 | una partícula sin antipartícula de igual masa |
| 7 | que la gravedad no venga de una vibración de cuerda |
| 8 | un quark o un gluón que no sea una vibración de la misma cuerda |
| 9 | que dos cuerpos caigan distinto, o que la gravedad tire distinto de un giro que de otro |
| 10, *ya deducida* | una segunda carga conservada que gire como el giro, y que la gravedad lea |
| 11 | una cuerda buena que un observador rápido no pueda cortar en trozos |
| 12 | una cuerda buena que se una en una zona y no en un punto |
| 13 | un mundo bueno con cargas que no suman cero a un lazo |
| F1 a F4 | un antiquark zurdo rápido que sienta la W, otra materia de color de una mano, o una W tan pesada como la cuerda |
| **La ley entera** | *una cuerda que cumpla la lista en D = 8, o con un lado que no sea de 24 ni de 12* |

Las filas 3, 6, 9 y F1 a F4 se prueban con experimentos. Las demás, solo con teoría. *No ver nada no confirma la ley.*

## 8. Qué impide el cambio hoy

1. **Falta Astra,** en dos puntos que señala core-review18: su lista de operadores (2.1) y la condición 10, que ahora es la prueba de core-lasttwo 1.2.
2. *Hecho en la integración 94:* R15180 a R15187, de core-review18, están en el registro.

*No impide:* core-lasttwo, que solo puede mejorar la lista. **En el lado del 8, la mano y los topes no falta nada más.** *Estado: borrador listo.*

## 9. Límites

- Sin física nueva salvo 2.2 (R15203) y la lectura de la sección 4. No reclamo novedad en ninguna.
- *No he rehecho* la sección 1 de core-partner ni la lista de core-review18. Tampoco la suma de D = 8.
- El programa usa la tabla que escribí. Si a un lema le falta una condición, no lo ve.
- Todo a orden más bajo, salvo la 13.
- Misma línea y mismo modelo que los autores. *No es una revisión de fuera.*
- **Ejecutado:** `core_law4.py` y `ruff` sobre él. Ni pytest ni Lean.

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15200 | CONDITIONAL VERDICT, draft of a fourth edition: 26, 10 and 4 with premise 3 as a consequence instead of an input, from twelve conditions (nine imposed, three observed in 4D and extrapolated) and the quark facts; needs R15080 to R15082 with the hypotheses of R15187; it does not explain the 4 and does not use 1/6 | heuristic |
| R15201 | Line by line, with the new road the survival of J, G and S, P4, non-mixing, linear closure and the surface rules are not used; short forms of lemmas 1 and 2 and the parity remain only for 12 + 12 in D = 8; the pointlike joining now also carries step 1 | symbolic, bookkeeping by code; conditional |
| R15202 | For a generally covariant theory at tree level in any D the first-order pull of gravity on particles of any mass and spin contains only the generator J, and the theory-dependent part, the only one that can mix states of equal mass, starts at second order (arXiv:1706.00759); the step to three strings is by hand | literature, with one step by hand |
| R15203 | If the whole own spin is local with level 0 on the side of 24 and 1 on the side of 12, no second own spin can hide in the interior, so D = 8 has one two-index field without asking that an extra spin has currents | symbolic, by hand; conditional on R15080 and R15082 |
| R15204 | Premise 3 does not vanish for free: one fast observer alone asks less, but with the equal pull, no second conserved turn and pointlike joining at small nonzero momentum it returns premise 3 in light-cone form; what is gained is a cause for the own spin of each side | heuristic |
| R15205 | Whatever the fate of step 1, the third edition can drop lemmas 1 and 2, parity and non-mixing for 24 + 12 in D = 8 and use that colour needs 4 against 3; premise 3 then works only in step 1 | symbolic, given R15160 to R15163 |
| R15206 | OPEN: does general covariance replace the condition that gravity reads no second conserved tensor charge? It leaves no room for it at first order, but it must be shown that the turn read by gravity is the measured one | conjecture |

**Dependencias:** R15200 de R15201, R15187, R15161, R15163, R15126, R13001 y R14963; R15201 de R15080 a R15082, R15160 a R15163 y R15180; R15202 de ninguna; R15203 de R15080 y R15082; R15204 de R15186; R15205 de R15160 a R15163 y R14792; R15206 de R15181 y R15202. Libres: R15207 a R15219.

**Enmiendas propuestas, solo si se adopta el borrador:** R14792 pasa a sustituida por R15200. R15128 pasa a sustituida por R15201, porque su recuento queda viejo. *En todo caso:* R15080 y R15181, añadir la fuente de R15202.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*; la tercera edición sigue en vigor.

## 11. Siguiente paso

Que Astra ataque la lista de operadores de core-review18 y la prueba de core-lasttwo 1.2, sobre todo su paso 1. Si aguantan, quien coordine lleva a core-law la página para el propietario y las secciones 1 y 7, como cuarta edición. *Los dos cambios de la sección 6 se pueden aplicar ya.*
