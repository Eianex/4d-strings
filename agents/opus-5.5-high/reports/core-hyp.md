**Decisión en 4D que cambia: la ley pasa de cuatro hipótesis impuestas a dos palabras impuestas, «cerrada» y «poco». Las demás piezas de H1 a H4 se observan en nuestro mundo o se deducen. La frase no cambia.**

# core-hyp: ¿cuánto impone de verdad la ley?

> **Nota del 30 de diciembre de 2026, integración 81.** **CORRECCIÓN a la sección 4** (`core-weakall`, R13240 y R13244): sus dos ejemplos de cuerda fuerte no abren D = 8, porque el instantón pequeño ocupa cuatro direcciones y allí solo hay dos. «Poco» se parte: floja por fuera, observada; floja por dentro, impuesta, y la frase de las 4 dimensiones no la usa.

> **Nota del 30 de diciembre de 2026, integración 80.** Registrado como R13140 a R13150; un autor, casi todo a mano. Repetido al integrar, con la misma salida. «Energías separadas» (R13141), el eslabón más débil, **se sostiene con hipótesis** en `core-review3` (R13225): espacio e interior en producto, una fuerza de largo alcance normalizable y una primera corrección finita. Que una fuerza que se siente hace normalizable el vacío del interior se daba aquí por hecho; allí se argumenta.

## Una página para el propietario

**La frase, sin tocar.**

> Hay una cuerda cerrada que interactúa poco. En su mundo el color está equilibrado y, con mano, solo lo llevan quarks y antiquarks. Si allí los quarks zurdos sienten la fuerza débil y ningún antiquark zurdo la siente, ese mundo tiene 4 dimensiones.

**Qué pregunto.** Al lado de la frase teníamos cuatro hipótesis más. Las parto en 15 piezas y a cada una le pregunto: ¿se ve?, ¿sale de otra?, ¿qué se rompe sin ella?

**Paso 1. Lo que ya vemos.** Nuestro mundo es plano, igual en todas partes y dura.

- Mide 6 · 10⁵⁹ longitudes de cuerda, y no vemos que se curve.
- Para colar una dimensión de más, la intensidad de las fuerzas tendría que cambiar por completo en cada latido de la cuerda. Vemos un cambio menor que 10⁻⁶⁷ por latido.
- No hace falta que dure *siempre*. El número de dimensiones es entero: no se mueve un poquito.

**Paso 2. Lo que sale de «poco».** El interior tiene energías separadas, como los peldaños de una escalera.

1. Cada peldaño del interior da una copia pesada del gluon.
2. Todas las copias tienen la misma carga de color.
3. Sin peldaños separados habría infinitas copias. Dos gluones que chocan las producirían sin límite.
4. Eso no es interactuar poco. *Luego los peldaños están separados.*

**Paso 3. Lo que sale del espín.** Hay fermiones, así que un lado de la cuerda lleva un juego de compañeros de espín. Con dos juegos no cabrían más de 3 dimensiones. *Luego hay uno como mucho.*

**Paso 4. Lo que es solo una manera de hablar.** «Un solo vacío»: dos vacíos son dos mundos que no se tocan ni con la gravedad. Hablamos del nuestro.

**Lo que queda impuesto.**

| Palabra | Qué pone | Qué pasa sin ella |
|---|---|---|
| **cerrada** | la cuerda no tiene extremos | con extremos hay *dos* campos que pagan, y la suma ya no prohíbe 8 dimensiones |
| **poco** | cada corrección pesa menos que la anterior, a toda distancia | pueden aparecer un segundo campo que paga o una dimensión escondida |

Medimos que nuestras fuerzas son flojas, pero «poco» pide más: que la cuerda sea floja también dentro del interior.

**Lo que esto no hace.** No explica por qué hay cuatro dimensiones. Tampoco demuestra que exista una cuerda así que dure con la supersimetría rota: eso sigue siendo lo primero que falla.

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13140 a R13150, solo propuestas. Rama `opus-5.5-high/core-hyp`. Un autor, sin revisar. Programa: [core_hyp.py](../scripts/core_hyp.py), unos segundos, 16 comprobaciones; salida en [core_hyp.txt](../data/core_hyp.txt). Sin cuerdas nuevas ni barridos. Casi todo es física conocida puesta en orden; no reclamo novedad.

## 1. La tabla

«Observada» quiere decir *medida en nuestro mundo*, igual que H5 a H7. Al comparar con mundos de otra D se les pide lo mismo.

| | Pieza | Tipo | Por qué | Ejemplo más simple de que hace falta |
|---|---|---|---|---|
| H1 | plano | **OBSERVADA** | curvatura < 10⁻¹¹⁹; una dirección de más pide 3/2 | – |
| H1 | uniforme, con un solo tiempo | **OBSERVADA** | relatividad especial | quarks pegados al borde de un espacio mayor |
| H1 | sin bordes | **DEDUCIDA** de «uniforme» | un borde distingue unos puntos de otros | el mismo |
| H1 | intensidad constante | **OBSERVADA** hasta 5 · 10⁻⁶⁸ por tiempo de cuerda | D = 11 pide una variación de 1 | cuerdas con más de 10 e intensidad que rueda, [hep-th/0611317](https://arxiv.org/abs/hep-th/0611317) |
| H1 | dura | **OBSERVADA** el tiempo suficiente; «siempre» **no hace falta** | sección 2 | – |
| H2 | **poco, a toda distancia** | **IMPUESTA** | lo medido es solo 1/α de 12 a 50, con hipótesis sobre partículas que faltan | Hořava y Witten; instantón pequeño (sección 4) |
| H2 | primer orden | **DEDUCIDA** de «poco» | D, manos y número de pagadores son enteros | – |
| H2 | un juego de compañeros como mucho | **DEDUCIDA** de H1, para D ≥ 4 | con dos juegos, 2D ≤ 6 | – |
| H3 | **no hay extremos** | **IMPUESTA**, una sola vez | sección 5 | tres pilas de hojas en D = 8 (R13085) |
| H3 | quarks, fuerzas y gravedad son cuerda cerrada | **DEDUCIDA** de la anterior | no hay otra cosa | – |
| H3 | un solo lado con compañeros | **DEDUCIDA** (R12686) | R11000 | – |
| H4 | probabilidades positivas | **OBSERVADA** como regla general; *extrapolada* a la masa de la cuerda | sección 6 | D = 11 con interior −3/2 |
| H4 | energías separadas | **DEDUCIDA** de «poco» y de que la fuerza se siente | sección 3 | tubo sin fin (sección 3) |
| H4 | un solo vacío | **DEDUCIDA**: es la definición de «su mundo» | sección 6 | dos mundos sumados |
| *nueva* | el interior no cambia la escala de nuestro espacio | **DEDUCIDA** a primer orden en curvatura | sección 7 | Randall y Sundrum |

**Cuenta.** 15 piezas: 2 impuestas, 5 observadas, 8 deducidas. Las dos impuestas ya están dichas en la frase. H5 a H8 de `core-review2` no cambian.

## 2. ¿Basta un mundo que dura mucho? (*orden de magnitud*)

| | Lo que haría falta para D = 11 | Lo que se ve | Margen |
|---|---:|---:|---:|
| Curvatura, en unidades de cuerda | 3/2 | 3 · 10⁻¹²⁰ | 10¹²⁰ |
| Cambio de α por tiempo de cuerda | 1 | 5 · 10⁻⁶⁸ | 10⁶⁷ |

- La primera fila compara órdenes: el contenido se desplaza en curvatura por α′, con un factor de orden 1 que no calculo.
- La segunda sale de c = 3D/2 + 6α′V² = 15, con V el ritmo del dilatón. Uso α cambia menos de 2,1 · 10⁻¹⁸ al año, [2010.06620](https://arxiv.org/abs/2010.06620), y H₀ de [1807.06209](https://arxiv.org/abs/1807.06209) (resúmenes).
- *Para la suma basta.* El número neto de quarks con mano es entero y las sumas tienen que salir en cada momento, no al final de los tiempos.
- «Sin taquiones» también queda observado a esa escala. En cuerda cerrada no hacía falta para quitar el 8.

**Lo que no arregla.** «Dura» sale de las hipótesis *del argumento*. La causa sigue sin conocerse, y no tenemos ninguna cuerda que lo cumpla (R12688).

## 3. Energías separadas

**La pista del encargo, «la gravedad es finita, luego las energías son discretas», no basta.** Contraejemplo conocido: un interior compacto con un punto singular. La gravedad es finita, el interior es finito, y aun así hay un continuo por encima de un escalón. [Seiberg y Witten, hep-th/9903224](https://arxiv.org/abs/hep-th/9903224) (resumen) describen un continuo así en otra teoría de superficie. Nace de un tubo sin fin, y en el caso de cuerdas la intensidad crece tubo adentro (*conocido*). Eso ya no es «poco a toda distancia».

**El argumento que sí funciona** (*simbólico, a mano; no usa geometría*). Supone el producto «nuestro espacio × interior» (sección 7).

1. La fuerza se siente: g₄ no es cero. En cuerda cerrada el gluon es la corriente de color por el vacío del interior, luego ese vacío tiene norma finita.
2. Cada estado neutro del interior, de coste h por lado, da una copia del gluon con α′M² = 4h (R12683). Si el continuo lleva carga, la corriente de color actúa igual sobre él.
3. La amplitud «dos gluones → un par de copias» a nivel árbol queda fijada por la simetría de color. Es la misma para todas las copias de igual masa.
4. La probabilidad total es una suma de términos positivos: no se cancelan. Es proporcional al número de copias accesibles.
5. Con un continuo ese número es infinito. Por unitariedad, la corrección de un lazo también lo es. Contradice «poco».

*Ejemplo en un círculo de radio r.* Copias hasta la energía E: 2Er. Si se fija nuestra g₄, la producción crece como r. Si se fija la g₅ de cinco dimensiones, g₄² = g₅² ÷ (2πr) se hace cero y la fuerza no se siente. No hay tercera salida.

Vale igual con gravitones en lugar de gluones. Por eso no depende de «cerrada» más que en el paso 1. *Mejora R12684*, que avisaba de posibles cancelaciones: en la producción no las hay.

**Qué se rompe en la suma de D = 8.** El argumento usa que una función de peso 2 sin E₂ no tiene término constante. Con un continuo la función puede dejar de ser holomorfa. *Ejemplo:* E₂ − 3 ÷ (π Im τ) es de peso 2 y su término constante es 1. En palabras: la carga puede escaparse por el tubo. No he construido una cuerda de D = 8 que lo haga.

## 4. Por qué «poco» no sale de lo medido

- **Hořava y Witten**, [hep-th/9510209](https://arxiv.org/abs/hep-th/9510209) (resumen): la cuerda fuerte abre una dirección undécima. Nuestras fuerzas, en los bordes, pueden seguir flojas (R12547).
- **Instantón pequeño en D = 6.** En ese punto aparecen cuerdas sin tensión, que pueden unir fases distintas, [hep-th/9603003](https://arxiv.org/abs/hep-th/9603003) (resumen). En E8 una de esas fases trae *otro campo de dos índices*, es decir, otro pagador, y cambia la materia con mano (*conocido; no lo he abierto en detalle*). Es justo lo que el argumento de D = 8 necesita que no pase.

**Se podría pedir algo menos** (*heurístico*). La suma solo necesita que el mundo se pueda llevar a intensidad baja sin cruzar un punto así, porque los enteros no cambian por el camino. Pero «energías separadas» usa «poco» entero, así que no gano una palabra.

Con cuerda fuerte el mundo conocido más alto es 11, impar: sin mano. No conozco un D = 8 fuerte con nuestro quark, ni una prueba de que no exista.

## 5. «Cerrada» es una sola elección

Las tres piezas de H3 no son independientes. La elección es: *¿los dos lados de la cuerda son iguales?*

| Lados | ¿Puede haber extremos? | ¿Dónde vive nuestro quark? |
|---|---|---|
| Solo uno con compañeros | **no**: un extremo refleja un lado en el otro, y 26 no es 15 | en la cuerda cerrada, con sus fuerzas y la gravedad |
| Los dos con compañeros | sí | no cabe en la cerrada (R11000): tiene que estar en los extremos |
| Ninguno | sí | no hay fermiones |

- La gravedad es cuerda cerrada en los dos casos: dos extremos que se tocan se cierran. Eso no se impone nunca.
- *Aviso.* A primer orden no hay extremos en el primer caso. [Polchinski, hep-th/0510033](https://arxiv.org/abs/hep-th/0510033) (resumen) argumenta que cuerdas SO(32) *largas* sí pueden tenerlos. No es un estado ligero, así que no da quarks.
- No he encontrado ninguna medida que decida entre las dos primeras filas. *Sigue impuesta.*
- `core-branes` ya mostró que en un interior plano el segundo caso no dura en D = 8. No añado nada ahí.

## 6. Las otras tres

**Un juego de compañeros como mucho** (*simbólico, a mano*). Un segundo juego que también sea regla de la superficie obliga a esto:

1. Por relatividad, el compañero de cada dirección bajo la segunda regla es otro vector χ. Si fuera el mismo ψ multiplicado por un número, las dos reglas no podrían ser independientes: el producto cruzado daría cero solo si ese número es cero, y entonces la segunda no mueve la dirección.
2. ψ y χ son campos libres: cada dirección gasta 1 + 1/2 + 1/2 = 2.
3. Con dos juegos el total es 6 (R12000). Luego 2D ≤ 6: **D ≤ 3**. Si además aparece una segunda copia de cada dirección, 3D ≤ 6: D ≤ 2, como en R12003.
4. Con tres o más juegos el total es 0. No cabe nada.

Usa que el resto del interior no tiene contenido negativo. Los juegos N = 2 o 4 *del interior* son otra cosa: son simetrías, no reglas. Contienen uno, no cambian el 15 y no estorban.

*Resquicio:* reglas de espín mayor que 2, las cuerdas W. Lo que sé es que su espectro equivale al de cuerdas ordinarias con contenido distinto, [hep-th/9204093](https://arxiv.org/abs/hep-th/9204093) (resumen). No conozco ninguna que suba el 10. Aquí «cuerda» quiere decir *sin* esas reglas.

**Probabilidades positivas** (*simbólico*). Con D = 11 al interior le toca 15 − 33/2 = −3/2. Entonces hay un estado con norma (2/3)(−3/2) = −1, siempre, a masa 2 ÷ √α′. Sería una probabilidad negativa. Nadie ha visto ninguna, pero tampoco nadie ha medido a esa masa: es la mecánica cuántica extendida, no una hipótesis de esta ley.

**Un solo vacío** (*conocido*). En un interior de norma positiva y energías separadas, un operador de coste cero no cambia de un punto a otro. Si hay dos, se combinan en proyectores P₊ y P₋ con P₊P₋ = 0. Cada superficie conexa vive entera en uno. Los dos mundos no intercambian ni gravitones, y cada uno tiene su campo pagador y sus sumas. Es lo que explican Hellerman y otros, [hep-th/0606034](https://arxiv.org/abs/hep-th/0606034) (resumen). Se puede quitar de la lista.

## 7. Una pieza que nadie había escrito

R8340 supone que el mundo entero es *nuestro espacio × interior*. Podría no serlo: la escala de nuestro espacio podría depender del punto interior, e^{2A(y)}. En [Randall y Sundrum, hep-th/9906064](https://arxiv.org/abs/hep-th/9906064) (resumen) eso da gravedad finita y energías sin hueco.

**En cuerda cerrada débil no pasa, a primer orden en curvatura** (*simbólico, para D ≥ 4*). Hipótesis: interior completo y sin fuentes con tensión.

1. La ecuación de nuestras direcciones es: divergencia de (e^{DA − 2Φ} ∇A) = 0. Los campos con índices solo internos no entran.
2. La multiplico por e^{−2A}. Queda 2 e^{(D−2)A − 2Φ} |∇A|² = término de borde.
3. e^{(D−2)A − 2Φ} es justo la densidad de 1/G. Si G no es cero, su integral es finita.
4. Con un corte suave de tamaño R, el término de borde baja como 1/R². Luego ∇A = 0.

El caso de Randall y Sundrum, A = −ky, no cumple la ecuación: necesita una energía en el espacio y una hoja con tensión. *No he incluido correcciones de curvatura de orden mayor.*

## 8. Lo primero que falla, y límites

1. **La existencia.** Ninguna cuerda guardada tiene un vacío demostrado que dure con la supersimetría rota (R12688). Esta tabla no lo toca.
2. **«Observada» es medida en D = 4.** La ley compara mundos *como el nuestro* en esas piezas. Quien quiera hablar de todos los mundos posibles tiene que volver a imponerlas.
3. **«Poco» carga con más.** Ahora sostiene «primer orden» y «energías separadas». Si cae, caen las tres.
4. La sección 7 vale a primer orden. Si falla, vuelve una pieza impuesta: «no se mezclan».
5. La lista no prueba que «cerrada» y «poco» sean independientes ni mínimas.
6. De los artículos citados he abierto solo los resúmenes.

## 9. Correcciones a informes anteriores

- **`core-review2`, sección 2:** «Impuestas: H1 a H4» pasa a «impuestas: *poco* y *cerrada*». Falta en su lista la pieza de la sección 7.
- **`core-trunk`, R12687:** las cuatro frases impuestas quedan en una, la (a). «Un interior continuo es otra dirección sin fin» no es siempre cierto: un tubo da un continuo por encima de un escalón y no se cuenta como dirección.
- **Al encargo, punto 1:** la gravedad finita sola no da energías separadas.
- **Al encargo, punto 7:** correcto, con los márgenes de la sección 2.

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13140 | Of the fifteen pieces of H1 to H4 only two stay imposed, 'closed' and 'weak at every distance', both already in the sentence; the rest are observed in our world or deduced | verdict, uses R13141 to R13149, R12686; updates R12687 and R13080 |
| R13141 | Separate inner energies follow from weak coupling and a force of non-zero strength: every inner state gives a copy of the gluon with the same colour amplitude, and pair production sums them without cancellation | symbolic, by hand; needs the product form; sharpens R12684 |
| R13142 | A finite strength of gravity does not by itself give separate inner energies: an infinite throat at a singular point of a compact interior gives a continuum above a gap | literature, hep-th/9903224 (abstract) for the continuum; the string throat is known physics |
| R13143 | A continuum breaks the weight argument of D = 8: E2 - 3/(pi Im tau) has weight 2 and constant term 1 | symbolic, example only; no D = 8 string shown |
| R13144 | Lorentz invariance allows at most one gauged set of spin partners per side for D >= 4: two sets ask 2D <= 6 and three or more leave no room | symbolic, by hand; uses R12000; constraints of spin above 2 not covered |
| R13145 | Flat, uniform and constant are observed far beyond need: D = 11 asks a drift of alpha of order 1 per string time against 5e-68 seen, and curvature 3/2 against 3e-120; lasting for ever is not needed for D = 4 | order of magnitude; 2010.06620, 1807.06209 (abstracts) |
| R13146 | For D above 10 there is always a state of negative norm at alpha' M^2 = 4, of norm -1 in D = 11 | symbolic |
| R13147 | 'One vacuum' is not a hypothesis: operators of weight zero split the theory into worlds that exchange nothing, each with its own two-form and sums | literature, hep-th/0606034 (abstract) |
| R13148 | 'Quarks, forces and gravity are closed' and 'one side has partners' are one choice: a surface with partners on one side only has no edges at lowest order, and with partners on both sides the quark must sit on edges | symbolic, uses R11000; long open SO(32) strings aside, hep-th/0510033 (abstract) |
| R13149 | With a complete interior, no sources and finite Newton constant the scale of our space cannot depend on the inner point, for D >= 4 at leading order in curvature: the product form used by R8340 is deduced | symbolic, leading order |
| R13150 | 'Weak' is not implied by the measured strengths: a strong string can open a direction or gain a second two-form while our forces stay weak | literature, hep-th/9510209, hep-th/9603003 (abstracts); uses R12547 |

R13151 a R13159 quedan libres.

**Mapa.** Ley, paso 3: *vivo*, con dos palabras impuestas en vez de cuatro hipótesis. Ninguna cuerda cambia de estado.

**Ejecutado:** `core_hyp.py` entero (16 de 16) y `ruff` sobre él. El programa comprueba cuentas, ecuaciones y números; los argumentos de las secciones 3, 5 y 6 son a mano. Ni pytest ni Lean.

## 11. Siguiente paso

Que otro modelo ataque R13141, que es la deducción que más quita: *¿hay una cuerda cerrada débil a toda distancia, con color de intensidad no nula y un continuo en el interior?* Un solo ejemplo devolvería «energías separadas» a lo impuesto.
