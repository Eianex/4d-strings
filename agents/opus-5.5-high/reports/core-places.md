**Decisión en 4D que cambia: el 4 y las cargas dejan de contarse como dos capítulos. Son la misma regla, usada dos veces. La gravedad entra en la regla, pero no sale de ella: la trae la cuerda desde el paso 1.**

# El puente: de un quark a cuatro dimensiones, y de ahí al átomo

> **Nota del 30 de diciembre de 2026, integración 79.** Registrado como R12960 a R12968; un autor. Repetido al integrar, con la misma salida. **PRECISIÓN:** «nada más con mano lleva color y débil» se sustituye por «con mano, solo quarks y antiquarks llevan color» (R13000).

**La regla.** La materia con mano solo es consistente si ciertas sumas dan cero. Cada suma tiene un número de *plazas*, y cada plaza la ocupa una fuerza. En D dimensiones hay **D ÷ 2 + 1 plazas**. *Mano* es si el giro acompaña o se opone al avance.

**Primer uso: cuántas dimensiones.**

1. *El número de plazas tiene que ser impar.* La antipartícula tiene las cargas cambiadas de signo. Con un número par de plazas los signos se van, y quark y antiquark de igual mano quedan iguales. Los vemos distintos: el quark zurdo siente la fuerza débil y el antiquark zurdo no.
2. *Tiene que ser menor que 3 + 2.* El color llena 3 plazas; la débil, 2. Con 5 caben las dos en una misma suma. Ahí solo cuenta el quark que siente ambas, y nadie resta.
3. Impar y menor que 5: **3 plazas**. D ÷ 2 + 1 = 3, luego **D = 4**.

| D | Plazas | ¿Impar? | Qué pasa con nuestra materia | Resultado |
|---:|---:|---|---|---|
| 2 | 2 | no | débil·débil: 3 + 1 = 4 | no |
| **4** | **3** | **sí** | color·color·color: 2 − 1 − 1 = 0, y no cabe nada más | **sí** |
| 6 | 4 | no | 2 de color + 2 débiles: queda 1 | no |
| 8 | 5 | sí | 3 de color + 2 débiles: queda 1 y nadie lo paga | no |
| 10 | 6 | no | 3 de color + 2 débiles + 1 de Y: queda 1/6 | no |

*Para seguirla:* dos dimensiones más, una plaza más. La cuerda se para en 10.

**Segundo uso: las cargas.** Ahora D = 4 y hay 3 plazas. Ponemos la hipercarga Y en una de ellas. La Y es la parte de la carga eléctrica que no viene de la fuerza débil.

1. débil·débil·Y: 3 colores × Y del quark + Y del leptón = 0. El leptón lleva −1/2, porque el neutrino es neutro. Luego el quark lleva 1/2 ÷ 3 = **1/6**.
2. color·color·Y: 2 × 1/6 − 2/3 + 1/3 = 0.
3. gravedad·gravedad·Y: la suma de todas las Y es 0. Con las masas que vemos, dice justo que **el neutrino es neutro**.
4. Y·Y·Y = 0. Dice lo mismo otra vez.

Carga eléctrica = Y más o menos 1/2: quark u, 1/6 + 1/2 = **2/3**; quark d, 1/6 − 1/2 = **−1/3**; electrón, −1/2 − 1/2 = **−1**.

**Y el átomo.** Protón: 2/3 + 2/3 − 1/3 = 1. Con el electrón, **0**. Eso es la suma 1 y ninguna otra. El neutrón es neutro porque lo es el neutrino.

**La gravedad.** La cuerda cerrada la trae siempre: es su primera vibración, ya en el paso 1. En estas sumas ocupa las plazas de dos en dos. La regla exige que encaje; no la crea.

**Lo que no sale de aquí:** que haya color, fuerza débil y tres colores; tres familias; las masas; la intensidad de las fuerzas. Y un aviso: *las cargas las fijan las sumas, no la cuerda*. Un mundo sin cuerdas daría las mismas.

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12960 a R12968, solo propuestas. Rama `opus-5.5-high/core-places`. Un autor, sin revisar. Programa: [core_places.py](../scripts/core_places.py), un segundo, exacto; salida en [core_places.txt](../data/core_places.txt). Casi todo es física conocida puesta en orden. No reclamo novedad ni he buscado antecedentes de la regla «impar y menor que 3 + 2».

## 1. Veredicto

**Una regla, dos usos.** No es una sola deducción.

- *Lo que las une.* El número de plazas decide las dos cosas. Que sea impar da la mano. Que sea 3 deja que el color cierre solo y obliga a cada carga.
- *Lo que las separa.* El primer uso necesita la cuerda cerrada, porque solo así D = 8 queda sin pagador. El segundo necesita un fotón sin masa y las piezas de una familia.
- *La gravedad es un tercer dato.* No sale de contar plazas.

**Lo primero que falla:** D = 6 no cae por las sumas. Una familia entera las cumple con niveles 3, 1 y 3 para color, débil e Y. Lo echa solo la paridad de las plazas, es decir, el dato «quark distinto del antiquark». Quien no use ese dato se queda con 4 y 6.

## 2. Impuesto, observado, deducido

| Enunciado | Tipo |
|---|---|
| Cuerda cerrada débil, espacio plano, interior normal | IMPUESTO (las frases de `core-trunk`) |
| Hay color con tres cargas y fuerza débil con dos | OBSERVADO |
| Un quark zurdo siente la débil y su antiquark zurdo no | OBSERVADO |
| El color no tiene mano neta; nada más con mano lleva color y débil | OBSERVADO |
| **D = 4** | **DEDUCIDO** |
| Fotón sin masa | OBSERVADO |
| Las piezas son las mínimas (u, d, L, e) | IMPUESTO aquí; en `core-family` sale de cargas enteras y nivel 1 |
| La Y del quark no es cero | OBSERVADO |
| Neutrino neutro, si hay neutrino diestro | OBSERVADO |
| **1/6, 2/3, −1/3, −1/2, −1** | **DEDUCIDO** |
| **Átomo de hidrógeno neutro** | **DEDUCIDO**; medido con gran precisión |
| Gravitón | DEDUCIDO de la cuerda cerrada, no de las plazas |

## 3. Por qué «impar» y «mano» son lo mismo

*Simbólico, a mano.* Una partícula y su antipartícula son el mismo campo. Deben sumar lo mismo. Con n plazas, cambiar el signo de las cargas multiplica por (−1)ⁿ. Luego la mano de la antipartícula cambia exactamente cuando n es impar.

Se comprueba por el otro camino: la antipartícula cambia D/2 − 1 signos del espín. Ese número y D/2 + 1 tienen la misma paridad. Es el paso 1 de `core-d8check`, dicho en plazas.

**Por qué una sola plaza de color o de débil no sirve.** Las cargas de un triplete suman cero, y las de un doblete también. Color y débil juntos piden por lo menos 2 + 2 = 4 plazas. *En D = 4 no caben juntos en ninguna suma.* Por eso basta que cada uno cuadre por separado.

**Quién paga en D = 8.** El único campo que compensa paga por lotes. Si pagara color³ × débil² pagaría también color³ × gravedad², que ya vale cero. Luego no paga nada. *Esto no depende de las cargas Y: ninguna elección lo arregla.* Ya estaba en R8300, R12522 y R12780.

**En D = 6** el mismo programa encuentra los niveles 3, 1 y 3. Coincide con R8386, obtenido por otro camino. Es la comprobación de que el programa sabe decir que sí.

## 4. Qué fija las cargas

Cinco maneras de llenar 3 plazas: CCC, CCY, WWY, GGY, YYY (color, débil, gravedad, hipercarga). Llamo q a la Y del quark y cuento todo en partículas zurdas.

1. CCY da u + d = −2q. WWY da L = −3q. GGY da e = 6q.
2. Escribo u = −q + t y d = −q − t. YYY queda **18 q (3q − t)(3q + t) = 0**.
3. Hay dos salidas:
   - t = ±3q: son las cargas observadas. El signo solo decide cuál se llama u.
   - q = 0: el quark no lleva Y, u = −d y los leptones tampoco llevan. La excluye la carga del electrón diestro.

| Hipótesis que quito | Qué pasa |
|---|---|
| La gravedad | **Nada, si las cargas son fracciones.** La ecuación pasa a ser v³ + x³ = 1, el teorema de Fermat para cubos. Con números irracionales sí hay más soluciones ([Lohitsiri y Tong](https://arxiv.org/abs/1907.00514), abierto) |
| CCY, WWY o YYY | con las otras tres queda una familia continua de cargas reales |
| «No hay neutrino diestro» | entra un número libre: Y + a × (B − L). Se vuelve a fijar si el neutrino es neutro |
| Fotón sin masa | las cargas quedan sueltas. Ejemplo: 0, 1, 1, 2 y 14 para Q, u, d, L y e; el campo de la cuerda las paga y el coste no pasa de 7/12. Esa fuerza tendría masa |
| Una sola familia | con tres, cada una podría llevar otra carga: la diferencia de dos números leptónicos también da cero ([Foot, Lew y Volkas](https://arxiv.org/abs/hep-ph/9209259), resumen). Que quarks y neutrinos se mezclen lo impide |

**El factor común.** Las sumas dan 1 : −4 : 2 : −3 : 6 y nada más. El tamaño lo pone la fuerza débil, que separa las dos caras de un doblete en +1/2 y −1/2. Para que el electrón, el u y el d tengan pareja de la otra mano con igual carga hace falta 3q = 1/2.

**El camino más corto: pedir masas.**

1. Si cada partícula cargada tiene pareja, CCY se cumple sola.
2. GGY vale 1/2 − 3q, que es *la carga del neutrino*.
3. YYY vale (1/2 − 3q)³, *la misma carga al cubo*.

Las dos últimas sumas dicen una sola cosa: el neutrino es neutro.

**El átomo.** Protón más electrón vale 3q + L: es WWY, sin usar las demás. Neutrón más neutrino vale lo mismo. Lo medido para la carga del neutrón es (−0,2 ± 0,8) × 10⁻²¹ veces la del electrón ([PDG](https://pdglive.lbl.gov/DataBlock.action?node=S017Q), abierto). Si hubiera B − L en el fotón, el hidrógeno seguiría siendo neutro y el neutrón no.

## 5. ¿Es circular? La cadena más corta

| Flecha | Hipótesis |
|---|---|
| un quark observado → D = 4 | cuerda cerrada débil; quark ≠ antiquark; color equilibrado; nada más con color y débil |
| D = 4 → faltan dos antiquarks | color³: 2 − 1 − 1 = 0, y tomar las piezas más sencillas |
| → falta un leptón doble | débil·débil·Y, si q no es cero |
| → falta el electrón diestro | gravedad·gravedad·Y: 2 × (−3q) + e = 0 obliga a e ≠ 0 |
| familia → 1/6, 2/3, −1/3, −1/2, −1 | fotón sin masa, el que iguala las dos manos; neutrino neutro |
| cargas → átomo neutro | que tres quarks se junten |

**No es circular:** se entra con *un* quark. L y e no se ponen. Hacen falta por lo menos cuatro compañeros, y con cuatro solo hay una solución. Con un (3̄, 2) en lugar de los dos antiquarks sale el espejo exacto, que ya estaba excluido.

**Lo que sí se mete:** «las piezas más sencillas». La cuerda no lo garantiza. `core-family` lo cambia por cargas enteras a nivel 1, k_Y entre 1 y 8/3 y ninguna fuerza oculta que ate.

**Y el dato se ha medido en 4D.** El resultado dice que nuestros quarks y D = 4 van juntos, no por qué hay cuatro.

## 6. Qué añade la cuerda y qué no

| Añade | No añade |
|---|---|
| La gravedad, siempre, desde el paso 1 | Las cargas: salen igual sin cuerda |
| El tope de 10 dimensiones | Que haya color y fuerza débil |
| Un único pagador, por lotes: cierra D = 8 | Que Y tenga fotón sin masa |
| Un coste de cada pieza que no pasa de 1: Q 3/5, u 3/5, d 2/5, L 2/5, e 3/5 | El número de familias |

Sin cuerda, en una teoría de campos, D = 8 podría salvarse con varios pagadores elegidos a mano. *Por eso la cuerda hace falta para el 4 y no para el 1/6.*

**Relación con 1/72 y 1/144:** ninguna. Este 1/6 es 1/2 repartido entre tres colores. El 1/6 de la energía es otra cuenta, y aquí no he encontrado un lazo.

## 7. Correcciones

- **Al encargo:** la gravedad no es necesaria para las cargas, si son fracciones. «Fijan las cinco cargas» necesita además q ≠ 0.
- **Al encargo:** «en D = 8 quedan dos plazas» es la mitad de la razón. La otra mitad es que 4 y 6 plazas, pares, no distinguen quark de antiquark.
- **A `core-family`, sección 4 (R12246, R12247):** el número de dobletes débiles tiene que ser par ([condición de Witten, citada en Bär y Wiese](https://arxiv.org/abs/hep-ph/0105258), abierto). Dos de los cuatro ejemplos no la cumplen tal como están escritos: el de medias cargas tiene 9 y el de sextos 3. *Duplicados sí valen*, así que la conclusión no cambia. En la regla n_L = n_Q − 2z hay que añadir que **z es par**.

## 8. Límites

- La regla «un solo pagador» se hereda de `core-d8check`; aquí solo se comprueba con la familia observada. Con branas no vale.
- La fila D = 10 usa las cargas observadas; las demás filas caen con cualquier carga (en D = 6, por la mano).
- La exclusión por masas supone que un solo Higgs empareja las dos manos.
- De Geng y Marshak (1989) solo he abierto la ficha; de [Minahan, Ramond y Warner (1990)](https://inspirehep.net/literature/279403), el resumen, que ya da las dos soluciones. La unicidad la he leído en Lohitsiri y Tong y la he rehecho a mano.
- **Ejecutado:** `core_places.py` entero y `ruff` sobre él. Ni pytest ni Lean. Ninguna cuerda construida.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12960 | The sums have D/2 + 1 places, and the antiparticle changes hand exactly when that number is odd: a quark unlike its antiquark needs an odd number of places | symbolic, by hand; restates the CPT step of R8380 |
| R12961 | Colour takes three places and the weak force two, so five places hold both and only the quark doublet counts; odd and below 3 + 2 leaves three places, D = 4 | symbolic; needs a closed string with one two-form, balanced colour and no other handed matter with both; uses R12780 |
| R12962 | One observed family, left minus right: all sums vanish in D = 4, one two-form pays them in D = 6 at levels (3, 1, 3), and none can in D = 2, 8 and 10 | symbolic, exact code; agrees with R8386 |
| R12963 | For the five pieces of a family the three-place sums give 18 q (3q - t)(3q + t) = 0: the observed hypercharges up to one factor, or q = 0 | symbolic; literature, arXiv:1907.00514 |
| R12964 | The gravity sum is not needed for the charges if they are fractions (Fermat for cubes); with a right neutrino Y + a (B - L) is left and a neutral neutrino fixes it | literature, arXiv:1907.00514; recomputed |
| R12965 | With a partner of the other hand for each charged particle the gravity sum equals the charge of the neutrino and the Y^3 sum its cube; hydrogen is neutral by the weak-weak-Y sum alone | symbolic, by hand |
| R12966 | One quark doublet with Y not 0 and balanced colour needs at least two antitriplets, one doublet and one singlet: the rest of a family | symbolic, by hand; minimality is a hypothesis |
| R12967 | Correction to R12246 and R12247: weak doublets must be even, so the half and sixth examples hold only doubled, and z is even in n_L = n_Q - 2z | symbolic; literature, hep-ph/0105258 |
| R12968 | Verdict: one rule used twice, for D and for the charges, not one deduction; gravity comes from the closed string and the charges do not need the string | verdict |

R12969 a R12979 quedan libres.

**Mapa.** El puente de la ley: **vivo**, una regla con dos usos. Ninguna cuerda cambia de estado.

## 10. Siguiente paso

Pasar la primera página al texto de la ley y añadir a R12246 y R12247 la nota de los dobletes pares. La pregunta que queda, y que este camino no toca: por qué hay una fuerza que ocupa 3 plazas y otra que ocupa 2.
