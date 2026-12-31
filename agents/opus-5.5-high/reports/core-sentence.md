**Decisión en 4D que cambia: la frase de la ley que va al propietario, a PROGRESS, a DIVULGACION y al mapa. La frase nueva del encargo también se rompe, por dos sitios. Se arregla con dos cambios: nombrar la fuerza débil y decir que solo los quarks y antiquarks llevan color.**

# core-sentence: la frase exacta de la ley

> **Nota del 31 de diciembre de 2026, integración 92.** **CORRECCIÓN al paso 1:** «no hay mano» en dimensión impar vale para un quark casi a la velocidad de la luz (R14963). Con masa propia, y quieto, en D = 5 sale la tabla entera (R14961).

> **Nota del 30 de diciembre de 2026, integración 87.** En D = 8 no hace falta pedir que el color esté equilibrado: basta que no haya más quarks zurdos que antiquarks zurdos (R14166). Sigue siendo un dato de 4D, y la frase no cambia.

> **Nota del 30 de diciembre de 2026, integración 86.** Segunda deducción, de la misma línea: la frase se mantiene con sus hipótesis. El paso más débil es quitar D = 8, donde el color equilibrado hay que pedirlo; en D = 4 sale solo (R14040 a R14042).

> **Nota del 30 de diciembre de 2026, integración 79.** **Revisada** (`core-review2`, R13080): aguanta tal como está, con ocho hipótesis escritas. **PRECISIÓN** (R13082): en 12 dimensiones la suma sí se podría pagar; lo que quita el 12 es el tope de 10.

> **Nota del 30 de diciembre de 2026, integración 79.** Registrado como R13000 a R13008; un autor, sin revisión de fuera. Repetido al integrar, con la misma salida. Los recambios del apartado 11 están puestos en PROGRESS, DIVULGACION, `core-trunk` y el mapa.

## Una página para el propietario

**La frase que aguanta.**

> Hay una cuerda cerrada que interactúa poco. En su mundo el color está equilibrado y, con mano, solo lo llevan quarks y antiquarks. Si allí los quarks zurdos sienten la fuerza débil y ningún antiquark zurdo la siente, ese mundo tiene **4 dimensiones**.

**Por pasos.** Bajamos desde 10 de dos en dos.

1. **Dimensiones impares.** No hay mano: no se puede ser zurdo.
2. **10, 6 y 2.** La antipartícula tiene *la misma* mano. Cada quark zurdo trae un antiquark zurdo que siente lo mismo. Nuestro quark no existe ahí.
3. **8.** La antipartícula cambia de mano, así que hay que hacer una suma. Entran 8 ÷ 2 + 1 = 5 fuerzas: 3 de color y 2 débiles. Quien no siente la débil suma 0. Los quarks suman todos con el mismo signo. Nadie resta.
4. **4.** Entran 4 ÷ 2 + 1 = 3 fuerzas, las tres de color. El quark cuenta 2, por sus dos caras, y los dos antiquarks restan 1 y 1: 2 − 1 − 1 = 0. **Cabe.**

| dimensiones | fuerzas en la suma | mano de la antipartícula | ¿cabe nuestro quark? |
|---:|---:|---|---|
| 2 | 1 + 1 = 2 | la misma | no |
| **4** | 2 + 1 = 3 | la contraria | **sí** |
| 6 | 3 + 1 = 4 | la misma | no |
| 8 | 4 + 1 = 5 | la contraria | no: la suma no da 0 |
| 10 | 5 + 1 = 6 | la misma | no |

*Sigue tú:* en 12 serían 7 y la mano contraria. Pero un quark tiene espín, y la cuerda con espín no pasa de 10.

**Qué se ha roto.** La frase del encargo decía «una fuerza», sin más. En 8 dimensiones encuentro dos escapes:

- *Otra materia con color.* Un «sextete», una pieza con seis colores en vez de tres, puede restar lo que nadie restaba. No se ha visto ninguno.
- *Una fuerza que es solo una carga*, como la eléctrica pero pesada. Si su portador pesa ya en la propia cuerda, otro campo paga la suma. Con la fuerza débil eso no puede pasar.

**Qué es observado y qué ponemos nosotros.** Observado: el color equilibrado, que solo quarks y antiquarks lo llevan con mano, y a quién le hace caso la fuerza débil. Puesto a mano: la cuerda cerrada que interactúa poco, y un espacio plano, igual en todas partes y que dura.

**¿Es una deducción?** Es una deducción *si aceptas esas hipótesis*. Pero la mano del quark se midió en cuatro dimensiones. La frase dice que nuestro quark y el 4 van juntos. **No dice por qué hay cuatro.**

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13000 a R13008, solo propuestas. Rama `opus-5.5-high/core-sentence`. Un autor, sin revisar. Programa: [core_sentence.py](../scripts/core_sentence.py), segundos, exacto, 20 comprobaciones; salida en [core_sentence.txt](../data/core_sentence.txt). No construye cuerdas. Buena parte es física conocida; no reclamo novedad.

## 1. Impuesto, observado, deducido, contraejemplo

| Enunciado | Tipo |
|---|---|
| Cuerda cerrada, débil, con un solo vacío interior | IMPUESTO |
| Como mucho un juego de compañeros de espín por lado (de ahí el tope 10) | IMPUESTO |
| Espacio plano, uniforme y que dura; interior de energías separadas | IMPUESTO |
| El portador de la fuerza no pesa hasta que se enciende un campo, como el W | IMPUESTO; *para la débil encaja con lo medido* |
| El quark zurdo siente la débil y ningún antiquark zurdo | OBSERVADO |
| El color no prefiere una mano | OBSERVADO |
| Con mano, solo tripletes y antitripletes llevan color | OBSERVADO |
| D impar, 2, 6 y 10 fuera | **DEDUCIDO**, sin sumas |
| D = 8 fuera | **DEDUCIDO**, *simbólico*; que la cuerda paga con un solo campo es *literatura* |
| D = 4 cabe | **DEDUCIDO**: una familia da cero |
| 24 piezas en D = 8 (`core-weak`) | **CONTRAEJEMPLO** a la frase de la integración 77 |
| 7 (3,2) + 14 (3̄,1) + (6̄,2) + 2 (6,1) en D = 8 | **CONTRAEJEMPLO** a la frase del encargo, por los sextetes |
| SO(32) en un toro con una unidad de flujo | **CONTRAEJEMPLO** a «una fuerza» si vale una carga pesada; *no es un vacío* |
| SO(32) con el flujo en el color | **CONTRAEJEMPLO** si se quita «equilibrado»; *no es un vacío* |

**Lo primero que falla:** la frase pide un mundo que dure, y no tenemos ninguna cuerda con eso demostrado. Los dos contraejemplos hechos con SO(32) solo caen por ese requisito o por los otros de la tabla.

## 2. Dimensiones 2, 6 y 10: por definición

La mano es la paridad del número de signos menos del espín. A través del avance hay D/2 − 1 planos. La antipartícula cambia todos los signos y opone todas las cargas.

- D/2 − 1 vale 0, 2 y 4 en D = 2, 6 y 10: es par, la mano se queda.
- Vale 1 y 3 en D = 4 y 8: es impar, la mano cambia.

**«Sentir» quiere decir lo mismo en todas:** que la fuerza no deja la pieza igual. Es decir, no es el singlete, o su carga no es cero. La opuesta de R es el singlete solo si R lo es. Con caras seudorreales, como el doblete débil, la opuesta es otro doblete, que también siente.

**Dos cuidados.**

1. *Parejas espejo.* En 4 y 8, una pareja zurda R con R̄ puede ganar masa sin romper nada. Se quita antes de leer la frase. En D = 8 su aporte es cero, así que el recuento neto no cambia. En 6 y 10 esas dos zurdas no pueden darse masa entre ellas: no se quitan, y la frase sigue siendo falsa.
2. *Dirección que es un segmento.* Con bordes la mano puede nacer aunque D sea impar. Lo excluye «uniforme».

En D = 6 y 10 hay cuerdas sin taquiones con color y fuerza débil con mano (R8383 y R8382). Lo que no pueden tener es esto.

## 3. D = 8 en cinco líneas

C es el color, X la fuerza, p₁ la curvatura.

1. La suma con tres de color y dos de fuerza vale (tr C³ ÷ 12) × [Σ quarks x² − Σ antiquarks x²].
2. Si ningún antiquark siente X, queda una suma de cuadrados: mayor que cero.
3. La cuerda paga con un producto (k₃ tr C² + k_X X² + … − p₁) × (α tr C³ + …).
4. La gravedad mide α: un triplete de más deja tr C³ × (tr C² − p₁) ÷ 144. Con el color equilibrado no hay nada que pagar, y α = 0.
5. Entonces k_X α = 0. La suma del punto 1 se queda sin pagar. **D = 8 cae.**

Para una fuerza no abeliana, x² se cambia por la traza de W² en el multiplete, que también es positiva. Vale para cualquier nivel y cualquier número de caras.

## 4. El ataque

| Intento | ¿Rompe la frase del encargo? | Por qué |
|---|---|---|
| **Sextetes** | **SÍ** | apartado 5 |
| Octetes | no | color³ da 0 en un octete, sienta lo que sienta |
| Multipletes mayores | sí, igual que el sextete | cuenta 27 el de diez colores |
| Niveles más altos | no por sí solos | bastan k₃ > 0 y el término de gravedad; pero desde nivel 2 caben sextetes |
| Varias fuerzas | no | el argumento vale fuerza a fuerza y para cualquier mezcla de cargas |
| Color o débil repartidos entre copias | no | al restringir, el producto sigue siendo un producto. En 4 (3,2) + (3̄,3) + 5 (3̄,1) un antiquark sí siente la fuerza |
| Fuerza rota por un campo encendido | no | las sumas se hacen con la fuerza entera, antes de encenderlo |
| Fuerza que se hace pesada por el campo de dos índices | no | ya está contado en el punto 3 |
| **Carga con portador pesado a primer orden** | **SÍ**, fuera de un vacío | apartado 6 |
| Pagador con masa | no | lo pesado se integra y deja términos locales invariantes. El único campo pesado que paga es el que se comió un portador: el caso anterior |
| Más campos de dos índices | no | un índice de espacio por lado gasta el coste, y el vacío interior es uno. Con un índice dentro es un vector; con dos, un escalar |
| Escalar que paga la débil | no | pagaría (carga) × (algo). color³ × débil² no lleva ninguna carga suelta |
| Dos lados con espín | no | una SU(3) pide 4 unidades y en D = 8 quedan 3 (`core-d8check`) |
| Fuerza oculta que ata | no | en D = 8 una fuerza débil a la distancia de la cuerda se apaga al alejarse. Y si atara, los compuestos ligeros darían las mismas sumas que sus piezas (*argumento conocido*) |
| Regla sin portador | no se aplica | no es una fuerza |
| Otros colores, N ≥ 3 | no | misma cuenta. Desde N = 5, si solo hay N-pletes, el equilibrio ya no se observa: lo exige tr C⁵ |
| N = 2 | la frase pierde sentido | el quark y el antiquark llevan el mismo color |

## 5. Escape primero: sextetes (*simbólico*)

En color³ un triplete cuenta 1 y un sextete, 7. Un antisextete, −7. Tomo, todo zurdo:

| Pieza | Cuenta en color³ | Cuenta en color³ × débil² |
|---|---:|---:|
| 7 (3,2) | 7 × 2 = +14 | +7 |
| 14 (3̄,1) | −14 | 0 |
| (6̄,2) | −7 × 2 = −14 | −7 |
| 2 (6,1) | +14 | 0 |
| **Total** | **0** | **0** |

- La forma entera de D = 8 es *cero*. No hace falta pagador. También pasa en D = 4.
- El color está equilibrado, el quark siente la débil y ningún antiquark la siente. **Cumple la frase del encargo con D = 8.**
- Coste del antisextete doblete: 11/12 con niveles 2 y 1. Cabe, porque el tope es 1.
- A nivel 1 de color no hay sextetes, así que «color de nivel 1» puede sustituir a la observación.
- No conozco una cuerda con este contenido. No he mirado las condiciones globales; con dos copias el número de dobletes es par.

**Lo mínimo que hay que prohibir:** materia con la cuenta de color³ del signo contrario que sienta la fuerza. «Solo quarks y antiquarks» pide un poco más, es más corto y es lo que vemos.

## 6. Escape segundo: una carga (*simbólico; no es un vacío*)

**En sumas.** Un triplete de carga 1 y un antitriplete neutro. El color está equilibrado. La forma de D = 8 no es cero, pero *toda ella* lleva un factor X: si apago X, los dos son espejo. Un escalar que se desplaza con X paga cualquier cosa de la forma X × (algo).

**En una cuerda.** SO(32) sobre un toro, con una unidad de flujo en el cuarto de sus 16 ejes. Quedan 30 piezas zurdas: un triplete de fase z + y, un antitriplete de fase z − y y 24 singletes. Tomo la carga con y = z = 1/2:

- triplete: 1/2 + 1/2 = 1. Siente;
- antitriplete: 1/2 − 1/2 = 0. No siente.

El color está equilibrado. La forma lleva un factor z y la paga el escalar del toro. El precio es que el portador de z pesa a primer orden, aunque no se encienda ningún campo.

**Por qué no tumba la ley.** El flujo cuesta energía y deja un taquión cargado (*conocido, a mano*). No es un mundo que dure. En un vacío exacto de primer orden, una fuerza de portador ligero es una corriente de la superficie, y para ellas el pagador es el lote del punto 3 (*literatura; R8340*).

**La mezcla.** La carga elegida suma una parte pesada y otra ligera. Con nuestra débil pasa lo mismo: tampoco el W³ es un portador con masa propia.

**Consecuencia para `core-weak`.** Su R12990 dice «sea una carga o no abeliana». Hay que añadir para la carga: *de portador sin masa a primer orden*. Con la débil no hace falta, porque color³ × débil² no lleva una carga suelta.

## 7. «Equilibrado» no sobra (*simbólico*)

La misma cuerda con el flujo en los tres ejes del color da 2 (3,2) + 22 (3,1) + 2 (3̄,1). El quark siente la débil y ningún antiquark la siente. La forma es

        tr C³ × (tr C² + tr W² − p₁) ÷ 6

Es justo un lote, con niveles 1 y 1. Sobran 24 tripletes para 2 dobletes: 24 ÷ 2 = 12, como siempre. Tampoco dura. En D = 4, en cambio, el equilibrio sale solo de la suma de color³.

## 8. D = 4: cabe

- *Una familia:* todas las sumas dan 0, y el quark zurdo es el único que siente color y débil.
- *12 y 15 piezas de `core-weak`:* cumplen la versión general, con una carga en lugar de la débil. Con la carga Q + X/2 los quarks tienen 1 y −1, y los antiquarks 0 y 0.
- La misma familia en D = 8 deja tr C³ × tr W² ÷ 12 sin pagar.

*Son sumas. No uso aquí ninguna cuerda concreta.*

## 9. Por qué 26 y 10, y qué hipótesis pide

| Paso | Resultado usado | Hipótesis |
|---|---|---|
| 26 = 24 + 2 | R12280 (`core-statement`) | plano; si algo no vibra libre, D es menor |
| D ≤ 10 | R12280, R12002 (`core-trunk`); 15 − 3D/2 no negativo (`core-free`) | hay quarks; un juego de compañeros por lado |
| Las fuerzas del quark, en el otro lado | R11000, R12521 | materia con mano |
| Un solo campo que paga | R12520, R12780 (`core-d8check`) | cerrada, débil, un vacío interior |
| Vale con cualquier lado de cargas | R11083, R11084 (`core-anyleft`) | – |
| Las otras seis tienen tope, no causa | R12542, R12680 (`core-trunk`, `core-close`) | débil a toda distancia |

## 10. Versiones

**Corta, la que propongo:** la de la primera página.

**General, para el texto técnico:** *En una cuerda cerrada débilmente acoplada, con un vacío plano y uniforme, quito las parejas espejo. Si el color está equilibrado y alguna fuerza de portador sin masa a primer orden la sienten quarks zurdos y ninguna materia zurda de color contrario, D = 4.* «Color contrario» quiere decir cuenta negativa en color³.

| Palabra | ¿Sobra? | Qué pasa sin ella |
|---|---|---|
| cerrada | no | con extremos hay dos campos que pagan (R12784) |
| interactúa poco | no | la cuenta por lazos no vale |
| equilibrado | no | apartado 7 |
| solo quarks y antiquarks | no | apartado 5 |
| débil | se puede cambiar por la versión general | apartado 6 |
| de la misma mano | no | D = 6 y 10 vuelven |
| **«nada más con mano lleva color y débil»** (integración 77) | **sobra tal cual** | la cubren «ningún antiquark» y «solo quarks» |

## 11. Textos de recambio (propuesta; no he editado esos ficheros)

Líneas contadas en `model/opus-5.5-high` @ 7147464e (integración 78). La entrada de cada una manda si se mueven.

**PROGRESS.md, duodécima entrada, línea 99 y las dos viñetas que siguen, hasta «entonces ese mundo tiene 4 dimensiones».** Cambiar por:

> **LA LEY, bien dicha.** Hay una cuerda **cerrada** que interactúa poco. En su mundo el color está equilibrado y, con mano, solo lo llevan quarks y antiquarks. Si allí los quarks zurdos sienten la fuerza débil y ningún antiquark zurdo la siente, ese mundo tiene 4 dimensiones.

**PROGRESS.md, línea 106, párrafo «En la entrada anterior escribíamos…».** Añadir al final:

> *Corrección posterior:* la primera versión de esta entrada decía «un quark que no es el espejo de su antiquark». No bastaba: hay una lista de 24 piezas en 8 dimensiones que lo cumple, y sus sumas salen. Hay que decir qué fuerza los distingue.

**PROGRESS.md, línea 153, fila «hay una cuerda que interactúa poco», columna derecha:**

> cuerda **cerrada**, color equilibrado y llevado solo por quarks y antiquarks, y una fuerza débil que sienten los quarks zurdos y ningún antiquark zurdo

**PROGRESS.md, undécima entrada, línea 167**: la frase nueva, y *(Frase corregida dos veces; la buena es esta.)*

**PROGRESS.md, línea 173, inicio del paso 3:**

> 3. **El quark siente una fuerza que su antiquark no.** A igual mano, el quark siente la fuerza débil y el antiquark no. Bajamos desde 10 y preguntamos si cabe:

**PROGRESS.md, línea 184, segunda columna:** «nada más con mano lleva a la vez color y fuerza débil» pasa a «con mano, solo quarks y antiquarks llevan color».

**DIVULGACION.md, duodécima entrada, apartado 1, línea 132 y los dos puntos:**

> **Hay una cuerda cerrada que interactúa poco. Si en su mundo los quarks zurdos sienten la fuerza débil y ningún antiquark zurdo la siente, ese mundo tiene 4 dimensiones.** Con dos condiciones, y las dos las observamos:
>
> 1. *el color está equilibrado*: hay tanta materia con color zurda como diestra;
> 2. *solo los quarks y los antiquarks llevan color con mano*: no hay piezas raras de seis colores.

**DIVULGACION.md, línea 182, «¿Y si hay otra partícula rara?»:**

> **¿Y si hay otra partícula rara?** Un antiquark que sintiera la fuerza débil podría restar ese −3. También una pieza de seis colores: en esta cuenta vale por siete quarks. No vemos ni lo uno ni lo otro. Por eso la frase lo dice.

**DIVULGACION.md, línea 236:** la frase nueva, y *(Frase corregida en la duodécima entrada.)* **Línea 252, inicio:** «**Paso 3. El quark siente una fuerza que su antiquark no.**»; el resto sirve. **Línea 289:** «que nada más con mano lleva color y fuerza débil a la vez» pasa a «que, con mano, solo los quarks y los antiquarks llevan color».

**Mapa.** El texto sale de `data/research_map/01-origen.txt`, línea 6. Cambiar desde «En una frase: hay una cuerda» hasta «ese mundo tiene 4 dimensiones.» por:

> En una frase: hay una cuerda cerrada que interactúa poco; en su mundo el color está equilibrado y, con mano, solo lo llevan quarks y antiquarks; si allí los quarks zurdos sienten la fuerza débil y ningún antiquark zurdo la siente, ese mundo tiene 4 dimensiones.

Después se regenera `progress/mapa-investigacion.html`. En la línea 5, «porque la materia no es el espejo de la antimateria» pasa a «porque el quark siente la fuerza débil y el antiquark de su misma mano no». En la línea 1411, «nada más con mano que lleve color y fuerza débil» puede quedarse: es otra condición suficiente, siempre que se diga también que el quark siente la débil y su antiquark no.

## 12. Correcciones y límites

- **A la integración 77 y a `core-trunk`:** «no es el espejo» no basta (R12989). Comprobado otra vez aquí.
- **A `core-weak`, sección 7 y R12990:** la frase propuesta necesita excluir los sextetes *en la propia frase*, y la palabra «carga» necesita un portador ligero a primer orden.
- **A `core-free`, sección 3** («un sextete sin débil no estorba»): sigue bien. El que estorba es el que siente la débil.
- Que una cuerda cerrada paga siempre con el mismo primer factor lo tomo de la literatura citada en `core-free` y de R8340. No lo he demostrado de nuevo ni he abierto los originales de Schellekens y Warner.
- Todo a acoplo débil. No he mirado condiciones globales. Pueden quitar mundos, no añadirlos.
- El argumento de la fuerza oculta es general, no un cálculo.
- **Literatura abierta (solo el resumen):** [Blumenhagen, Honecker y Weigand, hep-th/0504232](https://arxiv.org/abs/hep-th/0504232): con flujos de cargas, la heterótica tiene varios U(1) anómalos y un mecanismo de pago generalizado. Es el escape del apartado 6, en su caso de D = 4.
- **Ejecutado:** `core_sentence.py` entero y `ruff` sobre él. Ni pytest ni Lean.

## 13. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13000 | Exact short sentence of the third step: weakly coupled closed string, balanced colour carried with a hand only by quarks and antiquarks, weak force felt by left quarks and by no left antiquark, imply D = 4 | symbolic, uses R8380, R12520, R12780; a link with data measured in 4D, not an explanation |
| R13001 | In D = 2, 6 and 10 'a force felt by a quark and by no antiquark of the same hand' is false by CPT for every group, pseudo-real multiplets included, once 'feels' means a non-trivial multiplet | symbolic, known physics |
| R13002 | In D = 8 with triplets only, colour^3 x force^2 is a sum of squares, and balanced colour sets the only payer to zero through the gravity term, at any levels | symbolic; payer from literature and R8340 |
| R13003 | Counterexample with sextets: 7 (3,2) + 14 (3bar,1) + (6bar,2) + 2 (6,1) has zero ten-form in D = 8, balanced colour and no antitriplet with weak force; needs colour level 2 or more | symbolic, sums and costs, no string |
| R13004 | Octets never contribute to colour^3 x force^2; what must be excluded is matter of opposite cubic colour index that feels the force | symbolic |
| R13005 | If the force is a charge whose carrier is heavy at string tree level, a shifting scalar pays any such sum in D = 8; SO(32) on a two-torus with one unit of flux is an example with quark charge 1 and antiquark charge 0 | symbolic; not a vacuum; restricts R12990 |
| R13006 | The scalar cannot pay colour^3 x weak^2: naming the weak force closes that gap | symbolic |
| R13007 | 'Balanced colour' is needed: SO(32) with colour flux has 2 (3,2) + 22 (3,1) + 2 (3bar,1), ten-form tr C^3 (tr C^2 + tr W^2 - p1) / 6 | symbolic; not a vacuum; same count as R12783 |
| R13008 | From five colours on, with N-plets only, balance is forced in D = 8 by tr C^5; with three or four it must be observed | symbolic |

R13009 a R13019 quedan libres.

**Mapa.** Ley, paso 3: *vivo*, con la frase corregida. Ninguna cuerda cambia de estado.

## 14. Siguiente paso

Que otro modelo ataque la frase de la primera página, no el argumento largo, y empiece por la tabla del apartado 4. Lo que queda por cálculo es una pregunta exacta: ¿hay un vacío exacto de D = 8, sin taquiones, con sextetes que sientan la débil? Solo merece trabajo si se quiere quitar «solo quarks y antiquarks» de la frase.
