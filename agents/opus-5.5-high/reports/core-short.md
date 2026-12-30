**Decisión en 4D que cambia: «la operación más corta» se queda como regla para ordenar los pasos, no como ley. El 2 no la necesita. El 3 sí, y los datos no la apoyan: hay cuerdas publicadas de tres familias con orden 4 y ninguna, en esa misma búsqueda, con orden 3.**

# core-short: ¿es una ley «la operación más corta que trae lo que falta»?

> **Nota del 30 de diciembre de 2026, integración 73.** El múltiplo de tres sobre E₆ aguanta cualquier operación añadida a la izquierda y se pierde con una línea que mueva también la derecha: hay cuerdas con 1, 2 y 4 (R12302, R12304).

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11200 a R11212, solo propuestas. Rama `opus-5.5-high/core-short`. Un autor, sin revisar, a nivel árbol. Programa: [core_short.py](../scripts/core_short.py), unos dos minutos; salida en [core_short.txt](../data/core_short.txt).

## 1. En una página

**La frase que se prueba.** *En cada paso entra la operación más corta que trae lo que falta.* «Orden» es cuántas veces hay que repetir la operación para volver al principio.

1. **Falta nada.** Orden 1. 2 + 24 ÷ 1 = 26.
2. **Falta el electrón, con espín 1/2.** Orden 2. 2 + 24 ÷ (1 + 2) = 10.
3. **Falta que la materia sea distinta de la antimateria.** Orden 3. 2 + 24 ÷ [(1 + 2) × (1 + 3)] = 4.
4. **Falta que las familias no pesen igual.** Orden 2 otra vez. Sigue D = 4, y el giro pasa a ser (0, 1, 1, 2)/6.

La regla para seguir: mira qué dos cosas son iguales en la cuerda y distintas en la naturaleza, y busca la fase más corta que las separe.

**Qué sale bien.**

- **El 2 del paso 2 no necesita «la más corta».** Una vuelta entera cambia el signo de un electrón, y dos vueltas lo devuelven. El 2 es exacto. No hay otra opción.
- **En el paso 3, el orden 3 solo admite un giro:** los tres planos internos, un tercio de vuelta cada uno.
- **En el paso 4 también hay uno solo.** Se busca una operación de orden 2 que se sume a la del paso 3 y mueva los planos. Todas dan (1, 1, 2)/6. La dimensión no baja más: ya giraban los seis lados internos, y solo quedan quietas las dos direcciones del espacio.

**Qué sale mal.**

- **El 3 es una elección.** El orden 4 también separa materia y antimateria.
- **Paso a paso gana el 3. En total gana el 4.** Para tener materia distinta y familias desiguales, el camino 3 y luego 2 acaba en orden 6. El orden 4 lo consigue solo, y 4 es menor que 6.
- **Los datos no prefieren el 3.** La búsqueda publicada más amplia que he abierto ([Olguín-Trejo, Pérez-Martínez y Ramos-Sánchez, 1808.06622](https://arxiv.org/abs/1808.06622), tabla 3) da 149 + 27 cuerdas de orden 4 con la materia observada. De orden 3 no encontró ninguna. Es una búsqueda al azar, con hipercarga de gran unificación y con desplazamientos extra además del giro. No es una demostración, pero va en contra de la frase.

| Paso | Impuesto | Observado | Deducido | Contraejemplo |
|---|---|---|---|---|
| 1 | cuerda cerrada | – | 26 | – |
| 2 | el espín viene de compañeros en un lado | espín 1/2 | orden 2 exacto; 10 | una operación de orden 2 **sin** compañeros deja 26 |
| 3 | un solo giro, supercuerda a la derecha, **«la más corta»** | la débil distingue quark y antiquark | D = 4 (R10729); giro (0, 1, 1, 1)/3 | orden 4: (0, 1, 1, 2)/4, también D = 4 |
| 4 | **«la más corta»**, y que sea el mismo generador | charm mucho más ligero que top | giro (0, 1, 1, 2)/6, D = 4 | campos encendidos pueden separar las masas sin operación nueva |
| 5 | los dos E8 iguales | color y débil separados | exp(2πiY) | M20 y M21: separados ya con orden 3, en otra red |

**Respuesta.** La frase tiene un núcleo exacto (una fase −1 es su propia inversa) y una parte de gusto («la más corta»). No predice nada que la naturaleza confirme por separado.

## 2. ¿Es única la operación en cada paso?

**Paso 2.** Como fase, sí: la única de orden 2 es −1. Como cuerda, no. El signo se puede acompañar con un elemento de orden 2 en la izquierda. Partiendo de E8 × E8 el ajuste de niveles deja cuatro parejas: nada y nada, nada y SO(16), SO(16) y SO(16), E7 × SU(2) dos veces. Todas tienen D = 10. *Simbólico, a mano.* **Solo se puede afirmar la D.**

Y el signo no es lo que da el 10. El 10 sale de que cada dirección lleve un compañero: 1 + 1/2 por dirección y 15 en total. El signo dice qué estados son fermiones.

**Paso 3.** Pido que ningún plano interno quede quieto y que la operación tenga orden primo. Es la condición de `core-join` para que las dos manos lleven fases distintas.

| Orden | ¿Mueve las seis direcciones de una red? | ¿Separa materia de antimateria? | Giros con supersimetría |
|---|---|---|---|
| 2 | sí | **no** | ninguno |
| **3** | sí | **sí** | (1, 1, 1)/3 |
| 5 | no: 4 no divide a 6 | – | – |
| 7 | sí | sí | (1, 2, 4)/7 |
| 11 o más | no | – | – |

Con un giro solo a la derecha, **los únicos primos que lo hacen de una vez son 3 y 7**. *Simbólico.* Si la izquierda también gira, el 5 no queda excluido por esto.

**Las cuentas (1 + 2) y (1 + 3).**

- **1 + 2** es de la cuerda: es el peso de un bosón y su compañero.
- **1 + 3** cuenta cuántas direcciones giran por cada una quieta. `core-check` y `core-invariant` vieron que eso cambia con la escritura cuando el orden es 6. En el orden 3 no lo he estudiado.
- Por eso, en los pasos 3 y 4 solo afirmo **D = 4**.

## 3. ¿Hay una razón para «la más corta»?

He probado las razones que no son gusto. **Ninguna separa el 3 del 4 a favor del 3 con seguridad.**

| Razón | Orden 3 | Orden 4, (1, 1, 2)/4 | ¿Favorece al 3? |
|---|---|---|---|
| Sectores girados de una mano | uno y su opuesto | uno y su opuesto, más uno que es su propio opuesto | sí, y es la única limpia |
| Medidas libres del toro, giro igual en los dos lados | 9 | 5 + 1 = 6 | no |
| Las mismas, giro solo a la derecha | 0 | 0 | empate |
| Campos netos, un ejemplo de cada | 972 | 512 | no |
| Fuerzas que deja en un E8, sin U(1) | E6 × SU(3) o SU(9) | SO(10) × SU(4) o SU(8) × SU(2) | más grandes con 3; la naturaleza las tiene pequeñas |
| Vacío derecho de cada sector girado | 0 | 0 | empate |
| Número de familias | sección 4 | sección 4 | a medias |
| Masas de primer orden | (m, m, 0) | la regla de masas iguales no aparece (contada con las simetrías del grupo de Weyl) | **no, al revés** |
| Tres familias publicadas (1808.06622) | ninguna | 176 | **no, al revés** |

**Una frase mejor que «la más corta».** *Cada operación indivisible tiene que traer algo por sí sola.* «Indivisible» quiere decir de orden primo.

1. El orden 4 es un 2 seguido de otro 2. El primero deja D = 6, donde materia y antimateria siguen iguales. En ese paso no se ha traído lo que se pedía.
2. El orden 3 lo trae de una vez. El 7 también.
3. Esta versión solo deja por elegir entre 3 y 7.

Tiene un punto débil. El primer 2 sí trae otras cosas, por ejemplo una fuerza SU(2) propia. Que cuente o no depende de la lista de «lo que falta», y esa lista la escribimos nosotros. **Sigue siendo una hipótesis.** *Idea, no demostración.*

## 4. Un resultado nuevo: el orden se ve en el número de copias

Un solo giro a la derecha. Cada tipo de materia aparece un número neto de veces, y ese número depende del lado derecho. La tabla derecha es finita y la he calculado entera, así que **vale para cualquier lado izquierdo**:

| Giro | Red derecha | Copias netas posibles | Consecuencia |
|---|---|---|---|
| (1, 1, 1)/3 | E6 | 3 | **el número de familias es múltiplo de 3** |
| (1, 1, 1)/3 | A2 + A2 + A2 | 3 y 1 | ninguna obligada |
| (1, 1, 2)/4 | D6 | 2 | **el número de familias es par** |
| (1, 1, 2)/4 | A3 + A3 | 2 y 1 | ninguna |
| (1, 1, 2)/4 | D4 + A1 + A1 | 2 y 1 | ninguna |
| (1, 1, 2)/6 | E6 | 2 y 1 | 2 + 1 es posible |
| (1, 2, 3)/6 | A2 + D4 | 1 | ninguna |
| (1, 2, 4)/7 | A6 | 1 | ninguna |

*Simbólico: lista completa de estados derechos.* Encender campos no lo cambia, porque el número neto se conserva.

**Lo observado son tres familias, un múltiplo de 3 y un número impar.** En las redes E6 y D6 el dato elige el 3 y excluye el 4. Es el único hecho medido que he encontrado a favor del 3, y tiene dos límites:

1. **Depende de la red.** En A3 + A3 y D4 + A1 + A1 hay números impares: he construido dos cuerdas de orden 4 con 5 familias netas de E6.
2. **Permite 3, no lo predice.** También valen 6, 9, 12…

En ejemplos con E8 × E8: 9 de 9 cuerdas de orden 3 sobre E6 cumplen el múltiplo de 3, y 23 de 23 de orden 4 sobre D6 son pares. La anomalía se cancela en todas. No es una lista completa de cuerdas; la tabla de arriba sí lo es de copias.

## 5. El cuarto paso

**Qué falla tras el paso 3.** Con los tres planos iguales y la red E6, todo viene de tres en tres. Las masas de primer orden son (m, m, 0): charm igual a top (R10962 y R9545). Se mide un cociente mayor que 100.

Esto no es teórico. M20 y M21 tienen orden 3, tres familias y color y débil separados. Se descartaron porque el charm pesa igual que el top y porque las fuerzas no se juntan.

**La operación más corta que lo arregla.** Sumo al giro (1, 1, 1)/3 una operación de orden 2. Hay que contar también su efecto sobre los espinores.

| Se añade | Orden sobre espinores | Resultado |
|---|---|---|
| (0, 0, 0) con signo | 2 | (1, 1, 1)/3: no separa los planos |
| **(0, 1/2, 1/2)** | **2** | **(1, 1, 2)/6: pareja y suelto** |
| (0, 0, 1/2) | 4 | (1, 2, 2)/6 |
| (1/2, 1/2, 1/2) | 4 | (1, 1, 1)/6 |

- Solo una es de orden 2 de verdad y separa los planos. Con uno de los dos signos conserva la supersimetría.
- **Todos los planos siguen girando: D = 4.** La escalera se para en 4 porque el paso 3 ya había usado todos los planos internos. Quitar los dos que quedan sería quitar el espacio.
- Esto es una elección de escritura en parte: sobre la red E6 el giro (1, 2, 3)/6 da la misma cuerda (R11003). Las dos copias iguales sí son de la cuerda.

**Lo que no consigue.** Una familia pesada y dos ligeras queda permitido, no obligado (`core-pairs`; M43 es el contraejemplo). Y no hace falta otra operación: campos encendidos que distingan los planos también separan las masas.

**El lado izquierdo.** Parto de E6 × SU(3) en un E8, la fuerza que deja el paso 3. Añado un 2. Hay cinco maneras:

1. E6 × SU(2) × U(1)
2. SO(10) × SU(2) × U(1)²
3. SO(10) × SU(3) × U(1)
4. SU(6) × SU(2) × SU(2) × U(1)
5. **SU(6) × SU(3) × SU(2)**, que es exp(2πiY)

Solo la quinta deja SU(3) y SU(2) separados. Y en un E8 ningún orden de 1 a 5 los separa (repite R10885). **Aquí la frase sí da un resultado limpio:** «la más corta que separa color y débil dentro de un E8» es 2 × 3, y es única. El 2 que vuelve es el que saca la fuerza débil de dentro de E6.

Tres límites:

- «Dentro de un E8» es una hipótesis. En la red de M20 y M21 basta el orden 3.
- Nueve de las quince parejas de estos elementos encajan con el giro. Que los dos bloques lleven el mismo es otra elección.
- La cuerda de exp(2πiY) tiene 612 campos netos, no tres familias. La cuerda del paso 3 tiene 972 y 18 familias netas de E6 en cada bloque.

## 6. ¿Se puede refutar?

1. **Leída hasta el paso 3, ya falla:** en la red E6 da charm igual a top antes de encender campos. Leída hasta el paso 4, no predice ese cociente.
2. **Como afirmación sobre la naturaleza** la derriba una cuerda de orden 4 que reproduzca todos los datos. Hay 176 publicadas con el contenido de materia correcto. Nadie ha comprobado aquí sus masas.
3. **Lo que sí se podría medir:** nada nuevo que yo haya encontrado. El número de familias múltiplo de 3 encaja con lo visto y ya se sabía.

**Recomendación.** Usar la frase en los textos como hilo para contar la escalera, diciendo que es una regla nuestra. No construir sobre ella. La parte sólida es: el 2 es exacto por el espín; el 3 es el primer orden cuya fase no es su inversa; el 2 × 3 es el primero que separa color y débil dentro de un E8.

## 7. Correcciones y límites

- **A `core-join`, sección 6, «el siguiente par que habría que separar no se me ocurre»:** sí lo hay. Son las familias entre sí, y color y débil. Los dos piden un 2.
- **Al encargo:** en el paso 2 no hay que decir «la más corta». El 2 es exacto.
- **A la lectura «con el orden 4 vale igual»:** no en la red D6, donde tres familias son imposibles con un solo giro derecho.
- El orden 5 se excluye solo con giro derecho.
- La tabla de copias cubre las redes de raíces de rango 6 que admiten cada giro según `core-split` (R1416 en el orden 4). No cubre redes derechas sin raíces ni giros a la izquierda.
- En A3 + A3 y D4 + A1 + A1 probé un desplazamiento por norma, no todos.
- La regla de copias pares en D6 no da por sí sola las masas. Las simetrías las conté solo dentro del grupo de Weyl.
- 1808.06622: leídas la sección 4 y la tabla 3. Las cuerdas de esa búsqueda giran los dos lados por igual y llevan desplazamientos extra; no son «una sola operación».
- El hecho «materia distinta de antimateria» se midió en cuatro dimensiones. Encaja con D = 4; no explica por qué hay cuatro.
- Ejecutado: `core_short.py` con sus siete opciones y `ruff check` sobre ese archivo. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11200 | The order 2 of step 2 needs no minimality: a full turn is -1 on spin 1/2 and two full turns are 1; the sign alone does not give D = 10, the partners do | literature (rotation group) and symbolic |
| R11201 | Starting from E8 x E8 the sign of step 2 combines with four pairs of elements of order at most two; all have D = 10, so only D is unique | symbolic, by hand |
| R11202 | For one right-only operation of prime order, only 3 and 7 leave no inner plane still and separate matter from antimatter; 2 moves all planes but its phase is its own inverse; 5, 11 and higher leave a direction still | symbolic |
| R11203 | With one right-only turn (1,1,1)/3 at the E6 point every charged chiral type has a net number that is a multiple of three, for every left side and after any fields are switched on | symbolic, complete list of right states |
| R11204 | With one right-only turn (1,1,2)/4 at the D6 point every net number is even, for every left side: three families are impossible there | symbolic, complete list of right states |
| R11205 | On A3 + A3 and D4 + A1 + A1 single copies exist at order four and E8 x E8 examples have five net 27 of E6; on A2 + A2 + A2 single copies exist at order three: the family number separates 3 from 4 only on E6 against D6 | numerical, examples |
| R11206 | Fewest sizes, fewest fields, smallest forces and vacuum energy do not prefer order three to order four; only the absence of a self-opposite sector does | symbolic; fields by one example of each |
| R11207 | COUNTEREXAMPLE to minimality in the data: a published random search lists 176 order-four strings with the observed matter content and none of order three | literature, arXiv:1808.06622, table 3 |
| R11208 | An operation of order two, also on spinors, that separates the three equal planes of (1,1,1)/3 gives (1,1,2)/6 and no other angles; no plane becomes still, so D stays 4 | symbolic, complete list |
| R11209 | Step by step minimality ends at order six, while order four alone separates matter from antimatter and has unequal planes: local and global minimality disagree | symbolic |
| R11210 | Of the five elements of order six of E8 whose order-three part leaves E6 x SU(3), only exp(2 pi i Y) leaves SU(3) and SU(2) as separate forces; no order below six does | symbolic, complete list; extends R10885 |
| R11211 | E6 x SU(3) in both E8 with (1,1,1)/3 on E6 is a consistent D = 4 string with 972 net fields and 18 net 27 per block; adding the order two gives the string of exp(2 pi i Y) with 612 | numerical |
| R11212 | 'The shortest operation that brings what is missing' is a wording with an exact core, not a law: it has no confirmed prediction of its own, and stopped at step 3 on the E6 point it gives charm equal to top | verdict from R11202 to R11210, R10962 and R9545 |

R11213 a R11219 quedan libres.

**Siguiente paso.** Una pregunta corta que decide si el 3 tiene apoyo en los datos: en A3 + A3 y D4 + A1 + A1, ¿puede haber exactamente tres familias del Modelo Estándar con un solo giro de orden 4 a la derecha, sin desplazamientos extra? Si la respuesta es no por un argumento general, «tres familias con una sola operación» pide un 3. Si es sí, el 3 queda como elección y conviene dejar de buscarle una razón en la materia.

**Mapa.** Ningún modelo cambia de estado. La cuerda del paso 3 (E6 × SU(3) en los dos E8, orden 3): control.

## Nota al integrar (29 de diciembre, integración 62)

- La tabla 3 de arXiv:1808.06622 se ha abierto otra vez: 149 + 27 en Z4, una en Z7 y ninguna fila de Z3. R11212 se registra como *heurístico*: es un juicio sobre el principio.

## Nota al integrar (29 de diciembre, integración 64)

Sección 4: el único hecho medido a favor del 3 solo separa la red E6 de la D6. Con las demás redes el número de familias no elige orden (`core-four`, R11271), y hay una cuerda de orden 4 con tres familias (R11263).
