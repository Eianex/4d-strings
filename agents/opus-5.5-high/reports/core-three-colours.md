**La conjetura del encargo («con 2 colores la ley daría 4 u 8, y con 3 solo 4») ya estaba contestada en contra: R8384 dice que con familias completas sale D = 4 para cualquier número de colores desde 2. Solo es cierta si se mira un quark suelto y se callan los leptones (R8385).**

**Decisión en 4D que cambia: el 3 del color no se deduce del paso 3 y se queda como dato observado. Pero sí es el MENOR número que cumple dos cosas: que la materia tenga mano y que el protón sea un fermión.**

# core-three-colours: ¿es 3 el menor número de colores con el que la ley funciona?

> **Nota del 30 de diciembre de 2026, integración 77.** Registrado como R12800 a R12807; un autor. Repetido al integrar, con la misma salida.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12800 a R12807, solo propuestas. Rama `opus-5.5-high/core-three-colours`. Un autor, sin revisar. Programa: [core_three_colours.py](../scripts/core_three_colours.py), unos 3 segundos, exacto; salida en [core_three_colours.txt](../data/core_three_colours.txt). No construye cuerdas. Casi todo es física conocida puesta en orden; no reclamo novedad.

## 1. Una página para el propietario

**La regla de las cargas.** Llamo N al número de colores.

1. El doblete de leptones (neutrino y electrón) lleva hipercarga −1/2.
2. Las sumas cuánticas piden que los quarks lo compensen: N × (hipercarga del quark) = 1/2.
3. Luego la hipercarga del quark es **1/2 dividido entre N**.

Con 1 color, 1/2. Con 2, 1/4. Con 3, **1/6**. Con 4, 1/8. *Tu 1/6 es, exactamente, 1/2 repartido entre 3 colores.* Pero la suma da 1/2 con cualquier N, así que no elige el 3.

**La tabla.** Para pasar de una fila a la siguiente se añade un color.

| N | Quark | ¿La familia tiene mano? | N quarks juntos | ¿Cae D = 8? | ¿Caen 6 y 10? | ¿Vale D = 4? |
|---:|---|---|---|---|---|---|
| 1 | 1/2 | **no**: el quark es el espejo del leptón | – | – | – | no hay materia con mano |
| 2 | 1/4 | sí, pero solo gracias a la hipercarga | un **bosón**, con cargas medias | sí, *si se cuentan los leptones* | sí | solo con familias pares |
| **3** | **1/6** | **sí** | **un fermión, con cargas enteras** | **sí, también sin leptones** | **sí** | **sí** |
| 4 | 1/8 | sí | un bosón, con cargas medias | sí, también sin leptones | sí | solo con familias pares |
| 5 | 1/10 | sí | un fermión, con cargas enteras | sí, también sin leptones | sí | sí |

*Cómo seguirla:* los impares desde 3 pasan todos; los pares fallan todos en el protón.

**Por qué 3 es el menor.** Son dos pasos.

1. *Que haya mano quita el 1.* Con un solo color, el doblete de quarks lleva +1/2 y el de leptones −1/2. Uno es el espejo del otro.
2. *Que el protón sea un fermión quita el 2.* El protón son N quarks de espín 1/2. Con N par, el espín total es entero. Además su carga sería media, y no habría átomos neutros.

El siguiente es el 3. Pide poco, pero **no dice «exactamente 3»**: 5, 7 y 9 también pasan.

**Tres pruebas que son una sola.** Fermión, cargas enteras y número par de dobletes débiles por familia (N + 1) dicen todas lo mismo: N impar. No son tres razones.

**¿Hay un máximo?** El coste no lo pone. Lo pone el sitio: hay 22 cargas y nuestras fuerzas gastan N + 1. Luego N ≤ 21 a nivel 1. *Es un techo, no una cuerda hallada.*

**Veredicto: el 3 es OBSERVADO.** Es el menor, pero nada en la ley obliga a tomar el menor.

**Lo que esto añade a 26 → 10 → 4.** El 4 no depende del número de colores: vale para todo N desde 2. *Ni el 3 del color viene del 4, ni el 4 viene del 3 del color.*

## 2. Impuesto, observado, deducido

| Enunciado | Tipo |
|---|---|
| Un doblete de leptones por familia, con neutrino neutro; el Higgs da masa a u y d; fotón sin masa | OBSERVADO |
| La cuerda y las frases del tronco (R12687) | IMPUESTO |
| El protón es un fermión; las cargas de lo que vemos libre son enteras; hay materia con mano | OBSERVADO |
| Hipercarga del quark = 1/(2N) | **DEDUCIDO**; conocido |
| N impar y mayor que 1 | **DEDUCIDO** de los tres hechos de arriba; conocido en lo esencial |
| N ≤ 21 a nivel 1 | **DEDUCIDO**, *techo* |
| N = 3 | **OBSERVADO** |

**Lo primero que falla:** N = 5. Pasa todo. Su protón serían 3 quarks u de carga 3/5 y 2 quarks d de carga −2/5: 9/5 − 4/5 = 1.

**Cómo se ve el 3.** Con la desintegración del pión neutro en dos fotones, *no*: el color y las cargas se compensan, N × (Qu² − Qd²) = 1 siempre. Sí en la producción de hadrones con electrones y positrones: la suma N × (Qu² + Qd² + Qs²) da 11/8 con N = 2, **2 con N = 3** y 17/5 con N = 5, y lo medido a alta energía pide 3. Lo cuentan [Bär y Wiese](https://arxiv.org/abs/hep-ph/0105258), abierto.

## 3. Lo nuevo: un solo quark, cualquier interior, cualquier nivel

*Simbólico, exacto. Interior cualquiera, porque solo uso la ley de sumas de R8340 (R12520).* El dato es ahora un quark zurdo que siente la débil y un antiquark zurdo que no. Nada más con mano lleva a la vez color y débil. En D = 8 hay **dos** sumas que lo pueden prohibir.

**Primera suma: color³ × débil².**

- Con N ≥ 3 vale (número neto de quarks) × tr C³ × tr W² ÷ 12, y con color equilibrado nada la paga. D = 8 cae a cualquier nivel.
- Con N = 2, tr C³ = 0 y la suma no existe. *Hasta aquí el coordinador tenía razón.* Pero sin hipercarga, el quark de dos colores es igual a su antiquark: no hay ninguna mano que explicar.
- Con N ≥ 5, y si solo hay color en paquetes de N, ni siquiera hay que suponer el color equilibrado: sale. Con N = 3 y 4 hace falta, y solo a nivel 1.

**Segunda suma: color² × débil² × hipercarga.** Esta vale igual para todo N:

        12 × y = (nivel del color) × (suma de Y de los dobletes) + (nivel de la débil) × (suma de Y de los que llevan color)

La y es la hipercarga del quark, y las sumas de la derecha son por cada quark neto. En una familia completa las dos sumas son cero, y la y no lo es. **D = 8 cae para todo N desde 2.**

**El único hueco de N = 2:** quarks sin leptones. Entonces la suma de los dobletes es 2y y D = 8 cabe con nivel 6 para el color y 1 para la débil. Es el caso de R8385. Ese mundo no cabe en D = 4, donde las sumas piden los leptones. Así que *la misma materia* nunca da «4 u 8»: con leptones, 4; sin ellos, 8.

**Consecuencia útil.** Con tres colores, D = 8 está excluido dos veces: una sin nombrar los leptones y otra con ellos. Si la revisión `core-d8check` encontrara un hueco en la primera suma, queda la segunda. *Las dos comparten la hipótesis de un solo campo que compensa.*

## 4. El coste por N

A nivel 1 y con k_Y = 5/3. El tope es 1.

| N | Q | u | d |
|---:|---:|---:|---:|
| 2 | 43/80 | 47/80 | 23/80 |
| **3** | **3/5** | **3/5** | **2/5** |
| 4 | 203/320 | 39/64 | 147/320 |
| 5 | 82/125 | 77/125 | 62/125 |

- **Ningún N se pasa.** El color cuesta (N − 1) ÷ 2N, siempre menos de 1/2; con el 1/4 de la débil no llega a 3/4. La hipercarga pide lo mismo para todo N: k_Y ≥ 1, por el electrón.
- **El techo por sitio** baja con el nivel, si color y débil tienen el mismo: 21 a nivel 1, 11 a nivel 2, 8 a nivel 3. A nivel muy alto queda 4.
- **Con un tercio de vuelta** solo a la derecha, ese lado no ve los colores: ni el coste ni el techo cambian. Si también gira el lado de las cargas, el techo baja 2 por plano (R12380 a R12389). Con la red E6 las familias van de tres en tres; con tres familias, 3 × (N + 1) dobletes deben ser pares, y otra vez N impar.

**Lo único que he encontrado que da exactamente 3.** Pedir que una familia entera, con su neutrino diestro, sea una sola pieza de una sola fuerza. En cuentas: 2 multiplicado por sí mismo N + 1 veces debe dar 4 × (N + 1).

- N = 2: 8 contra 12. No.
- N = 3: **16 contra 16. Sí.**
- N = 4: 32 contra 20. No, y cada vez se separan más.

Es de [Shrock, hep-ph/9512430](https://arxiv.org/abs/hep-ph/9512430), sección de gran unificación, abierto. Es la fuerza SO(10). **No está en la ley:** nuestras fuerzas no salen de ahí por obligación, y nadie ha visto esa unificación.

## 5. Correcciones

- **Al encargo:** «para N = 2 la ley daría 4 u 8» es falso con familias completas (R8384). Para un quark solo sin leptones, 8 cabe y 4 no (R8385).
- **Al encargo:** «N = 3 es la primera vez que color y anticolor difieren» es cierto, pero no es lo que decide D: con N = 2 distingue la hipercarga.
- **Al encargo:** «Witten, protón y cargas» no son pruebas separadas; las tres son la paridad de N. La de los dobletes solo obliga si el número de familias es impar.
- Ninguna a resultados registrados. R8300 y R12522 siguen; se les añade la segunda suma.

## 6. Límites

- La ley de sumas (R8340) y «un solo campo que compensa» no se han rehecho; eso es de `core-d8check`.
- La tabla de D = 8 usa que nada más con mano lleve color y débil a la vez.
- La hipercarga 1/(2N) supone neutrino neutro y masas por el Higgs; sin eso hay una carga libre.
- No sé si existe una cuerda con 5 colores y familias completas. «Pasa» quiere decir que nada de lo mirado lo prohíbe.
- La condición de los dobletes pares es de Witten (1982); la he leído en los dos artículos citados, no en el original.
- **Ejecutado:** `core_three_colours.py` entero y `ruff` sobre él. Ni pytest ni Lean.

## 7. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12800 | Verdict: three colours are observed, not deduced by step three; three is the least number with handed families and a fermionic proton of whole charge, and every odd number above it passes too | verdict, uses R8384, R12802 |
| R12801 | In D = 8 one handed quark doublet of hypercharge y needs 12 y = k_3 Yw + k_2 Yc per net doublet, for any number of colours, interior and levels; whole families have Yw = Yc = 0, so D = 8 falls from two colours on | symbolic, uses R8340, R12520; sharpens R8384 |
| R12802 | One doublet of leptons fixes the quark hypercharge at 1/(2N): one colour leaves no handed family, and fermionic proton, whole baryon charges and an even number of weak doublets per family are the same condition, N odd | symbolic; literature, hep-ph/0105258, hep-ph/9512430 |
| R12803 | With three or more colours D = 8 is excluded by two sums, colour^3 weak^2 without naming leptons and colour^2 weak^2 Y with them; with two colours only the second exists | symbolic, uses R8300, R12522 |
| R12804 | With only fundamentals handed, five or more colours need no assumption of balanced colour in D = 8; three and four need it only at colour level 1 | symbolic, checked for N from 3 to 6 |
| R12805 | The string cost puts no upper limit on the number of colours at level 1; the room of 22 gives N at most 21, 11, 8 at equal levels 1, 2, 3 | symbolic, ceilings, no string shown |
| R12806 | The same matter never fits both D = 4 and D = 8 with two colours: with leptons only 4, quarks alone only 8 at levels 6 and 1 | symbolic, restates R8384 and R8385 |
| R12807 | A whole family with its right neutrino in one spinor of SO(2N + 4) needs 2^(N+1) = 4(N + 1), only N = 3; it asks for a single force and is not part of the law | literature, hep-ph/9512430; recomputed for N below 60 |

R12808 a R12819 quedan libres.

**Mapa.** La ley: **abierta**, sin cambio en lo impuesto. El 3 del color: **observado**. Ninguna cuerda cambia de estado.

## 8. Siguiente paso

Nada más que calcular aquí. Conviene pasar R12801 a `core-d8check` para que su revisión cubra las dos sumas, y añadir al texto de la ley una línea: *«el 1/6 es 1/2 repartido entre los tres colores; el tres lo vemos, no lo deducimos»*.
