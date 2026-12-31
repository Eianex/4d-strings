- **Eslabón de la ley:** paso 3. ¿Se cuenta en la misma lengua que los pasos 1 y 2, la del coste y el contenido? **Decisión en 4D que cambia:** se puede contar así, pero el 1/6 se escribe como *consecuencia* de D = 4, no como su causa.
- **Impuesto:** el lado con espín del paso 2 (contenido 12, coste 1/2), campos internos libres, D par, y que los giros de los planos sumen vueltas enteras. *No* hace falta supersimetría en el espacio.
- **Deducido:** tres planos, D = 4, tres clases. Quarks y leptones de una sola mano pagan 1/6 entre espín y carga, también sin supersimetría.
- **Seguir o cerrar: se cierra.** Es una lengua común con hipótesis. No da una causa nueva del 4.

# core-mattercost: lo que cuesta la materia

> **Nota del 31 de diciembre de 2026, integración 94.** El precio 1/(2n) de R14440 es para dimensiones pares. En D = 5 no vale 1/5, sino 1/4 (R15305).

> **Nota del 31 de diciembre de 2026, integración 91.** R14441 aguanta con la izquierda también girada (R14623), con los mismos signos en todas las operaciones. Que baste la carga entera sin planos ya no es conjetura: R14741, con hipótesis.

> **Nota del 31 de diciembre de 2026, integración 90.** **PRECISIÓN a R14441 y R14447** (`core-noplanes`, R14684, R14686): el 1/6 no es de toda la materia de una mano. Con los tres planos vale la prueba de este informe; que baste una carga común con valores enteros en los bosones, sin planos, es una conjetura (R14684).

> **Nota del 30 de diciembre de 2026, integración 89.** Registrado como R14440 a R14447. Programa repetido, misma salida.

## Una página para el propietario

**La regla.** Toda partícula sin masa gasta 1/2 en el lado con espín. Una unidad de una carga cuesta 1 ÷ (2 × nivel). El *nivel* dice cuántos planos llevan esa carga a la vez.

**Los tres costes.**

1. **Una vibración.** Cuesta 1. Da la gravedad en un lado sin espín.
2. **Una unidad de espín.** La lleva un plano: 1 ÷ (2 × 1) = **1/2**.
3. **Una unidad de la carga de la materia.** Es el giro común de los planos internos. Con tres planos: 1 ÷ (2 × 3) = **1/6**. Lo que falta, 1/2 − 1/6 = 1/3, está en las diferencias entre planos.

**¿Cuántos planos internos?** Se prueba de uno en uno; cada plano quita dos dimensiones a 10.

| Planos | D | Coste de la materia | Qué pasa |
|---|---|---|---|
| 1 | 8 | 1/2 + 0 | si los giros son vueltas enteras, ese plano no gira: cada partícula tiene gemela de la otra mano |
| 2 | 6 | 1/4 + 1/4 | la antimateria tiene la misma mano: es igual que la materia |
| **3** | **4** | **1/6 + 1/3** | **fuerza, materia y antimateria son distintas** |
| 4 | 2 | 1/8 + 3/8 | no queda sitio para la luz ni la gravedad |

**El quark también paga 1/6.** Espín 1/2: cuesta 1/8. Media unidad de carga: cuesta 1/24. Suma: 3/24 + 1/24 = 4/24 = **1/6**. *Esto no usa supersimetría.* En M50, que no la tiene, lo cumplen todos los fermiones de una sola mano.

**La cuenta de direcciones, seguida.**

1. 24 × 1 = 24. Cada dirección ocupa 1. Caben 24, y D = 26.
2. 24 × 1/2 = 12. Cada dirección ocupa 1 + 1/2. Caben 8, y D = 10.
3. 24 × 1/6 = 4. La carga ocupa 1; quedan 3. Cada dirección ocupa 1 + 1/2. Caben 2, y D = 4.

**Aviso sobre el tercer renglón.** En 1 y 2 el coste da las direcciones. *En 3 la flecha va al revés:* el 1/6 sale de haber puesto ya tres planos. La cuenta cierra, pero es una comprobación. El 4 sale de 10 − 6: tres planos por la mano de la materia.

**¿Y tu fórmula con 1/24, 1/48, 1/72 y 1/144?** Su suma, 1/12 por dirección, sale: 1/24 + 1/48 + 1/48. El último 1/48 es la parte de la carga común. *Que se parta en 1/72 + 1/144 no sale de aquí;* eso describe las vibraciones del lado izquierdo de una operación concreta.

**Los dos 1/6 no son la misma cosa.** El de la derecha es el precio de la materia en toda cuerda como estas. El −1/6 de la izquierda es de la operación elegida: hay 77 cuerdas guardadas sin él, y su materia paga lo mismo.

**Confianza.** *Las cuentas: demostradas a mano y comprobadas con código. Casi todo estaba ya en la línea. Un autor, sin revisar.*

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R14440 a R14449, solo propuestas. Nivel árbol, partículas sin masa. Programa: [core_mattercost.py](../scripts/core_mattercost.py), tres segundos, fracciones exactas. Salida: [core_mattercost.txt](../data/core_mattercost.txt). Sin pretensión de novedad.

## 1. Lo que ya estaba resuelto

1. **Parte 12, R10848:** en D = 4 con supersimetría a la derecha la materia cuesta (1/2) ÷ 3 = 1/6. Es una comprobación, no una deducción del 4.
2. **R10786:** «espacio + parejas + carga común» cierran solos la cuenta únicamente con tres planos: (n − 3)(3n − 4) = 0. Que deban cerrar solos se impone.
3. **R10901:** un fermión de materia gasta 1/24 en la carga común, solo si n = 3.
4. **R10906, R10909:** sin supersimetría hay escalares que pagan 0. La línea decía: «solo "toda la materia cuesta 1/6" usa supersimetría».
5. **Partes 24 y 26:** 1/72 y 1/144 son huellas de torres de paso 1/3 y 1/6 en el lado *izquierdo*, y solo con cierta operación.
6. **Partes 70 y 71, R12031:** 8 = 2 + 3 + 3; con supersimetría, n = 3 es el único caso.
7. **Parte 75:** nada observado obliga al segundo 2 de la operación.
8. **Parte 88:** el paso 3 es 8 − 6 + 2; −1/6, 1/72 y 1/144 no son eslabones.
9. **R14101 a R14103:** la materia con mano lleva una clase distinta de su opuesta.
10. **R11833 y R14160:** ninguna razón nueva para el tercio; tres planos girados por tercios dejan una cuenta impar del 3.

El lado (coste 1/2, espín 1, contenido 12) viene de `core-seen24` y `core-spinrule`. Este último está en revisión.

## 2. Las cuentas (R14440)

Un estado derecho tiene cuatro números: los de fuera (espín) y los n de dentro. q es la suma de los de dentro.

| n, D | Fuerza | Escalar de materia | Fermión de materia | Otros fermiones |
|---|---|---|---|---|
| 1, 8 | 1/2 + 0 + 0 | 0 + 1/2 + 0 | 3/8 + 1/8 + 0 | – |
| 2, 6 | 1/2 + 0 + 0 | 0 + 1/4 + 1/4 | 1/4 + 0 + 1/4 | 1/4 + 1/4 + 0 |
| **3, 4** | 1/2 + 0 + 0 | **0 + 1/6 + 1/3** | **1/8 + 1/24 + 1/3** | 1/8 + 3/8 + 0 |
| 4, 2 | no hay | 0 + 1/8 + 3/8 | 0 + 1/8 + 3/8 | 0 + 1/2 + 0 y 0 + 0 + 1/2 |

*Orden: espín + carga común + resto.* La antimateria cambia q por −q y paga lo mismo.

**Una igualdad para todo n.** El resto solo depende de la clase c = 0, 1, …, n − 1:

    resto = c (n − c) ÷ (2n)

Materia es c = 1: resto (n − 1)/(2n). Luego *espín + carga = 1/(2n), sea bosón o fermión*. Para el fermión, a mano: (4 − n)/8 + (n/2 − 1)²/(2n) = 1/(2n). ∎

**Consecuencia.** El coste 1/(2n) existe con cualquier n. *El coste no elige el 3.*

## 3. Sin supersimetría en el espacio

**3.1 ¿Sigue ahí la carga?** Sí como cuenta en cada partícula: los campos libres siguen y sus planos también. En un choque de tres campos las q suman cero. Con más campos puede cambiar en unidades enteras (R10903), y la red interna solo respeta giros sueltos. *No es una carga exacta del mundo.* Lo exacto es la fase de la operación.

**3.2 ¿Clase o carga?** Para separar materia de antimateria basta la clase. La carga solo reparte el 1/2 en 1/6 + 1/3.

**3.3 El enunciado que sobrevive (R14441).** *Hipótesis V:* en cada operación los tres giros derechos suman un número entero, con signos adecuados. *Es la supersimetría «salvo un signo»: el mundo puede no tenerla.*

> Con V y D = 4, todo fermión sin masa de una sola mano paga 1/8 + 1/24 = 1/6.

1. *En una clase que gira,* q = ±1/2 (R10902). Paga 1/6.
2. *Sin girar,* q = ±1/2 o ±3/2. Con ±3/2 los tres números de dentro son iguales. Por V, toda operación le da fase 0 o 1/2.
3. El estado con +3/2 tiene una mano y el de −3/2 la otra. Sus fases son opuestas, y 0 y 1/2 son iguales a sus opuestas. Ninguna operación los distingue: aparecen con las mismas cargas izquierdas. Hay las dos manos. ∎

*Comprobado en M50:* 1440 estados con |q| = 1/2, los 1440 de una mano, pagan 1/6. Los 352 con |q| = 3/2 pagan 1/2 y su mano neta es cero.

**Esto precisa R10909.** «Toda la materia cuesta 1/6» falla sin supersimetría para *escalares*, no para quarks y leptones, mientras valga V. Hay que contar espín y carga juntos. En M1, M56 y M60 vale V.

**Contraejemplo sin V:** la cuerda R9591, media vuelta en tres planos, suma 3/2. Tiene tres familias netas. Sus fermiones girados tienen q = 0 y pagan 1/8.

**3.4 ¿Dónde fallan n = 1 y 2 con solo «materia distinta de antimateria a igual mano»?**

- **n = 2: siempre.** La antipartícula tiene la misma mano (R8380). No hace falta nada más. En las cuentas: +1 y −1 son la misma clase de dos.
- **n = 1: el argumento del encargo no basta.** «No queda nada, luego la materia es la fuerza» solo vale con supersimetría. Un tercio de vuelta en ese plano da a las dos manos fases 1/6 y 5/6: *distintas*. No he mirado si alguna cuerda así dura.
- **Con V, n = 1 cae (R14442).** Un solo giro entero no gira. El plano queda quieto, y un plano quieto da a cada fermión un gemelo de la otra mano (el argumento de R11820, que está escrito para D = 4, vale igual).
- **Sin V,** a n = 1 lo quita otra cosa: la suma de cargas en D = 8, con color y fuerza débil observados (R8220).
- **n = 4:** los ocho bosones son materia; no hay fuerzas (R12031).

## 4. La fórmula del paso 3 (R14443)

**Lo que sale.** Contenido 24 × 1/6 = 4 = 3 (dos direcciones con pareja) + 1 (la carga). El resto también cierra: 24 × 1/3 = 8 = 6 posiciones internas + 2 diferencias. Por dirección: 1/24 + 1/48 + 1/48 = 1/12, y (1/6) ÷ (1/12) = 2.

**Lo que no sale.**

1. *No es una causa.* n = 3 da el 1/6 y también las dos direcciones. Leído al revés, «debe cerrar solo» elige n = 3 (R10786), pero hay que imponerlo.
2. *Nada pide que cierre.* **Contraejemplo en la misma cuerda:** la fuerza gasta su 1/2 entero en espín, y 24 × 1/2 = 12, mientras que los campos del espacio ocupan 3. La fuerza no cierra sola, y existe.
3. *1/48 = 1/72 + 1/144* es una igualdad de números (R10787).

**Una trampa.** 24 × 1/6 = 4 parece dar D = 4 directamente. **Es casualidad (R14444):** con dos planos, 24 × 1/4 = 6, y también es D = 6. La igualdad es (n − 2)(n − 3) = 0. No elige nada.

## 5. El 1/6 izquierdo y el derecho (R14445)

| | Derecho | Izquierdo |
|---|---|---|
| Qué es | precio de una unidad de carga de nivel 3 | energía de comienzo: carga² ÷ 2 − 1, con carga² = 5/3 |
| De qué depende | de que haya tres planos (y V) | de la operación elegida |
| Materia de M60 (solo tercios) | paga 1/6; ningún comienzo en −1/6 a la derecha | – |
| 77 cuerdas de R11921 | paga 1/6 | sin estado en −1/6 |
| Cuerda de D = 6 de R11067 | la materia paga 1/4 | comienza en −1/6 |

Los tres últimos renglones son los contraejemplos, en las dos direcciones. **Mismo número, dos cosas.** En M56, además, la clase de la operación tiene a la izquierda comienzos en −1/6 *y* en −1/3.

**Hay una excepción parcial, solo a la derecha.** En el giro (1, 1, −2)/6 el comienzo derecho −1/6 sí es el precio: ese estado y el de la materia tienen el mismo resto, 1/3, y se diferencian en una unidad de carga. Con (1, 1, −2)/3 el comienzo es 0, porque ya lleva la unidad. El precio es el mismo; el comienzo depende de la escritura (parte 26).

Ninguno de los dos es la hipercarga 1/6 del quark.

## 6. La ley en una lengua

1. **Hay gravedad:** contenido = 24 × coste. Una vibración cuesta 1: 24 direcciones, 26 como tope.
2. **Hay fermiones:** un lado lleva espín. Una unidad cuesta 1/2: contenido 12, 8 direcciones, 10 como tope.
3. **Hay fuerzas y la materia no es su antimateria a igual mano:** de los cuatro planos de ese lado, tres son internos. 8 − 6 = 2 direcciones, D = 4.
4. **Entonces** la unidad de carga de la materia cuesta 1/6.
5. **No se dice** por qué hay materia así, ni por qué la operación usa el 2 y el 3.

| Enunciado | Tipo | Contraejemplo o límite |
|---|---|---|
| Cuerda cerrada débil; el gravitón es una vibración suya | IMPUESTO | – |
| Campos internos libres; D par | IMPUESTO | – |
| V: los giros suman vueltas enteras | IMPUESTO | R9591 no la cumple |
| Hay fuerzas; la materia difiere de la antimateria a igual mano | OBSERVADO en 4D | – |
| Tres planos, D = 4, tres clases | **DEDUCIDO** | sin V, D = 8 pide además R8220 |
| Quarks y leptones pagan 1/6 | **DEDUCIDO** | sin V, 1/8 |
| 24 × 1/6 = 4 da el 4 | **FALSO como causa** | la fuerza; D = 6 |
| 1/72 y 1/144 | NO SALEN | – |

**Lo que se gana sobre las partes 12 y 71:** las tres unidades tienen nombre físico; el 1/6 del fermión no necesita supersimetría; y queda escrito que en el paso 3 la flecha va de los planos al coste.

**Lo que no:** V cambia una frase impuesta por otra más débil. Ya estaba en R10729 («una supercarga salvo signo») para un solo giro. Aquí vale para varias operaciones.

## 7. Límites

- La mano se midió en 4D: une dos hechos, no explica el 4.
- Solo estados sin masa. Con masa, las vibraciones de posición también giran.
- Con un interior no libre la carga común pide además otra simetría de superficie; no lo cubro.
- M50 es un laboratorio, no un candidato. M1, M56 y M60: V se lee en sus giros derechos; no he repetido sus listas.
- Corrido: `core_mattercost.py` y `ruff` sobre él. Ni pytest ni Lean. No he abierto literatura nueva.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14440 | On the side with spin, with n free inner planes, a massless state of class c leaves c (n - c)/(2n) outside spin and common charge, so matter pays 1/(2n) in spin plus common charge whether boson or fermion: 1/2, 1/4, 1/6, 1/8 for D = 8, 6, 4, 2 | symbolic; checked by code |
| R14441 | In D = 4, if the three right turns of every operation add to a whole number, every massless one-handed fermion pays 1/8 + 1/24 = 1/6, without spacetime supersymmetry; refines R10909. In M50 1440 of 1440, and the 352 states that pay 1/2 have no net hand | symbolic, written proof; numerical, exact |
| R14442 | With whole turns and even D, three inner planes are the only number with carriers of force and matter different from antimatter at equal hand, for any number of operations and without spacetime supersymmetry; without whole turns D = 8 is not excluded by this account and needs R8220 | symbolic, two observed inputs |
| R14443 | 24 x 1/6 = 4 = 3 (two directions with partners) + 1 (common charge) is a check of D = 4 and not its cause: the force in the same string does not close by itself | symbolic; restates R10786 and R10848 |
| R14444 | WARNING: 24 x cost of matter equals D for D = 6 as well as for D = 4, (n - 2)(n - 3) = 0 | symbolic |
| R14445 | The left -1/6 of the operation and the right 1/6 of matter are different things: strings without the first pay the second, and a D = 6 string has the first while its matter pays 1/4. Only for the turn (1,1,-2)/6 is the right start -1/6 the price of the unit of charge | symbolic, with stored counterexamples R11921 and R11067 |
| R14446 | COUNTEREXAMPLE to 'all handed matter pays 1/6': in the half turn of three planes (R9591) turned fermions have common charge 0 and pay 1/8 | symbolic; checked by code |
| R14447 | VERDICT: the three steps can be told in one language of cost and content, with hypotheses; in the third the arrow goes from the planes to the cost, and 1/72 and 1/144 do not follow | verdict |

R14448 a R14459 quedan libres. Dependencias: R14441 de R10902; R14442 de R8380, R11820 y R12031; R14443 de R10786, R10787 y R10848.

**Mapa:** ninguna cuerda cambia de estado. Vía «el coste de la materia elige el 4»: *apartada*, porque el coste es consecuencia.

## 9. Siguiente paso

Uno, corto: que un lector hostil ataque la prueba de R14441, sobre todo el punto 3 cuando la izquierda también gira (M1). No abrir otra búsqueda sobre el 1/6 sin una idea nueva.
