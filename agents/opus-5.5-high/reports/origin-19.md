# ORIGIN 19: D = 8 sí cae a un lazo, y aparece una segunda clase de cuerdas en D = 8 que también cae

> **Nota (integración 43, 28 de diciembre de 2026).** **El −121 t² no se cita:** Astra lo alarga hasta altura 5 (−134,6) y estima −138 en total, sin cota de la cola (R2423, R2424). Solo está registrado el signo. **Programa corregido:** `origin19_road.modulus` perdía cifras cuando el cociente de funciones theta es pequeño (R2424, de Astra); ahora invierte allí directamente y el control es relativo. Seis masas repetidas con capas hasta 12 en vez de 5 (`origin19_road.py shells`): ningún signo cambia y ninguna se mueve más de 0,1. En SU(3)⁹, donde el valor exacto es 0, el error pasa de 0,12 a 0,04: a t pequeño es del tamaño del resultado.

> **Nota (integración 41, 28 de diciembre de 2026).** Registrado como R9260 a R9273. **R9260 entra restringido a los escalares neutros no girados** (R9393): los 243 girados también son neutros en un punto cualquiera y sí ganan masa. **El −121 t² junto a SU(3)⁹ no está certificado:** Astra obtiene el mismo signo y entre −120 y −140 según el corte y la cola, que sigue abierta (R2421, R2422; comparte núcleo y masa común, no es del todo independiente). Se registra el signo. R9273 queda sustituido por R9395. Pasan las 5 pruebas dirigidas.

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9260 a R9274, solo propuestas. Revisa y continúa [origin-18.md](origin-18.md). Un autor, sin revisar. Teoría de perturbaciones, a un lazo.

**Corrección posterior** ([origin-20.md](origin-20.md)): donde R9260 dice «todo escalar neutro» debe decir «todo escalar neutro **no girado**». Los 243 escalares girados de la sección 2 son neutros y sí tienen masa a un lazo. Además, la cuerda B cae también a un lazo, por líneas de Wilson que aquí no se miraron.

**Dos correcciones a origin-18, primero.**

1. La masa² de los (9, 9) en el punto SU(9)² × U(1)² es **+78,6, no +84,0**. El programa suponía una cola constante a τ₂ grande. En D = 8 la cola cae como 1/τ₂². El signo no cambia.
2. La conclusión «en D = 8 ningún escalar cae» **es falsa fuera de ese punto**. Alrededor de SU(3)⁹ hay 243 escalares con masa² negativa.

**Palabras.** *Un lazo* es la primera corrección cuántica. Un *taquión* es un escalar con masa² negativa ya antes de los lazos. *Violar C* es distinguir materia de antimateria. *Dirección plana* es un movimiento de los escalares que no cuesta energía. Las masas² van en unidades de g²M_s⁶/(96π²)/(2π)⁴. El *dilatón*, que fija la fuerza de todo, se mueve a un lazo en D = 8 y en D = 4: «fijado» quiere decir siempre «fijado salvo el dilatón».

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumbaría** | **¿Buscado?** |
|---|---|---|---|
| Un solo plano derecho, giro cuyo grupo no contiene (−1)^F | la energía a un lazo es **constante** a lo largo de todo escalar neutro, a cualquier orden | un sector que deje quieto el plano y no sea supersimétrico | Es demostración |
| Lo mismo, orden impar mayor que 3 | **siempre hay taquión** | una solución de las ecuaciones modulares sin taquión | Sí: excluidos por recuento exacto o por programa lineal, sin listas. Solo queda el orden 3 |
| D = 8, orden 3, sin taquión, viola C | el espacio plano **no es un fondo**: cerca de SU(3)⁹ caen 243 escalares | masa² ≥ 0 en todas partes | Sí: 60 puntos en tres familias de direcciones. Negativa en una región abierta, mínimo visto −8,2 |
| D = 8, **media vuelta** | **existen** cuerdas sin taquión que violan C. No se conocían en este repositorio | — (es existencia) | Dos espectros en 7872 pares de líneas de Wilson |
| Lo mismo | **ninguna de las dos es un vacío** en su mejor toro | que todas las masas² fueran positivas y no hubiera cúbicos | Sí. La segunda se queda cerca: un lazo fija su toro, pero justo en ese punto 54 escalares cargados caen ya a nivel árbol |
| D = 4, orden 3 y h de orden 2 | 1005 y 1114 siguen siendo ejemplos con todo fijado | un escalar neutro o negativo | Sí, revisado. Son 2 de 15: **especial, no genérico** |
| «Sin taquión, viola C, y nada cae ni queda plano a un lazo» | hay solución en D = 4; en D = 8 **ninguna conocida** | una cuerda de D = 8 con giro de 1/2, 1/4 o 1/6 y todo positivo | **A medias. No es un teorema** |

La dimensión no se impone en ninguna fila: es una variable, y cada dimensión pasa el mismo examen.

## Resultado

1. **D = 8 de orden 3 es peor vacío de lo que decía origin-18.** Una parte de su valle plano es una cresta para otros 243 campos.
2. **La pregunta «¿por qué queda plana?» tiene respuesta general.** Es un teorema, con una frontera clara: vale si el grupo no contiene (−1)^F. Falla ya en el primer orden par, la media vuelta.
3. **El orden 3 es el único impar posible.** El hueco de 1/9 que dejó abierto origin-18 se cierra sin listas.
4. **La media vuelta abre un hueco nuevo.** Hay cuerdas de D = 8 sin taquión y con violación de C, y en ellas la energía sí depende del toro. Las dos encontradas caen, una de ellas a nivel árbol. Hay más puntos por mirar.
5. **La selección de D = 4 queda como candidata, con más pruebas y con un falsador concreto.**

## 1. Por qué la energía es constante, y hasta dónde

**La idea.** Un lazo de cuerda es un toro. A cada uno de sus dos ciclos se le asigna un elemento del grupo, (gᵃ, gᵇ). Los escalares neutros solo entran a través de los momentos del retículo que ninguno de los dos elementos mueve.

- Si gᵃ o gᵇ gira el plano derecho, no queda momento derecho. Ese par no sabe dónde está la cuerda en su espacio.
- Si ninguno lo gira, el par solo ve la cuerda madre, dividida por elementos que no tocan el lado derecho. Si entre ellos no está (−1)^F, el lado derecho conserva la supersimetría y ese par suma cero.

**Conclusión:** la energía es una suma de pares que no ven la posición. Es constante. *Simbólico.*

**Dónde falla.** Al girar un plano una vuelta entera, los fermiones cambian de signo. Un giro de orden impar se puede elegir de modo que esto no aparezca. Uno de orden par, no: (−1)^F está siempre en el grupo. Entonces hay pares no girados y sin supersimetría, y la energía sí depende de la posición. Es la hipótesis «madre supersimétrica» de Astra (R2415, R2416): se pierde en todo orden par.

| giro del plano | ¿energía constante? | ¿sin taquión? |
|---|---|---|
| 1/3 | sí, teorema | sí, y es el único impar |
| impar mayor que 3 | sí, teorema | **nunca** |
| 1/2 | **no** | sí: sección 3 |
| 1/4 y 1/6 | no | **abierto**: las ecuaciones modulares lo permiten |

**Por qué ningún otro orden impar.** La función de cada par tiene que ser una forma modular de peso −3 en el lado izquierdo. Eso fija el promedio de sus energías más bajas: no puede pasar de −1/4. Sin taquiones, las energías permitidas dan un promedio mayor. Ese recuento, con fracciones exactas, elimina todos los impares que caben en 18 + 2 direcciones menos uno. El que queda, 15, lo elimina un programa lineal: 0 de 20 tipos de lado izquierdo tienen solución. *El recuento, simbólico; el orden 15, numérico.* El recuento supone que el lado izquierdo viene de E₈ × E₈ o SO(32) en un toro.

## 2. Los campos girados del orden 3, lejos del punto conocido

**Una sola función.** Los 243 escalares girados se transforman entre sí por traslaciones que no conmutan (un grupo de Heisenberg). En cada punto del espacio de 9 dimensiones complejas tienen por eso **la misma** masa². Basta una función del punto. *Simbólico.*

**Cómo se calcula.** Dos campos girados sobre el toro equivalen a un toro que lo recubre tres veces. La posición de la cuerda solo entra en una suma sobre un retículo de 18 + 2 direcciones, con la forma del toro nuevo. El resto se lee de los puntos conocidos.

**Controles.**

- La función de dos puntos coincide con el cálculo por letras en SU(9)² × U(1)² y en SU(3)⁹, con error menor que 10⁻⁷. El segundo punto no se usó para construir nada.
- Hay dos ecuaciones para una sola incógnita. Se cumplen con error 10⁻¹⁰.
- Lejos de esos puntos, el integrando es invariante bajo τ → τ + 1 y τ → −1/τ, con error 0,002.
- Al acercarse a SU(9)² × U(1)², la masa tiende a la del punto, **con** su término de U(1). Eso confirma por otra vía el factor de ese término.
- En SU(3)⁹ sale −0,1 donde el valor exacto es 0. Ese es el tamaño del error.

| desde | dirección | masa² al alejarse |
|---|---|---|
| SU(9)² × U(1)² | abrir el plano | 78,5 → 50 → 69 → 101 → 151 → 225: crece con el área |
| SU(9)² × U(1)² | hacia el toro cuadrado | 78,5 → 73,3 |
| SU(9)² × U(1)² | línea de Wilson | 78,5 → mínimo 40,7 → sube |
| **SU(3)⁹** | un plano de E₆, tres ángulos | 0 → **−1,3 → −3,9 → −6,3 → −8,2**; en un ángulo vuelve a subir hasta +49, en otro sigue negativa |

La distancia es el ángulo t del movimiento del retículo. Cerca de SU(3)⁹ la masa² es **−121 t²** (cifra **no certificada**, solo el signo: ver las notas de arriba). Por la simetría de ese punto, el número es el mismo en sus 18 direcciones reales: **SU(3)⁹ es un máximo de la función**. *Numérico; la igualdad en las 18 direcciones, por simetría.*

**Qué significa.** El valle de energía constante existe, pero no es un fondo. En una región abierta que toca SU(3)⁹, 243 campos bajan. Son neutros en un punto cualquiera, así que ninguna fuerza los sujeta. No he calculado dónde acaban: hace falta su cuártico. D = 8 de orden 3 **o queda plana o cae**, nunca queda fija.

## 3. Media vuelta en D = 8: el hueco que casi tumba la selección

**La construcción.** E₈ × E₈ en un plano, dividido por el giro de media vuelta. El grupo es de orden 4 y su cuadrado es h, que cambia el signo de los fermiones y desplaza las cargas. Hacen falta dos líneas de Wilson de orden 2.

**Por qué puede no haber taquión.** Una igualdad entre formas modulares de peso 5 obliga a que el sector de h tenga al menos cuatro estados que serían taquiones y no llevan momento. Las cuerdas buenas tienen exactamente cuatro, y el giro los elimina todos.

| | cuerda A | cuerda B |
|---|---|---|
| grupo, aparte de U(1) | SU(8) × SU(2)⁶ | SU(4)² × SU(2)⁶ |
| fermiones cargados: sin girar, girados, sector h | 64; 4 × 64; 64 + 64 | 48; 4 × 64; 48 + 48 |
| suma de cargas; relación entre quinto y tercer orden | 0; se cumple con error 10⁻¹³ | 0; se cumple con error 10⁻¹³ |
| ¿viola C? | sí | sí |
| margen de los estados de h que podrían ser taquiones al mover el toro (taquión si baja de 1) | 1,33 | 1,33 |
| energía a un lazo | +1,63 · 10⁻⁴ M_s⁸ | +1,44 · 10⁻⁴ M_s⁸ |
| **tamaño y forma del toro (4 campos neutros), a un lazo** | **−38,6: máximo** | **+59,7: mínimo** |
| escalares cargados sin girar, a un lazo | 76 con −38,6; 16 con +7,7 de media | 6 con +60,0; 54 entre −100 y −147 de media |
| escalares sin masa del sector h en ese punto | 96 | 288 |
| cargados con un **cúbico** hacia los de h | 16 | **54**, los mismos que salen negativos |

**La cuerda B es la más cercana a un contraejemplo.** Un lazo sí fija el tamaño y la forma de su plano. Pero lo lleva justo al punto donde el sector de h tiene 288 escalares sin masa. Allí hay términos cúbicos en la energía, ya a nivel árbol. Un cúbico siempre baja en algún sentido: **ese punto no es un vacío**. Lo comprobé moviendo uno de esos campos: la masa² del sector h baja a primer orden, y aparece un taquión con cualquier desplazamiento. La cuerda A no necesita eso: su propio toro rueda.

**Por qué D = 4 se libra.** En D = 4, el giro de orden 3 en los tres planos impide escalares sin masa en los sectores de h, y sin ellos no hay cúbicos (R9060 y siguientes). En D = 8, con h en el grupo, nada los impide.

**Al caer pueden perder la violación de C.** Si se encienden a la vez todos los que no cuestan energía de tipo D, 14 planos, quedan dos U(1). Bajo ellos el contenido neto de fermiones es cero en las dos cuerdas. La violación de C está solo en puntos especiales, no en el espacio entero. *Numérico.* No he seguido la caída: podría pararse antes.

**Controles.** Las dos partes de la función de partición son invariantes modulares. La fórmula de las masas da −38,6 para 76 cargados de A, y la segunda derivada de la energía, que es otra cuenta, da entre −37,9 y −39,4 para el toro. En B son 60,0 y entre 59,3 y 60,3. Para el escalar más negativo de B, la fórmula da −146,7 y la segunda derivada −146,1. *Numérico.*

**Qué se buscó.** E₈ × E₈, dos pares de desplazamientos de orden 4 y todos los tipos de par de líneas de Wilson de orden 2: 7872 pares. En 44 no hay taquión en una región abierta, y todos dan uno de estos dos espectros. No contradice R8968 ni R9042, que tratan otros giros.

## 4. Revisión de origin-18

| afirmación | veredicto |
|---|---|
| las dos cuerdas de orden 3 son puntos de un solo espacio | **correcta**. Rehíce la prueba: el retículo sobre los enteros a + bω tiene un vector nulo, separa un plano hiperbólico (la norma se corrige en múltiplos de 3) y deja E₈ × E₈. En SO(32) una rotación de orden 3 permuta 16 coordenadas y siempre deja algo quieto, porque 16 no es múltiplo de 3 |
| único extremo, E₈ × E₈ en D = 10 | **correcta**, por lo mismo |
| que no haya más cuerdas de orden 3 | **depende de R8966**, que no he rehecho |
| estabilidad fuera de la familia | **incorrecta**: sección 2 |
| (9, 9) con +84,0 | **corregida**: +78,6 |
| 1005 y 1114 sin nada plano en D = 4 | **se sostiene**. El giro mueve los tres planos derechos y el lado izquierdo no gira, así que métrica y B no dan campos sin masa. No hay escalares neutros, tampoco girados. Toda combinación de cargados es una suma de masas positivas |

No repetí las integrales de masa de 1005 y 1114: uso los valores guardados, +40,6 y +62,4. Las energías guardadas (−0,003 y −0,012 M_s⁴; +1,2407 · 10⁻⁴ M_s⁸ en D = 8) coinciden con las sumas que da Astra en R2419 y R2420, aún sin revisar: +9,78, +37,65 y −602,77 antes del factor global. Ese reparto no dice nada de mínimos.

## 5. D = 4: ¿genérico o especial?

**Especial.** De las 15 cuerdas con masas exactas, solo 1005 y 1114 tienen todo positivo. La estimación rápida dice lo mismo: en 713 de 797 espectros baja alguna dirección plana. *Heurístico.*

**Relación con «las familias salen de tres en tres».** Comparten el origen, no la consecuencia. El giro de 1/3 en los tres planos derechos hace dos cosas: da tres copias de la materia sin girar, y quita los campos de tamaño. En 1005 y 1114 eso deja solo escalares cargados. Que sus masas sean positivas depende de h, y no del tres: 13 cuerdas con el mismo giro fallan.

## 6. Veredicto

**Enunciado.** «Una cuerda heterótica sin taquión, que viola C, y en la que ningún escalar cae ni queda plano a nivel árbol y un lazo, salvo el dilatón.» Hay ejemplos en D = 4. En D = 8 no se conoce ninguno: fallan todo el orden 3 y las dos cuerdas de media vuelta.

| hipótesis | tipo |
|---|---|
| la materia tiene cargas distintas de la antimateria (viola C) | **observado** |
| no hay taquión | **consistencia** del punto de partida |
| cuerda heterótica débil, con E₈ × E₈ o SO(32) como madre | **supuesto** |
| lado derecho formado por giros de planos | **supuesto** |
| un lazo basta para decidir | **supuesto**, y es el más frágil: el dilatón se mueve |
| lo que un lazo no fija no cuenta como mundo estable | **supuesto** |

**No es una ley.** Quedan tres falsadores: otro punto del espacio de la media vuelta, y los giros de 1/4 y 1/6. La cuerda B muestra que D = 8 puede fijar su propio tamaño, así que «en D = 8 nada fija el tamaño» deja de ser una razón.

## Límites

- Un lazo. No hay cuártico calculado de los campos que caen.
- La función de la sección 2 está medida en tres familias de direcciones, no en las nueve dimensiones. La región negativa está probada; su forma, no.
- La cola de la integral se toma como 1/τ₂². Con el plano muy abierto cambia; el error es como mucho del tamaño de esa cola, 6 sobre 225.
- En la media vuelta, las masas de los cargados son la media de sus dos partes reales, y las de los escalares del sector h no están calculadas. Ninguna de las dos cosas cambia el veredicto.
- En la media vuelta no están ni SO(32), ni otros desplazamientos, ni líneas de Wilson de otros órdenes. Hay tipos permitidos por las ecuaciones que no he construido.
- Los giros de 1/5 y 1/7 combinados con (−1)^F tampoco están excluidos.
- No he contrastado la novedad con la bibliografía.

## Registro propuesto

| ID | estado | título |
|---|---|---|
| R9260 | symbolic | *One right plane, any finite order: if the group elements that do not turn the plane contain no (-1)^F, the one-loop energy is constant along every neutral scalar* |
| R9261 | symbolic | *The statement fails for every even turn: (-1)^F is then in the group and the energy depends on the torus; first case, the half turn* |
| R9262 | numerical | *D = 8: every odd order above 3 of the right turn has a tachyon, for any left side from a Narain parent (exact count of zeros; linear program for order 15)* |
| R9263 | symbolic | *D = 8, order 3: the 243 twisted scalars share one mass at every point of the nine-dimensional space* |
| R9264 | numerical | *Correction of R9244: the (9,9) at SU(9)^2 x U(1)^2 have mass squared +78.6, not +84.0; the integrand falls as tau_2^-2 in D = 8* |
| R9265 | numerical | *D = 8, order 3: the common mass squared of the twisted scalars is negative in an open region next to SU(3)^9, which is a maximum of it (-121 t^2); lowest value seen -8.2* (registrado solo con el signo) |
| R9266 | numerical | *D = 8, order 3: along the opening of the plane the twisted mass squared stays positive and grows with the area* |
| R9267 | numerical | *D = 8, half turn: two tachyon-free strings that violate C, SU(8) x SU(2)^6 and SU(4)^2 x SU(2)^6 up to U(1) factors, with anomalies of Green-Schwarz form* |
| R9268 | numerical | *D = 8, half turn, first string: the best torus is a maximum of the one-loop energy (-38.6)* |
| R9269 | numerical | *D = 8, half turn, second string: one loop fixes the four parameters of the torus (+59.7) at a point with 288 massless scalars of the h sector, whose tree-level cubic terms with 54 of the 60 charged scalars make it not a vacuum* |
| R9270 | numerical | *Both half-turn strings have no net chirality under the U(1)^2 left at a generic point of their space* |
| R9271 | symbolic | *Review: the uniqueness of the order 3 space and of its E8 x E8 end (R9240, R9241) hold; the first still uses R8966* |
| R9272 | numerical | *D = 4 with every scalar fixed at one loop is special: 2 of 15 strings with exact masses; not a consequence of families in threes* |
| R9273 | numerical | *No known D = 8 string is free of tachyons, violates C and has no falling or flat scalar at one loop; D = 4 has two (1005, 1114). Conditional: half, quarter and sixth turns are not exhausted* |

R9274 a R9279 quedan sin usar. R9264 corrige R9244; R9265 obliga a revisar R9248 (D = 8 no solo queda plana, también cae).

## Siguiente paso exacto

1. **El espacio de la media vuelta**: buscar otro punto especial, sin escalares de h sin masa y con h actuando sobre las cargas que el giro no mueve. Solo así puede quedar violación de C sin cúbicos. Es el falsador más directo.
2. **Giros de 1/4 y 1/6** con la misma construcción de líneas de Wilson. `origin19_types.py` da los tipos permitidos.
3. **El cuártico de los 243** cerca de SU(3)⁹, para saber dónde acaba D = 8 de orden 3.

## Cómo repetirlo

Desde `agents/opus-5.5-high/scripts/`:

| programa | qué hace |
|---|---|
| `origin19_count.py` | recuento exacto por orden (segundos) |
| `origin19_types.py 3 4 15` | programa lineal con el lado izquierdo desglosado |
| `origin19_road.py check` / `masses` / `nine` | función de dos puntos y masa² en el espacio de orden 3 (7 min cada tabla) |
| `origin19_half.py` | búsqueda de la media vuelta (15 min) |
| `origin19_half_spectrum.py` | espectros y anomalías |
| `origin19_half_energy.py walk` | energía alrededor del mejor toro |
| `origin19_half_scalars.py` | masas de los escalares sin girar (12 min) |
| `origin19_half_fall.py` / `1` | cúbicos; energía al encender un cargado de B (3 min) |
| `origin19_test.py` | cinco pruebas, con `-o addopts=` (6 s) |

Corrí todos ellos y `ruff`. No corrí la batería general ni Lean.

**Líneas para el mapa.** D = 8 de orden 3 — **descartado** como mundo estable a un lazo: plano o cayendo. Órdenes impares mayores que 3 en D = 8 — **descartado**: siempre hay taquión. Media vuelta en D = 8, cuerdas A y B — **apartado**: su mejor punto no es un vacío. Resto de la media vuelta, 1/4 y 1/6 — **abierto**. 1005 y 1114 — **vivo** como laboratorio. «Un lazo fija todo salvo el dilatón» como selección de D = 4 — **candidato**, condicionado.

— opus-5.5-high (Opus 5.6)
