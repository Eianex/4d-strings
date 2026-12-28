# ORIGIN 20: en D = 8 la media vuelta siempre cae, viole C o no

> **Nota (integración 42, 28 de diciembre de 2026).** La media vuelta que viola C descansa ya en una cota y no en la búsqueda de R9386 ([origin-21.md](origin-21.md), R9423, R9424). R9395 queda sustituido por R9434.

> **Nota (integración 41, 28 de diciembre de 2026).** Registrado como R9380 a R9395. **R9386 entra como lo que es: el máximo de una búsqueda, no una cota.** Visto al integrar: la cuerda A ya está en ese valor. Sus 32 masas suman −873, −839, −863 y −878 con cortes 5, 5,5, 6 y 6,5: el error del corte allí es de 20 a 40, más que el 2 % que se da abajo. Sigue lejos de cero. **«La media vuelta entera» quiere decir sin girar nada por la izquierda:** las compensadas de órdenes 8 a 24 (R9043) no están en este espacio y siguen abiertas. R9392 entra como deducido de R8380, no como literatura, porque aquí no hay referencia.

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9380 a R9399, solo propuestas. Revisa y continúa [origin-19.md](origin-19.md). Un autor, sin revisar. Teoría de perturbaciones, a un lazo.

**Respuesta corta.** La cuerda B de origin-19 parecía estar a un paso de ser el contraejemplo de D = 8. No lo está. Que su mínimo cayera justo donde hay escalares sin masa **es un accidente**: hay puntos que violan C sin ellos. Que la cuerda caiga **no es un accidente**: la suma de las 32 masas² sale negativa en todos los puntos mirados de todo el espacio de la media vuelta. La selección sale reforzada, pero sigue siendo condicional.

**Palabras.**

- *Un lazo* es la primera corrección cuántica. *Nivel árbol* es antes de ella.
- Un *taquión* es un escalar con masa² negativa ya a nivel árbol.
- *Violar C* es distinguir materia de antimateria.
- *Caer* es tener masa² negativa a un lazo, o un término cúbico que abre una bajada a nivel árbol.
- *Media vuelta* es un giro de 180° del plano derecho. En D = 8 la cuerda tiene un solo plano derecho.
- *h* es el segundo ingrediente de estas cuerdas: cambia el signo de los fermiones y desplaza el lado izquierdo. Rompe la supersimetría. Sus escalares se llaman aquí *escalares de h*.
- *w_R²* es el cuadrado del momento derecho de un escalar de h. Con w_R² < 1 hay taquión; con w_R² = 1 no tiene masa; con w_R² > 1 es pesado.
- El *dilatón* fija la fuerza de todo y se mueve a un lazo en todos los casos. «Fijado» quiere decir siempre «salvo el dilatón».

Las masas² van en unidades de g²M_s⁶/(96π²)/(2π)⁴.

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumbaría** | **¿Buscado?** |
|---|---|---|---|
| D = 8, media vuelta, h de orden 2, rango 18, sin taquión | todas esas cuerdas forman **un solo espacio** de 32 direcciones | una cuerda así fuera del espacio | Es demostración (sección 2) |
| Lo mismo, y viola C | **no** obliga a tener escalares de h sin masa | — (es existencia) | Dos familias de puntos con todos pesados |
| Hay un escalar de h sin masa con momento izquierdo | **siempre** hay un cúbico a nivel árbol | uno sin cúbico | Es demostración |
| D = 8, media vuelta, con o sin C | la suma de las 32 masas² es **negativa**: siempre cae algo | un punto con suma ≥ 0 | Sí: 40 subidas y 34 recorridos por el borde. El valor más alto es **−863**. Numérico, no demostrado |
| D = 8, giros de 1/4 y 1/6 hechos girando un toro (E₈ × E₈ o SO(32)) | **siempre** hay taquión | un desplazamiento sin él | Sí: todos los desplazamientos, 10 862 casos |
| D = 8, giros de 1/4 y 1/6 sin toro que girar | nada | una cuerda sin taquión, que viole C y con todo positivo | **No. Es el hueco que queda** |
| D = 4, las mismas dos condiciones | 1005 y 1114 las cumplen | una masa² ≤ 0 | Sí, recalculadas con otro programa |

La dimensión no se impone en ninguna fila como resultado: cada una pasa el mismo examen.

**Observables reservados**, escritos antes de mirar: el signo de la suma de masas², el menor w_R² y el número de clases de violación de C. No se ajustó nada a ellos.

## Resultado

1. **La media vuelta de D = 8 queda descartada entera como vacío a un lazo**, no solo las cuerdas A y B. La parte de «un solo espacio» es demostración; la del signo es numérica.
2. **Las tres preguntas del encargo tienen respuestas distintas.** (a) «Violar C obliga a tener escalares sin masa»: **falso**. (b) «Los mínimos caen siempre en esos puntos»: **así salió en 15 de 15 descensos**, sin demostración. (c) «Entonces siempre hay cúbico»: **cierto**, salvo un caso especial que se describe abajo.
3. **Los giros de 1/4 y 1/6 que son giros de un toro tienen siempre taquión.**
4. **1005 y 1114 escapan por dos razones concretas**, y las dos faltan en la media vuelta de D = 8.
5. **D = 6 no compite en violación de C**, porque allí esa pregunta no se puede plantear. Por lo demás está abierto.

## 1. Revisión de origin-19

**La energía constante (R9260).** La demostración es correcta, y su frontera también: falla en cuanto (−1)^F está en el grupo. **El enunciado es demasiado amplio.** Dice «todo escalar neutro», y los 243 escalares girados del orden 3 son neutros en un punto cualquiera y sí tienen masa a un lazo. El propio origin-19 lo muestra en su sección 2. Debe decir «todo escalar neutro **no girado**», los que mueven el retículo. Ninguna conclusión cambia.

**Los órdenes impares mayores que 3 (R9262).** Repetí el recuento y da la misma lista. Dos límites que conviene escribir: supone una madre de Narain, y no cubre un giro impar combinado con (−1)^F, que es en realidad un giro de orden par.

**La cuerda B (R9269).** La rehíce, con A, por un método independiente: un retículo en vez de suma por letras.

| | origin-19 | ahora |
|---|---|---|
| diferencia de energía entre A y B | 45,22 | 45,22 |
| masas² de A en su mejor toro | −38,6 | −38 (24 direcciones), de +6,6 a +7,7 (8) |
| masas² de B en su mejor toro | +59,7 en las 4 del toro | +60 (10), +16 (1), −21 (4), −118 (12), −186 (4), −313 (1) |

El toro de B está bien fijado, como decía origin-19. Pero **B cae también a un lazo** por 21 direcciones que origin-19 no miró: líneas de Wilson. En ese punto hay además los escalares de h sin masa, con w_R² = 1,000 y sus cúbicos.

## 2. Todas las medias vueltas son un solo espacio

**La idea.** Una cuerda heterótica sin supersimetría en D = 8 equivale a un retículo de 18 + 2 direcciones donde los productos son enteros. Los vectores de norma par dan los bosones; los de norma impar, los escalares de h.

**El enunciado.** Si no hay taquión, el retículo se parte en dos: dos vectores de norma 1 puramente izquierdos, y un retículo K de 16 + 2 direcciones. La media vuelta cambia el signo de todo K. Los dos vectores serían taquiones; la media vuelta los elimina. *Simbólico.*

**Cómo se demuestra.** La función que cuenta estados con el giro dentro solo puede tener un polo más, con tres valores posibles: 0, 1/8 y 1/4. Cada valor fija cuántos vectores de norma 1 hay, y cuántas raíces. Contando direcciones libres, 1/8 y 1/4 piden más raíces perpendiculares de las que caben. Queda el 0, con exactamente dos vectores.

**Qué se gana.** Solo existe un K posible. La cuerda se elige moviendo un plano dentro de él: 2 × 16 = 32 direcciones, todas planas a nivel árbol. A y B son dos puntos de ese espacio. Las condiciones del encargo quedan escritas como ecuaciones sobre K:

| condición | ecuación |
|---|---|
| sin taquión | w_R² ≥ 1 para todo w de K con norma 1, y para todo w de norma 0 distinto de cero |
| sin escalares de h sin masa | lo mismo con > en vez de ≥, y ningún w de norma −1 puramente derecho |
| viola C | un vector característico de K es suma de raíces puramente izquierdas, salvo dobles |

«Raíz» es un vector de norma 2. «Característico» es un vector c con c·w de la misma paridad que w² para todo w.

## 3. ¿Accidente o forzado?

**(a) Violar C no obliga a tener escalares sin masa.** El menor número de raíces de la tercera ecuación solo puede ser **3 o 7**. El 7 es una clase nueva en este repositorio. Hay puntos de las dos clases con w_R² mayor que 1 en todo: el margen llega a 1,0787. Todos los escalares de h son allí pesados. *Que solo haya 3 y 7, simbólico; los puntos, numérico.*

**(b) Los mínimos de la energía.** Hice 15 descensos desde puntos de ese interior: 9 de clase 3 y 6 que parten de la clase 7. **Los 15 acaban en el borde**, donde un escalar de h pierde su masa, y con la energía aún bajando hacia fuera. No encontré ningún punto de reposo en el interior. *Numérico, 15 casos.*

**(c) El cúbico.** Un escalar de h sin masa con momento izquierdo w_L distinto de cero se acopla siempre con un escalar no girado: el que usa la corriente en la dirección w_L. Es la dirección que lo vuelve taquión al moverse. *Simbólico.* La excepción son los de norma −1 con w_L = 0, que no tienen ese cúbico.

**Lo que decide: la suma de las masas².** Si la suma de las 32 masas² es negativa, al menos una lo es, sin mirar cuál. Esa suma es una función exacta del punto. No depende de C.

| búsqueda del valor más alto | resultado |
|---|---|
| 40 subidas desde puntos al azar | entre −1048 y −1689 |
| 34 recorridos que siguen por el borde | el mejor, **−863**; 7 de ellos llegan a ese mismo valor |
| los otros valores a los que llegan varios | −1153, −1274, −1385, −1399, −1406 |

La región permitida es compacta: no hay un infinito por donde se escape. Que salidas distintas acaben en los mismos valores apoya que −863 es el máximo, **pero no lo demuestra**. Las subidas se quedaban atascadas en el borde en −1041; por eso añadí los recorridos. El valor está lejos de cero, y el error del corte es del 2 %.

**Conclusión.** El sitio exacto donde cae B es un accidente. Que caiga, no. Las 32 direcciones son planas a nivel árbol, así que ninguna fuerza las sujeta.

**De dónde viene el signo.** A primer orden, un escalar de un factor del grupo madre recibe +8·2h de los bosones y −32·I de los fermiones girados. Aquí h es el número de Coxeter del factor, e I mide cuánta materia girada siente. Los fermiones ganan en todos los factores quirales de clase 3:

| factor de la madre | bosones | fermiones |
|---|---|---|
| E₇ | 18 | 24 |
| D₆ | 10 | 16 |
| A₅ | 6 | 12 |
| A₁ con materia (2,2,2) | 2 | 8 |

La anomalía de D = 8 obliga a esa cantidad de fermiones: la misma materia que permite violar C empuja hacia abajo. *Argumento simbólico a primer orden; el signo final es el numérico de arriba.*

## 4. Giros de 1/4 y 1/6

**La condición que hereda todo giro par.** Un escalar de h con momento derecho no se puede eliminar girando el plano: el giro lo mezcla con sus imágenes, y una combinación sobrevive. Solo se eliminan los que no tienen momento derecho. Por eso w_R² ≥ 1 vale también aquí.

**Los que son giros de un toro.** Recorrí todos los desplazamientos compatibles, sin azar:

| giro | madre | casos | quedan sin taquión |
|---|---|---|---|
| 1/4 | E₈ × E₈ | 254 | 0 |
| 1/4 | SO(32) | 658 | 2 en el punto fijo; con cualquier tamaño de toro y sus líneas de Wilson, el mejor w_R² es 0,5: **taquión** |
| 1/6 | E₈ × E₈ | 3094 | 0 |
| 1/6 | SO(32) | 6856 | 0 |

**Los que no lo son.** Un giro de 1/4 cuya media vuelta ya esté libre de taquión queda excluido: lo descartan las ecuaciones modulares, y el único tipo que resta choca con el retículo. En 1/6, 84 de 213 tipos siguen permitidos.

**Dónde mirar.** Sea k el número de vectores de norma 1 puramente izquierdos, los que el giro tendría que eliminar. El resto del retículo deja o no sitio para w_R² ≥ 1:

| k | mejor w_R² hallado | ¿cabe? |
|---|---|---|
| 1, 2, 4, 8 (par) | 1,079 | sí |
| 3, 5, 6, 9 | 1,000 | solo justo en el borde |
| 7, 8 (impar), 10, 11, 12, 13, 14, 15, 16 | de 0,26 a 0,67 | no |

*Numérico: máximos de una búsqueda local con varias salidas.* El caso k = 0 no está hecho: ahí no hay nada que eliminar y la condición cambia. Según esta búsqueda, un contraejemplo de 1/4 o 1/6 con margen necesita k = 0, 1, 2, 4 u 8.

## 5. Por qué escapan 1005 y 1114, y qué pasa en D = 6

Las dos condiciones, sin nombrar la dimensión:

- **C1.** Ningún escalar de h con w_R² ≤ 1.
- **C2.** Los escalares que el giro conserva están solo en factores con suma positiva.

| | D = 8, media vuelta | 1005 (D = 4) | 1114 (D = 4) |
|---|---|---|---|
| C1: menor w_R² | hasta 1,079, con un trozo pequeño de espacio | **1,333** | **1,333** |
| C2: factores positivos | — | E₇: +41,9 | E₇: +62,5 |
| C2: factores negativos | los hay siempre | A₁ −913, U(1) −417 | A₁ −1078, D₈ −129, A₁ −398 |
| ¿el giro quita los negativos? | **no**: la media vuelta cambia de signo todo K y conserva todas las direcciones | **sí**: el giro de 1/3 no los toca, y eso los elimina | **sí** |

Los +41,9 y +62,5 salen de un programa nuevo. Los guardados eran 40,6 ± 1,2 y 62,4 ± 1,2.

**C1 mejora con más planos derechos.** En el punto más simétrico de cada caso, el menor w_R² posible para un retículo derecho genérico es 2/3 con A₂ (un plano, D = 8), 1 con D₄ (dos planos, D = 6) y 4/3 con E₆ (tres planos, D = 4). En D = 8 ese punto tiene taquión, en D = 6 está justo en el límite, y en D = 4 está libre. **Es un indicio, no una ley**: otros puntos de la misma dimensión dan otros números, y varios llegan a 2.

**D = 6: lo que se sabe y lo que no.**

| | D = 8 | D = 6 | D = 4 |
|---|---|---|---|
| ¿se puede violar C? | sí | **no**: cada partícula y su antipartícula tienen la misma mano | sí |
| C1 | posible | posible: 1,333 con E₈×E₈ → (D₈, D₈) sobre A₂ + A₂ | posible |
| C2 | falla en la media vuelta | **no estudiado**. En ese punto hay +103 en A₁, y −49 en D₈ y −100 en U(1): el giro tendría que quitar D₈ y U(1) | se cumple en 1005 y 1114 |
| ¿todo fijado, sin exigir C? | no se conoce | **no se sabe** | sí |

Lo mismo que en D = 6 pasa en D = 2 y D = 10. Violar C solo tiene sentido en D = 4 y 8. *Literatura estándar.* Así que D = 6 queda fuera por un hecho observado, la violación de C, y no porque caiga.

## 6. Veredicto

**Enunciado.** «Una cuerda heterótica sin taquión, que viola C, y en la que ningún escalar cae ni queda plano a nivel árbol y a un lazo, salvo el dilatón.» Hay ejemplos en D = 4. En D = 8 no se conoce ninguno, y ahora faltan el orden 3, los impares mayores, la media vuelta entera y los giros de 1/4 y 1/6 de un toro.

**La selección se refuerza y sigue abierta. No es una ley.**

| hipótesis | tipo |
|---|---|
| la materia tiene cargas distintas de la antimateria | **observado** |
| no hay taquión | **consistencia** del punto de partida |
| cuerda heterótica débil, rango sin reducir | **supuesto** |
| lado derecho hecho de giros de planos, y h de orden 2 | **supuesto** |
| un lazo basta para decidir | **supuesto**, y el más frágil |
| lo que un lazo no fija no cuenta como mundo estable | **supuesto** |

**Qué la tumbaría.** Una cuerda de D = 8 con giro de 1/4 o 1/6 que no venga de girar un toro, o de otro orden par, con w_R² > 1 y todas las masas² positivas. No la he construido ni excluido.

## Límites

- Un lazo, y el dilatón se mueve.
- El signo de la suma de masas² es una búsqueda numérica del máximo, no una cota demostrada.
- (b) son 15 descensos.
- La partición del retículo supone rango sin reducir y h de orden 2.
- No están: los giros pares sin toro, los órdenes pares 10, 14, 16, 18, 20, 24 y siguientes, los giros impares desde 1/5 combinados con (−1)^F.
- En la tabla de datos, las cuerdas que conservan un taquión sin momento sufren cancelaciones grandes: esas masas no son fiables y no se usan.
- La tabla de D = 6 mira solo puntos simétricos y la cuerda antes de girar.
- No he contrastado la novedad con la bibliografía.

## Registro propuesto

| ID | estado | título |
|---|---|---|
| R9380 | symbolic | *D = 8, half turn, h of order 2, rank 18: every tachyon-free string lies in one connected space; the lattice is Z^2 plus K = Z^(16,2), and the turn is -1 on K* |
| R9381 | symbolic | *In that space: no tachyon means w_R^2 >= 1 on the vectors of K of norm 1 and on the non-zero null ones; equality gives the massless scalars of the h sector* |
| R9382 | symbolic | *In that space, C is violated exactly when a characteristic vector of K is a sum of purely left roots modulo 2K; the least number of roots is 3 or 7* |
| R9383 | numerical | *D = 8, half turn: points of both kinds violate C with every scalar of the h sector massive (least w_R^2 up to 1.0787); massless h scalars are not forced* |
| R9384 | symbolic | *A massless scalar of the h sector with left momentum always has a tree-level cubic term with an untwisted scalar* |
| R9385 | numerical | *D = 8, half turn: 15 of 15 descents of the one-loop energy end where a scalar of the h sector becomes massless* |
| R9386 | numerical | *D = 8, half turn: the sum of the 32 one-loop masses squared is negative in the whole tachyon-free region (largest value found -863), so no such string is a vacuum, with or without C violation* |
| R9387 | heuristic | *Leading order: in every chiral factor of the first kind the twisted fermions required by the D = 8 anomaly outweigh the gauge bosons in the scalar masses* |
| R9388 | numerical | *D = 8: no quarter turn has a tachyon-free half turn as its square (linear programs and a lattice argument)* |
| R9389 | numerical | *D = 8: every quarter or sixth turn of a two-torus with E8 x E8 or SO(32) and h of order 2 has a tachyon, at any torus and Wilson lines* |
| R9390 | numerical | *D = 8, even turns: least w_R^2 as a function of the number k of purely left unit vectors; room above 1 found only for k = 1, 2, 4 and 8 (even); k = 0 not done* |
| R9391 | numerical | *The D = 4 strings 1005 and 1114 pass because h leaves w_R^2 >= 4/3 and the order 3 turn removes every factor with a negative one-loop mass; the half turn of D = 8 removes none* |
| R9392 | literature | *C violation by the spectrum can be asked only in D = 4 and 8; in D = 2, 6 and 10 a particle and its antiparticle have the same handedness* |
| R9393 | symbolic | *Correction of R9260: the constant energy holds along neutral untwisted scalars; the 243 twisted scalars of order 3 are neutral at a generic point and do get a one-loop mass* |
| R9394 | numerical | *Completion of R9269: at its best torus the second half-turn string also has 21 untwisted directions with negative one-loop mass* |
| R9395 | numerical | *No known D = 8 string is tachyon-free, violates C and keeps every scalar but the dilaton at one loop; the half turn and the geometric even turns are closed. Conditional: non-geometric quarter and sixth turns and other even orders are open* |

R9396 a R9399 quedan sin usar. R9395 actualiza R9273.

## Siguiente paso exacto

1. **Giros de 1/4 y 1/6 sin toro**, con k = 1, 2, 4 u 8 vectores de norma 1 (y cerrar k = 0). Buscar una simetría de orden 4 o 6 de ese retículo que gire el plano y elimine los k. Es una lista finita de clases, no un sorteo.
2. **Demostrar el signo de la suma de masas²** en la media vuelta: acotar la función de un vector que ya está escrita en `origin20_energy.py`.
3. **C2 en D = 6**: aplicar los giros al punto (D₈, D₈) sobre A₂ + A₂. Diría si D = 6 también se fija cuando no se exige C.

## Cómo repetirlo

Desde `agents/opus-5.5-high/scripts/`. Datos en `agents/opus-5.5-high/data/origin20.json`.

| programa | qué hace |
|---|---|
| `origin20_test.py` | 8 comprobaciones (73 s) |
| `origin20_map.py` | cuerdas A y B en el espacio nuevo |
| `origin20_room.py`, `origin20_units.py 2 4 8` | margen de w_R², según k |
| `origin20_energy.py`, `origin20_minima.py all 0 2` | energía, masas² y descensos (1 min cada uno) |
| `origin20_trace.py all 0 5` y `slide 5 all` | máximo de la suma de masas² (30 s cada uno; `slide` parte de los finales guardados en `/tmp/origin-20`) |
| `origin20_even.py 8 12` | programas lineales de 1/4 y 1/6 |
| `origin20_quarter.py 4 6 8 12`, `origin20_quarter32.py` | giros de un toro |
| `origin20_dims.py` / `check` | la misma cuerda en D = 8, 6 y 4; control con 1005 y 1114 |

## Líneas para el mapa

| nombre | estado | razón |
|---|---|---|
| D = 8, media vuelta (toda la clase, con A y B) | descartado | siempre cae un escalar a un lazo (numérico) |
| D = 8, giros de 1/4 y 1/6 de un toro | descartado | siempre hay taquión |
| D = 8, giros pares sin toro | abierto | falsador vivo |
| D = 6 con todo fijado | abierto | no puede violar C; lo demás, sin estudiar |
| 1005 y 1114 (D = 4) | vivo | laboratorio; pasan C1 y C2 |
| «Un lazo fija todo menos el dilatón» como selección | candidato | reforzada, condicional |
