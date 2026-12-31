**Qué se construye:** un punto de M56 en el que el top toma su masa con tres campos, **un solo** up más con cuatro (el campo 25) y el tercero no la recibe hasta diez. Pesado, medio y ligero, por contar campos.
**Qué elección cambia:** M56 solo admite el campo 25 a voluntad si las tres parejas d de más son **pares**. Esa paridad ya no protege al protón. Con la paridad que lo protege, el 25 no se elige: lo fijan los demás valores y sale diminuto.
**Nuevo frente a conocido:** nuevos, los puntos con el 25 encendido, el Higgs del top ligero sin ajustar y la regla que fija el 25. Conocido (R11962, `core-charm56`): el «no» con la paridad del protón, que aquí se comprueba y se afina. **Elegido:** la cuerda, la paridad, los campos encendidos y el tamaño del 25. **Calculado:** los coeficientes hasta cuatro campos.

# build-stairs56: top, charm y up en tres peldaños distintos (R17173 a R17176 y R17247 a R17254 propuestos)

> **AVISO, 31 de diciembre de 2026 (integración 105).** Los términos de seis campos o más están contados y quitados los ceros exactos, sin coeficiente; el menor número de valores es una cota inferior (R17257, `build-tower`).

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. Un autor, sin revisar, nivel árbol, con supersimetría. Cuatro dimensiones, por la cuerda elegida.

## 1. La página corta

**Paso 1. La escalera.** Una masa pierde tamaño con cada campo de más que necesita.

- Tres campos: Q · u · Higgs. Masa g. Es el top.
- Cuatro campos: Q · u · Higgs · 25. Masa g × 3,161 × S/M_P, con S el valor del 25. Es el charm.
- Diez campos: siete valores multiplicados. Es el up.

**Paso 2. ¿Se puede encender el 25?** Depende de la paridad que protege al protón.

| Paridad | ¿25 encendido, con D = 0 y F = 0 hasta cuatro campos? |
|---|---|
| Las 192 que protegen al protón (parejas d de más impares) | **No** a voluntad. Solo inducido, por productos de nueve valores |
| Las de parejas d de más pares: 18 clases pasan los filtros de cargas | **Sí en 6.** En las otras 12, ninguno, demostrado por el programa |

**Paso 3. El mejor punto.** Clase 3, 28 valores, con el campo 135 apagado. Ningún número del Higgs está movido a mano:

| | Pesado | Medio | Ligero |
|---|---|---|---|
| up, en unidades de g | 1 | 0,0030 | 0 hasta cuatro valores; el primero lleva siete |
| down | 0,399 | **0,399** | 0 |
| leptón | 0,044 | 0,021 | 0 |

- El Higgs ligero sale solo, y es el del top: 182 y 183, con una parte de 0,0009 del 102.
- El 0,0030 lo he elegido yo, con X₂₅ = 0,00027. El 1, el 0 y que sea **un solo** up no los he elegido.

**Lo que sale mal, y es forzado en ese punto:**

1. El down pesado no es pareja del top. Es pareja de los Q ligeros: 0,0 en vez de cerca de 1.
2. Hay dos down pesados iguales.
3. El protón pide supercompañeras por encima de 8 · 10⁸ GeV, con todas las mezclas a 1. El techo del Higgs es 1,5 · 10⁸ (`core-proton`).
4. Las tres fuerzas no se juntan: error de 2,1 a 4,4. Se admite 0,5.

**Conclusión.** La escalera de los up existe en M56, con números de la cuerda. El punto no es nuestro mundo.

## 2. La paridad del protón (encargo 1)

*Corrección mía: propuse este paso en `build-mix` sin haber visto que R11962 ya daba el «no».* Lo que añado:

- **El «no» no viene de un coeficiente nulo.** Los 114 términos de F hasta cuatro campos tienen todos coeficiente distinto de cero. *`numerical`.*
- **Tampoco lo salva un 25 pequeño** compensado por términos de cinco o seis campos: ninguno, demostrado.
- **El obstáculo es una sola ecuación:** F(294) = 25 · 309. Todo lo demás se puede resolver.
- **Qué puede compensarla.** He mirado todos los productos de cuatro a ocho valores y he quitado los que son cero exacto. Con los que quedan no hay ningún conjunto, tampoco si se permiten dos componentes del mismo campo oculto.
- **Con nueve valores sí.** Hay un conjunto de 31 valores con todas las parejas pesadas. Nueve productos no nulos entran en la ecuación, y todos llevan el propio 309:

309 × (25 + producto de ocho valores) = 0, luego **25 = − producto de ocho valores**.

El 25 deja de ser libre. Escribo s para el factor de cada valor, 0,317 g √X. Si los ocho son iguales y el coeficiente vale 1, la masa media es cerca de 0,8 × s⁸ por producto:

| s | s⁸ | masa media / g, un producto |
|---|---|---|
| 0,3 | 0,000066 | 0,00005 |
| 0,4 | 0,00066 | 0,0005 |
| 0,5 | 0,0039 | 0,003 |

- En el punto resuelto varios valores son pequeños y sale 2 · 10⁻⁶. Lo medido es cerca de 0,003.
- *Los coeficientes de esos productos de diez campos no están calculados.* Por cargas, Q · u · H × los mismos ocho valores también está permitido, con un tamaño parecido. Es un orden de tamaño, no un número.

## 3. Las paridades con las parejas d pares (encargo 1)

Hay 48 clases distintas de campos pares. 18 dejan solo nuestras fuerzas y todas las parejas con masa, por cargas. Con el 25 encendido:

| Clases | D = 0, F = 0 a cuatro campos, solo nuestras fuerzas | Además, todas las parejas de más con masa |
|---|---|---|
| 3, 4, 8, 13 | sí | **sí** |
| 12, 17 | sí | sin decidir en 150 segundos |
| las otras doce | ninguno, demostrado | – |

- «Ninguno» supone que no se encienden dos componentes del mismo campo oculto. Sin esa condición sí hay candidatos por cargas, y no los he resuelto.
- En los puntos resueltos, D y F valen 10⁻²⁹ o menos. Quedan los 12 generadores nuestros y los 28 de SO(8) oculto.
- El color y la carga eléctrica no cambian: se encienden solo campos neutros. Las parejas de media carga tienen masa; la más ligera, de 10⁹ a 10¹² GeV según el punto.
- F = 0 con cinco campos: en las clases 3, 4 y 8 no aparece ningún término nuevo. En la 13 aparecen en siete ecuaciones. Más allá no lo he mirado.

## 4. La matriz de los up (encargo 2)

**Igual en todos los puntos con el Higgs 182 o 183:** 1, 3,161 · S/M_P, 0. En la clase 3 los términos de dos a cuatro valores no existen o son cero exacto.

**¿Qué rango tiene la masa media?** Sola, D = 0 deja X₂₅ entre casi cero y sin límite. Con X₂₅ hasta 6, el cociente va de 0 a 0,45. **Es libre.**

- *Con el 135 encendido* hay una relación, por F(294) = 0: el 25 vale 111 · 135 ÷ 309. El mismo 135 da masa al Higgs del top. Bajar el charm baja también esa masa, pero en ese punto solo hasta 0,03 g, que no basta.
- *Con el 135 apagado* el 309 también se apaga y el 25 queda suelto.

**Qué valor pide lo medido.** 0,003 = 3,161 × S/M_P da S/M_P ≈ 0,00095, unos 2,3 · 10¹⁵ GeV. La cuerda lo permite. No lo exige.

**El tercero.** En la clase 3 el primer término lleva siete valores: diez campos. Para el primer punto he comprobado que ninguno de esos productos es cero exacto. En el punto de 28 valores su tamaño sería cerca de 10⁻⁶ g, con coeficiente 1. *No está calculado.*

**No pasa en todas las clases.** En la 13 el tercero aparece ya con tres valores, y no queda por debajo del charm. En la 4, con cuatro.

## 5. El Higgs ligero sin ajustar

Esto no lo buscaba. La masa del Higgs del top viene de tres términos:

- 182 · H_d278 · 135 y 183 · H_d277 · 135;
- 182 · H_d232 · 25 · 133;
- 183 · H_d232 · 25 · 134.

**Con el 135 apagado** quedan los dos últimos, y los dos tocan al mismo compañero, el 232. Un compañero solo puede llevarse una combinación. **La otra queda sin masa**, y es Higgs del top. En la clase 3 ocurre sin mover ningún número.

*Alcance.* Es exacto hasta tres valores. Con cuatro aparecen términos que no son cero, y volverían a darle una masa grande. Quedan además dos parejas ligeras, no una. **No explica por qué el Higgs es ligero**; evita ajustar el primer orden.

## 6. Down y leptones (encargo 3)

| Higgs de los down | Quién toma la masa | Pareja del top |
|---|---|---|
| 299 (el ligero en la clase 3) | dos down **iguales**, con un valor | 0,0 |
| 277, 278 | nada hasta cuatro valores en la clase 3; Q ligeros en las 4 y 13. El tau sale con g, como el top | 0,0 |
| **232** (clases 4 y 13) | **el Q del top**, con un valor: de 0,23 a 0,27 | **1,0** |

**El 232 es el bueno, y el campo 25 lo estorba.** El término 182 · 232 · 25 · 133 lo hace pesado con el Higgs del top. He pedido lo que haría falta para tener los dos ligeros:

1. Clase 13, con el 135 apagado: el 25 no puede ser pequeño (X₂₅ > 0,3). Ninguno, demostrado.
2. Clase 4, con 135, 133 y 134 apagados: hay punto, pero el 301 hace pesado al 232.
3. Clase 4, con 301 y 302 también apagados: **ninguno, demostrado**, si las parejas de color han de tener masa con ocho valores o menos.

En las clases 12 y 17 no lo he mirado. *Es un obstáculo en lo buscado, no una imposibilidad de M56.*

## 7. Fuerzas y protón

| Punto | Error de las fuerzas a 10⁷ y 10⁹ GeV | Supercompañeras, mínimo por el protón (GeV) |
|---|---|---|
| clase 3, con 135 | 1,3 y 2,3 | 2,0 · 10⁸ |
| clase 3, sin 135 (el mejor en masas) | 2,1 y 3,3 | 7,9 · 10⁸ |
| clase 8, con 135 | 0,9 y 1,9 | 1,4 · 10⁸ |
| clase 13, con 135 | **0,0 y 0,8** | 9,7 · 10⁷ |
| clase 4, sin 135 | 2,0 y 3,0 | 3,3 · 10¹⁰ |
| paridad del protón, 25 inducido | 2,4 y 3,8 | 1,2 · 10⁶ |

El error usa la regla generosa de `core-m56`: cada masa puede bajar hasta la de las supercompañeras. **Con las masas del propio punto sería peor** (R12407). El mínimo del protón toma todas las mezclas igual a 1. Son puntos sueltos, sin buscar el mejor.

## 8. ¿Qué predice que no se puso? (encargo 4)

- **Ninguna medida sale como predicción.** El 0,003 es un número elegido para un número reproducido.
- *Estructura que no puse:* un solo up medio, el tercero con siete valores, y un Higgs del top sin masa hasta tres valores.
- *Estructura que contradice lo medido:* dos down pesados iguales, y emparejados con los Q ligeros.

## 9. Control de los coeficientes

Un programa de la línea daba valores falsos cuando el coeficiente del cambio de imagen es cero (`build_steps.lam`). Aquí uso otro motor, `m30_fine`, y he pasado el mismo control:

- 202 términos de cuatro campos. El menor de esos coeficientes es 0,408: ninguno es cero.
- Un segundo programa, `core_ratio56`, tampoco da cero en ninguno.
- Q · u · H · 25 vale 3,16114, el N₄ ya conocido.
- Los términos de seis a diez campos están **contados**, y quitados los ceros exactos, pero sin coeficiente.

## 10. Límites

- F = 0 solo hasta cuatro campos, y contados los de cinco. Los puntos son ejemplos, no vacíos.
- Las masas usan campos sin normalizar: el cambio por los valores encendidos no está calculado.
- «Demostrado» quiere decir que el programa entero cerró el caso en coma flotante.
- Los conjuntos son uno por clase. No es una búsqueda del mejor.
- No he corrido pytest ni Lean. `ruff` limpio.

## 11. Registro propuesto

| ID | Estado | Título |
|---|---|---|
| R17173 | numerical | *In the 192 proton-safe parities of M56 the only F equation that forbids field 25 is F(294) = 25 x 309 (one class; the others are images), and no non-zero product of up to eight values can balance it* |
| R17174 | numerical | *With nine values field 25 of M56 is fixed as minus a sum of products of eight values, in a 31-value set with every extra pair heavy; its size, not its coefficient, is estimated* |
| R17175 | numerical | *With the three extra d pairs even, 6 of the 18 parity classes of M56 that pass the charge filters allow field 25 with D = 0 and F = 0 to four fields; 4 of them with every extra pair heavy* |
| R17176 | numerical | *In a 28-value point of M56 the up matrix is g (1, 3.161 S/M_P, 0) with terms to four values, with no Higgs entry tuned* |
| R17247 | numerical | *In that parity class the third up-type mass first appears with seven values* |
| R17248 | numerical | *With field 135 off, the Higgs doublets 182 and 183 of M56 couple to one partner only up to three values, so one combination that gives the top its mass stays massless* |
| R17249 | numerical | *D = 0 and F = 0 to four fields leave the size of field 25 free: charm / top is chosen, not predicted* |
| R17250 | numerical | *In that point the two heaviest down-type quarks are equal and share nothing with the doublet of the top* |
| R17251 | numerical | *In M56 with field 25 on, H_d 232 is the partner that pairs the heavy down with the top, and 25 x 133 and 25 x 134 make it heavy with 182 and 183* |
| R17252 | numerical | *No set of parity class 4 keeps 182, 183 and 232 light with every coloured pair heavy to eight values; class 13 does not allow a small field 25 with 135 off* |
| R17253 | numerical | *The points with field 25 on need superpartners above 1e8 to 3e10 GeV for the proton, with every mixing 1* |
| R17254 | numerical | *202 four-field coefficients of M56 pass the guard against a vanishing picture-change coefficient* |

R17255 y R17256 quedan libres.

## 12. Siguiente paso exacto

Clases 12 y 17, que no he cerrado: ¿tienen un conjunto con el 25 encendido, el 135 apagado y los Higgs 182 y 232 ligeros a la vez? Es la única puerta que queda abierta aquí para que el down pesado sea pareja del top. Si no la hay, la escalera de los up y la pareja del bottom no caben juntas en M56 en lo buscado.

## 13. Archivos

`scripts/build_stairs56.py` (órdenes en la cabecera; casi todas en menos de dos minutos), `data/build_stairs56.json` (35 conjuntos de valores y las 18 paridades), `data/build_stairs56.txt` (salidas).

**Para el mapa:** M56: **candidata, sin cambio de estado**; escalera de los up construida con otra paridad, falla la pareja del bottom y no caben fuerzas ni protón.
