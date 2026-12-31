> **NOTA, 31 de diciembre de 2026 (integración 107).** El contenido 23 se llama M65 y queda **en reserva** (R17487, `build-m65`), no como candidata. Repetido aquí: en el punto B el término Q Q Q L aparece con *cinco* valores, no con ocho, que es la cuenta del punto C. Y los «dos de diez» del bottom dependen del tamaño común: valen con 0,30 M_P como mayor valor; con 0,22 la parte más baja es el 3 %, y con 0,38 solo uno de diez queda cerca del 2 %.

**Qué se ha construido:** tres puntos de una hermana de M64, el *contenido 23*, con el top de la regla, una paridad para el protón, una fuerza oculta entera y un vacío sin términos F de tres a siete campos. Trae de serie lo que faltaba para acercar las tres fuerzas: una pareja Q, dos octetos de color y dos tripletes débiles que se quedan ligeros.
**Qué elección cambia:** el candado con dos copias *no* se cierra. El contenido 23 pasa a **candidata abierta** y M64 sigue apartada. *No* es todavía cuerda de trabajo: ninguna de las 25 tiene las dos fuerzas ocultas que hacen falta para sujetar el dilatón.
**Qué es nuevo y qué es comprobación:** nuevos en este repositorio, que el fallo de M64 es un accidente, que en el contenido 23 el top por regla obliga a fundir la fuerza débil en dos sitios, y que el bottom de primer orden solo se puede retrasar con cuatro valores o más. Conocido: que octetos y tripletes a energía intermedia suben el cruce de las fuerzas hasta la escala de la cuerda ([hep-th/9510094](https://arxiv.org/abs/hep-th/9510094)).
**Elegido y calculado:** elegidos, la paridad, los 22 a 24 campos encendidos, sus tamaños y qué parte de la fuerza oculta se conserva. Calculados, qué términos existen, cuántos valores pide cada masa y el fallo de las fuerzas. *No* calculados, los coeficientes.

# build-sisters: ¿hay una hermana de M64 que no falle?

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17313 a R17316 y R17347 a R17356, solo propuestas. Un autor, un programa, sin lector, nivel árbol, con supersimetría en la escala de la cuerda. Programa: [build_sisters.py](../scripts/build_sisters.py). Salida: [build_sisters.txt](../data/build_sisters.txt). Puntos: [build_sisters_points.json](../data/build_sisters_points.json). Viene de [build-17](build-17.md).

## 1. La tabla

Son 25 contenidos, de 0 a 24. M64 es el 17. Los que comparten fila dan el mismo resultado.

- **(a)** un top a primer orden por cada Higgs.
- **(b)** una fuerza oculta entera cuya materia no arrastra nuestras cargas sin pareja.
- **(c)** una pareja Q sin masa a primer orden.
- **(d)** una paridad que quita u d d, Q d L y L L e, con D = 0.
- **(e)** el Higgs del bottom que vive en el plano del top puede pesar a primer orden sin tocar al del top. Si no puede, el bottom tiende a salir tan fuerte como el top.
- **(f)** *añadido:* dos fuerzas ocultas a la vez, con la mayor cargada de tanta materia por tamaño como la menor.

| Contenidos | (a) | (b) | (c) | (d) | (e) | (f) | Primer fallo |
|---|---|---|---|---|---|---|---|
| 0 a 5 | sí | **no**: d, L o e sueltos | no | no mirado | sí | no | oculta |
| 6, 7, 8 | sí, en parte | **no** | *dos* sin término | no mirado | sí | no | oculta |
| 9 a 14 | **no**: dos tops iguales | sí, una SU(3) | dos sin término | no mirado | **no** | no | top |
| 15, 16 | dos por Higgs, uno por copia | sí, una de dos SU(3) | sí, eligiendo la fusión | sí | sí | no: juntas no se hacen fuertes | **vacío**: imposible |
| 17 (M64), 18 a 22 | sí | **no** | no | sí en 17 | sí | no | oculta |
| **23** | **sí** | **sí**, dentro de SU(6) | **sí** | **sí** | por cargas sí; *con la paridad, a cuatro valores* | **no** | dilatón |
| 24 | sí | sí, dentro de SU(6) | sí, eligiendo la fusión | sí | **no** | no | **vacío**: imposible |

**«Vacío imposible»** es un intento por clase de paridad: 18 clases en 15, 18 en 16 y 27 en 24. El programa declara que no hay solución con D = 0, F = 0 *término a término* hasta tres campos y nuestras fuerzas más la oculta. En 15 y 16 se probó una de sus dos SU(3), y en 24 la SU(4). Un vacío en el que dos términos se cancelen queda fuera de esa cuenta.

**(f) por grupos guardados: no en las 25.** En 15 y 16 las dos SU(3) enteras comparten materia sin pareja, índice 9 cada una, y no se hacen fuertes. En 23, partir SU(6) en SU(3) × SU(3) o en SU(4) × SU(2) deja índice 18 y 12: tampoco.

## 2. ¿Estaba obligado el fallo de M64? No

**Paso 1. Qué hace el candado.** Obliga a que el campo que funde las dos copias lleve las cargas de las dos. No dice nada de las cargas ocultas.

**Paso 2. Dónde viven esos campos.** La cuerda tiene cinco clases de estados: los del plano y cuatro giradas, t, w, wt y wtt. Los que funden las copias están siempre en las tres últimas.

**Paso 3. Dónde cae la carga oculta.** Depende del segundo desplazamiento, que es una elección.

- En M64 cae también en w, wt y wtt. Allí los estados llevan a la vez nuestras cargas y las ocultas. Por eso se quedan atados.
- En el contenido 23, la SU(6) oculta aparece *solo* en el plano y en t, y siempre en estados neutros para nosotros. En w, wt y wtt no hay ninguno.

**Conclusión.** Un contraejemplo basta: el fallo es *un accidente del desplazamiento oculto*. El contenido 24 da el mismo resultado.

**Un aviso.** La SU(6) entera no sirve: su materia neutra tampoco tiene pareja (índice 18, el tope). Hay que romperla a SU(4) o SU(3). Eso es gratis: los campos que lo hacen son neutros.

## 3. El top por regla tiene un precio

**Paso 1.** El contenido 23 tiene tres tops posibles, uno por plano.

**Paso 2.** La fuerza débil se puede fundir en un sitio o en dos.

- **En uno solo:** ningún top sobrevive. El campo que funde también da masa a su quark o a su Higgs, o ya no hay D = 0.
- **En dos sitios:** sobrevive *exactamente uno*, el del plano U0. Hay que dejar apagados dos valores.

Esto vale en las 24 clases de paridad distintas que admiten D = 0, salvo renombrar planos. Hay una versión igual con los Higgs de la clase t.

*Corrige un paso mío a medias:* mi primer punto, con una sola fusión, juntaba las fuerzas mejor (fallo 0,2), pero perdía el top.

## 4. Los tres puntos

| | A: oculta SU(4) | B: oculta SU(3) | C: SU(3), bottom retrasable |
|---|---:|---:|---:|
| Campos encendidos | 22 | 24 | 23 |
| Tamaños libres | 6 | 7 | 6 |
| D = 0 | sí | sí | sí |
| Términos F de 3 a 7 campos | ninguno | ninguno | ninguno |
| Materia oculta sin pareja (índice) | 4 | **0** | **0** |
| Valores hasta la primera masa del Higgs del top | 10 | **16** | 4 |

**Lo que hay de más.** Cada masa pide un número de valores. En el punto A:

| Partícula | Valores |
|---|---|
| Q | 1, 1 y **7** |
| u | 1, 1 y **16** |
| octetos de color | **16, 16** (un tercero lo comen los bosones pesados) |
| tripletes débiles | **16 y 43** (un tercero, comido) |
| e | 1, 1, y varios con 7 (cuatro parejas comidas) |

No queda ninguna partícula con nuestras cargas sin término de masa.

**El Higgs.** Sigue sin protección. En B su primera masa llega con 16 valores, unos 3 × 10¹⁵ GeV con los tamaños usados. *Sigue siendo muy pesado: hay que cancelarlo a mano.* El Higgs del bottom, igual.

## 5. Las tres fuerzas

**Paso 1. Lo que faltaba.** En la cuenta r_Y − (2/3) r_3 − r_2, las medidas piden −7,6. Solo ayudan las partículas de peso negativo: Q (−4), octeto (−2) y triplete (−2). M64 no tenía ninguna ligera. El contenido 23 tiene las tres clases.

**Paso 2. Un solo dial.** Aquí no hay U(1) anómalo, así que nada fija el tamaño común de los valores. Lo muevo, y con él la intensidad común. Son dos números para tres fuerzas.

| Punto | Fallo de cada fuerza en 1/α | Entre extremos | Mayor valor / M_P | 1/α en la cuerda |
|---|---:|---:|---:|---:|
| A | ± 0,5 | 1,0 | 0,32 | 21 |
| B | ± 0,8 | 1,6 | 0,38 | 21 |
| C | ± 1,2 | 2,4 | 0,30 | 22 |
| *M64, misma medida* | | *6 a 7* | | |
| *M56, mejor hallado* | | *2,5 a 3,6* | | |

**Paso 3. Qué lo consigue.** En A, subiendo los octetos y los tripletes a la escala de la cuerda, la fuerza débil y el color pasan a fallar en 4,5 y 3,7.

**Paso 4. Una línea por fuerza en A**, con superpartículas en 10⁷ GeV:

- hipercarga: le falta 0,3;
- débil: le sobra 0,5;
- color: le falta 0,5.

**¿Se juntan? Casi, no del todo.** El margen admitido en `build-17` era 0,5 *entre extremos*. A queda en 1,0. Con otros tamaños relativos permitidos por D = 0, ocho casos, A va de 0,6 a 3,1. Cambiar los coeficientes desconocidos mueve el fallo de 0,8 a 1,5.

**No es una predicción.** Hay seis o siete tamaños relativos elegidos. Lo que se deduce es que las partículas ligeras son *las adecuadas*.

**Aviso serio.** El mayor valor ronda 0,3 y uso 3,5 por valor. El producto es cerca de 1. En ese borde, un valor de más casi no hace la masa más pequeña, y contar valores pierde fiabilidad.

## 6. El bottom

`build-topbottom` (R17377 a R17386, un autor, sin lector) pide que el bottom nazca de 50 a 100 veces más débil que el top.

**Paso 1.** En cada plano, los dos Higgs son gemelos. Los dos valores que hay que apagar para dejar ligero al del top son también los que darían masa al del bottom.

**Paso 2.** En el contenido 23, con el top conservado, *ninguna* paridad permite otra masa de primer orden para ese segundo Higgs: cero términos en las 1 248 paridades que lo conservan.

**Paso 3.** Con cuatro valores sí se puede, con la oculta SU(3). El punto C se construyó para eso. Con SU(4) no hay ningún término hasta cuatro.

**Paso 4. ¿Basta?** El Higgs ligero del bottom es una mezcla. Cuento qué parte viene del plano del top; hace falta un 2 % o menos.

- **Con los tamaños guardados: no.** Es el 97 % o más, y el bottom sale tan fuerte como el top.
- **Con otros tamaños relativos de C:** en dos de diez sale el 0,6 y el 0,7 %. Ahí el bottom nace con tres o seis valores.
- En A y B no baja del 17 %.

**Decisión sobre la columna (e).** El bottom de primer orden no está obligado en el 23, pero evitarlo es una elección de tamaños. No he comprobado los tres requisitos a la vez: bottom, fuerzas y escala oculta.

## 7. La fuerza oculta

- **A, SU(4).** La paridad deja sin pareja dos parejas de 4 y dos 6. Son neutros para nosotros. El índice se queda en 4, justo el número de la fuerza: se hace fuerte, pero no da la energía sencilla que mueve el dilatón. *Argumento físico; no está resuelto.*
- **B y C, SU(3).** Toda la materia pesa. Es una fuerza limpia, lo que M64 no podía tener.

**La escala.** Tomo gravitino ≈ Λ³ / M_P², con Λ la energía a la que se hace fuerte. *Orden de magnitud.*

| | Λ (GeV) | Gravitino (GeV) |
|---|---:|---:|
| B | 2 × 10¹³ | 600 |
| C | 2 × 10¹² | 3 |
| Tope, con toda su materia pesada de golpe | 3 a 4 × 10¹⁴ | 4 × 10⁶ a 10⁷ |

La regla del top pide superpartículas por encima de 10⁶ GeV. Los puntos guardados se quedan cortos; el tope lo permite por poco.

**Y una sola fuerza no basta.** `build-race` (R17417 a R17425, un autor, sin lector) concluye que hacen falta dos para sujetar el dilatón. El contenido 23 solo tiene una. **Este es el primer fallo por cargas, y no depende del punto.**

## 8. El protón

| Término, en el punto C | Menor número de valores |
|---|---:|
| u d d | *ninguno, a cualquier orden* |
| Q Q Q L | 8 |
| u u d e | 8 (700 de 896 combinaciones) |
| Q Q D y Q L D̄, por una pareja d par | 0 |

La vía rápida está cerrada. La lenta queda abierta, como en M64. Las parejas d pares más ligeras de los tres puntos pesan entre 2 × 10¹⁴ y 2 × 10¹⁵ GeV. Con la cuenta pesimista de `build-17`, el protón pide superpartículas por encima de unos 3 × 10⁸ GeV en C y hasta 10⁹ GeV en los otros. *Eso supera el tope del apartado 7, así que harían falta mezclas pequeñas.* Es con todas las mezclas iguales a 1.

## 9. Veredicto

- **La clase no se cierra.** El fallo de M64 era un accidente.
- **Contenido 23: candidata abierta.** No conozco otra en el repositorio con todo esto a la vez: el top por regla, cargas enteras, un vacío limpio, una oculta sin materia nuestra atada y las partículas ligeras adecuadas para las fuerzas.
- **No pasa a cuerda de trabajo.** Primer fallo: *una sola* fuerza oculta, y se hace fuerte demasiado abajo. Segundo: el bottom, que con los tamaños guardados sale igual que el top. Los Higgs siguen sin protección, como en las demás.
- **M56 sigue como estaba.** Tiene su propia lista de fallos; no la he rehecho.

El punto 4 del encargo, buscar otra clase, no hace falta: hay una que pasa los cuatro filtros pedidos.

*Nombre:* propongo al coordinador la siguiente etiqueta M libre para el contenido 23.

## 10. Límites y avisos

- Un autor y un programa. La regla dice *si* un término puede existir, no su tamaño. Uso solo el más corto de cada casilla.
- F = 0 quiere decir que no hay términos de tres a siete campos. Con valores de 0,3 M_P, los siguientes no son pequeños.
- Los fallos de las fuerzas son a un lazo, sin la corrección propia de la cuerda (0,2 a 0,3 en M56).
- **Corrección de método a `build-17`.** Allí conté mal el efecto de los bosones pesados: faltaba parte del de las parejas e y no estaban los octetos y tripletes comidos. En la combinación del paso 1 las dos omisiones se cancelan si esos bosones pesan parecido, así que el veredicto sobre M64 no cambia. No he repetido su tabla.
- **Carpeta borrada.** A las 09:36 UTC otro agente borró por error la carpeta de trabajo compartida. El programa y los puntos A y B ya estaban aquí. Todo lo que cito de los apartados 1 a 8 se ha vuelto a calcular después o sale del programa final. No se ha rehecho un barrido previo de 24 con SU(3) oculta, que quedó a medias; no lo uso. Tampoco el del primer punto, el de fallo 0,2, que solo cito como descartado.
- La paridad (d) no se ha mirado en 0 a 14 ni en 18 a 22: ya fallan antes.
- No he entrado en las masas de los leptones.
- *Nuevo* es nuevo en este repositorio. Solo he comprobado la referencia citada.

**Ejecutado:** `table`, `bottom`, `why`, `scan`, `parity`, `top`, `down`, `search`, `point`, `plane`, `forces`, `hidden`, `yukawa`, `proton`, y `rule` de `build_17.py`, que sigue dando 942 de 954. `ruff` limpio. Ni pytest ni Lean.

## 11. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R17313 | Of the 25 contents with two copies of our forces, only 15, 16, 23 and 24 have at most one top per Higgs and copy together with a hidden force free of matter that carries our charges without partner; 0-8 and 17-22 fail on the hidden force and 9-14 on two equal tops | symbolic counting on computed spectra |
| R17314 | The hidden-force failure of M64 is not forced by the lock: in contents 23 and 24 the hidden SU(6) weights appear only in the untwisted and t classes, in states neutral to ours, never in the classes that join the copies | symbolic counting |
| R17315 | One try per parity class finds no vacuum with D = 0 and F = 0 term by term through three fields in contents 15 and 16 (one hidden SU(3) whole, 18 classes each) and 24 (hidden SU(4), 27 classes) | numerical, solver status; no cancelling F terms |
| R17316 | Content 23 has parities with three odd of each family field and D = 0 leaving only our forces and a hidden SU(4) (1152) or SU(3) (1344); with SU(4) hidden matter of index 4 stays without partner, with SU(3) 576 parities leave none | numerical |
| R17347 | In content 23 a first-order top survives D = 0 and the joins only when the weak force is joined in two classes, and then exactly one of three | numerical, all parity classes |
| R17348 | Content 23 has points with 22 to 24 fields on, D = 0, only SU(3) x SU(2) x U(1) and a hidden SU(4) or SU(3), no F term of three to seven fields, the first-order top kept and a mass term for every extra charged pair | numerical, selection rules |
| R17349 | At those points one Q pair, two colour octets and two weak triplets get mass only with many values (7 to 43) | numerical counts |
| R17350 | With one overall size the three forces of content 23 miss by 0.5, 0.8 and 1.2 in 1/alpha each way at the three points, against 6 to 7 between extremes in M64; octets, triplets and the light Q make the difference | numerical, one loop, unknown coefficients, no string threshold |
| R17351 | With the top kept in content 23 no parity allows a first-order mass for the down Higgs of the same plane; it needs four values with hidden SU(3) and more with SU(4) | numerical |
| R17352 | At the stored sizes the bottom of content 23 is as strong as the top; in two of ten other relative sizes of the third point the first-order part drops below one per cent | numerical counts, heuristic sizes |
| R17353 | The hidden SU(3) of content 23 becomes strong near 2e12 to 2e13 GeV at the stored points, a gravitino of 3 to 600 GeV; the ceiling with all its matter at the string scale is about 1e7 GeV | heuristic, order of magnitude |
| R17354 | None of the 25 contents has two hidden forces that can both become strong without tied matter, among the stored groups and the splittings SU(3) x SU(3) and SU(4) x SU(2) of SU(6) in content 23 | symbolic counting |
| R17355 | In content 23 the dimension-four proton terms vanish by parity, the direct dimension-five ones need eight values, and exchange of an even d pair is open at first order | numerical, selection rules |
| R17356 | Content 23 is an open candidate, not the working string: it passes the four filters M64 failed, and fails first on the single hidden force | judgement |

**Mapa:** contenido 23, «candado con dos copias, oculta limpia», *candidata abierta*; primer fallo, una sola fuerza oculta. M64 y 18 a 22, 0 a 8, *apartadas* por la fuerza oculta. 9 a 14, *apartadas* por dos tops iguales. 15, 16 y 24, *sin vacío hallado*. La regla del top, *viva*.

## 12. Siguiente paso

Uno: **dar al contenido 23 su segunda fuerza oculta.** El desplazamiento oculto es la única pieza libre que no toca el candado ni el top. La pregunta es si hay otra elección que deje nuestras cargas igual y parta la parte oculta en dos fuerzas limpias. Es contar cargas en una lista corta. Decide si esta familia puede sujetar el dilatón o si solo aporta el top y las fuerzas.
