**Decisión en 4D que cambia: M51 no sale de la reserva y no pasa a rival de M56. Su punto P no está cerrado: los dos términos que podían sujetarlo valen cero exacto, y desde P se puede crecer hacia D = 6. Además P tiene un fallo peor, que no estaba visto: le queda una fuerza de más, B − L, sobre la materia corriente.**

**Lo primero que falla es una frase nuestra: «en P solo quedan nuestras 12 fuerzas». Quedan 13. El programa daba por rota una fuerza cuya rotura medía 1·10⁻⁷, que es error de redondeo y no un valor.**

# core-point51: ¿es P el primer punto nuestro que se queda en cuatro dimensiones?

> **Nota del 30 de diciembre de 2026, integración 76.** Registrado como R12560 a R12571; un autor. Repetido al integrar: misma salida, salvo que la búsqueda de puntos se guardó con otras semillas; en las comunes salen las mismas cuentas de fuerzas. R11144 y R12483 quedan sustituidos por R12562. Donde dice que «dos grandes, seis no» sigue impuesto, léase con R12680: el dos sale de la mano del quark; lo que no tiene causa conocida es qué sujeta el interior.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12560 a R12571, solo propuestas. Rama `opus-5.5-high/core-point51`. Un autor, sin revisar, nivel árbol y supersimetría exacta. Programa: [core_point51.py](../scripts/core_point51.py). Salida: [core_point51.txt](../data/core_point51.txt). Sigue a `core-hold` y usa el punto P de `core-m51`.

## 1. Una página para el propietario

**La pregunta.** Todas nuestras cuerdas tienen alguna salida: unos campos que, encendidos juntos, agrandan alguna de las seis direcciones pequeñas. Quedaba una esperanza, el punto P de M51. Allí solo estaba encendido un trío de campos, y un trío solo no abre nada.

**Paso 1. Por qué un trío solo no abre.** Las longitudes de la izquierda y de la derecha tienen que ser iguales:

        a² − a·b + b² = 2 · (c² − c·d + d²)

En un número de la forma a² − a·b + b², el factor 2 aparece siempre un número par de veces. *Ejemplo:* 4 = 2 · 2 vale (a = 2, b = 0), pero 2 no sale nunca. A la derecha hay un 2 de más. Los dos lados no pueden coincidir. **Un trío: cerrado.**

**Paso 2. Con dos tríos, sí.** 1 + 1 = 2 · 1. Para salir de P hay que encender el segundo trío. Le falta un campo: el 229, o bien el 235.

**Paso 3. ¿Algo impide encenderlos?** Había dos clases de términos que podían darles masa. Un campo con masa no se enciende gratis. Los he calculado: **valen cero exacto.** Cada uno es la suma de dos piezas iguales con signo contrario:

        (+0,059 + 0,033 i) + (−0,059 − 0,033 i) = 0

**Paso 4. ¿Se sale de verdad?** Sí. He hecho crecer el segundo trío en pasos, y a cada paso he resuelto otra vez todas las ecuaciones. Siempre hay solución, y ningún otro valor se apaga ni tiene que apartarse. **P está abierto a D = 6.**

**Paso 5. Lo que apareció al mirar.** En P queda una fuerza que no vemos en la naturaleza. Es B − L: número de quarks entre tres, menos número de leptones, mezclada con la hipercarga. La sienten todos los quarks y leptones. Una fuerza así, de largo alcance y tan intensa como las demás, está excluida.

**Por qué queda, a mano.** Llamo c a la carga de esa fuerza en los campos neutros.

1. Con c = −1 solo hay cuatro campos sueltos: 89, 200, 216 y 355. Los cuatro están apagados en P.
2. Lo demás que lleva c son cinco parejas de medio paso. Cuatro llevan +1/2 y una lleva −1/2.
3. El equilibrio pide que las cargas + y − se compensen. Con los cuatro campos apagados no hay con qué compensar, salvo que las parejas apunten todas en la misma dirección.
4. Si apuntan todas igual, una combinación de fuerzas no las nota. Esa es la que sobrevive.

**¿Tiene arreglo dentro de M51?** Sí, pero con un precio. De los cuatro campos, F = 0 solo deja encender el 89, y con el 185 apagado. Hay solución con 12 fuerzas. Pero exige encender el 229 o el 52, que quitan al quark up pesado su masa a primer orden. *Con los dos apagados no aparece solución.* **En M51, por ahora: o up pesado, o sin B − L.**

**Qué añade a la ley 26 → 10 → 4.** Al recuento, nada: 2 + 24 ÷ [(1 + 2) × (1 + 3)] = 4 sigue igual. Cierra la última esperanza que teníamos de que un punto conocido sujetara solo las seis direcciones pequeñas. «Dos grandes, seis no» sigue **impuesto** en las cuatro cuerdas.

| Enunciado | Tipo | Confianza |
|---|---|---|
| M51, su elemento h, qué fuerzas son las nuestras, los 18 valores a cero de P | **IMPUESTO** | – |
| Solo cuatro dimensiones grandes; ninguna fuerza B − L de largo alcance | **OBSERVADO** | – |
| Un trío solo no abre; dos sí | **DEDUCIDO** | *a mano, exacto* |
| Los seis términos que podían sujetar P son cero | **DEDUCIDO** | *cancelación exacta en todos los órdenes probados y en cuatro marcos* |
| Desde P crece cualquiera de los dos tríos | **DEDUCIDO** | *numérico; F exacto hasta cuatro campos y ceros exactos hasta seis* |
| Que el final sea D = 6 | **PROBABLE** | *argumento físico* |
| En P queda B − L | **DEDUCIDO** | *a mano, y numérico* |
| Quitar B − L cuesta el up pesado a primer orden | **DEDUCIDO** | *numérico: «no hay solución» es un mínimo claro, no una demostración* |
| Dos grandes y seis no | **IMPUESTO** | – |

## 2. Los términos (R12560, R12561)

*Exacto.* Son seis, no dos: los del encargo y sus copias.

| Término | Apagados en P | Clase derecha de los tres girados | Corrientes por plano | Coeficiente |
|---|---|---|---|---|
| 1 · 25 · 44 · 229 · 231 · 232 | 44, 229 | una sola | 1, 1, 1 | **0** |
| 1 · 32 · 37 · 229 · 231 · 232 | 37, 229 | una sola | 1, 1, 1 | **0** |
| 5 · 27 · 40 · 231 · 235 · 237 | 40, 235 | una sola | 1, 1, 1 | **0** |
| 5 · 28 · 39 · 231 · 235 · 237 | 39, 235 | una sola | 1, 1, 1 | **0** |
| 13 · 28 · 42 · 231 · 235 · 237 | 42, 235 | una sola | 1, 1, 1 | **0** |
| 13 · 30 · 40 · 231 · 235 · 237 | 40, 235 | una sola | 1, 1, 1 | **0** |

- **La regla lo decía ya.** *Una sola clase y número impar de corrientes del plano sencillo: cero* (R12080). Los tres campos girados son de la misma clase y la corriente del plano sencillo es una. La regla de las dos copias, en cambio, los permite.
- **La cuenta lo confirma.** En cada orden de los campos hay dos piezas con la misma integral y pesos opuestos. Como la integral es la misma, el cero no depende de calcularla. Doce órdenes por término (tres guardados en la salida), y otros tres marcos con todas las copias (dos términos de los seis): siempre cero.
- **Control.** El mismo programa da un número distinto de cero a 27 · 40 · 54 · 89 · 235 · 237: 10,02 ± 0,23 en un orden y 10,02 ± 0,76 en otro.
- **De los 183 productos de seis campos permitidos solo seis no son cero.** Los seis llevan 89 · 235 · 237. En P tienen tres o más campos apagados y no hacen nada.

**Términos más largos.** Miro los que tocan a 229 o 235 con otro campo apagado como mucho:

| Campos en el término | con 229 | con 235 |
|---|---:|---:|
| 7 | 0 | 0 |
| 8 | 0 | 1 permitido, no se ve que sea cero |

El de ocho es 28 · 51 · 54 · 216 · 235 · 237 · 259 · 263. Está en la ecuación del 216, que también contiene 1 · 100 · 231. *A mano:* el 100 puede moverse un poco y absorberlo, como el 110 en M56. *No lo he resuelto.* La ruta del 229 no lo necesita: está libre hasta ocho campos.

## 3. Crecer desde P (R12562)

*Numérico.* D = 0 de todo el grupo oculto y F = 0, resueltos en cada fila con error menor que 4·10⁻¹⁴. X es la unidad de `core-stop`: X = |v|² ÷ 12 en los datos de M51.

| Crece | X₂₂₉ | X₂₃₇ | X₂₆₃ | X₂₃₁ |
|---:|---:|---:|---:|---:|
| 0 (P) | 0 | 0,9 | 0,00 | 4,2 |
| 1 | 0,08 | 1,0 | 0,08 | 4,2 |
| 16 | 1,3 | 2,2 | 1,3 | 4,1 |
| 64 | 5,3 | 6,2 | 5,3 | 4,2 |
| 128 | 10,7 | 11,6 | 10,7 | 4,2 |

- La primera columna es lo que se suma a |v|² en los tres campos. La otra ruta, 232 + 235 + 259, se comporta igual.
- Ningún valor se apaga. Siguen pesando los mismos ocho neutros.
- **Hasta dónde vale:** hasta X cerca de 12. Desde ahí un término largo pesa tanto como uno corto.
- Los términos de seis campos que no son cero entran con un tamaño puesto a mano, 10⁻³. No actúan, porque el 89 está apagado.
- **Corrige el camino de `core-hold`:** allí se apagaba el 232 para encender el 229. No hace falta.

## 4. La fuerza que queda en P (R12563 a R12566)

**Cómo apareció.** Al seguir el crecimiento, el programa contaba a veces 12 fuerzas y a veces 13. La lista de tamaños en P es:

        0,15 · 0,14 · 1·10⁻⁷ · 4·10⁻¹⁴ · 7·10⁻¹⁶

El salto está entre 0,14 y 10⁻⁷. El límite viejo era 10⁻⁷ justo, y contaba el tercero como fuerza rota. D = 0 está resuelto a 10⁻¹⁴, y la raíz de 10⁻¹⁴ es 10⁻⁷: es el resto del cálculo.

**Qué fuerza es.** Sumándole hipercarga, con cargas enteras (X = 4Y − 5(B − L)):

| | Q | u | e | d | L | N |
|---|---:|---:|---:|---:|---:|---:|
| Carga de las familias | −1 | −1 | −1 | 3 | 3 | −5 |
| Campos menos espejos | 8 − 5 = 3 | 8 − 5 = 3 | 8 − 5 = 3 | 8 − 5 = 3 | 8 − 5 = 3 | 8 − 5 = 3 |

El resto (cinco d, siete dobletes y tres e, con sus espejos) lleva ±2 y ±4 y no deja cuenta neta. No tiene parte anómala: su suma sobre todos los campos es 0. Por eso ningún mecanismo de cuerda la hace pesada.

**El argumento, exacto en las cargas.** Hay una carga c que vale 0 en 69 de los 87 neutros, y además:

| Neutros | c |
|---|---:|
| Parejas (27, 30), (39, 42), (51, 54), (127, 128) de un SU(2) oculto | +1/2 |
| Pareja (5, 13) | −1/2 |
| 100, 112, 324, 344 | +1 |
| **89, 200, 216, 355** | **−1** |

D = 0 pide poder formar un producto neutro con todo lo encendido. Dos parejas +1/2 no paralelas forman c = +1. Para compensarlo hace falta c = −1. Con una sola pareja −1/2 no se forma: una pareja consigo misma da cero. Quedan los cuatro campos sueltos. Si están apagados, todas las parejas son paralelas y B − L sobrevive.

**Las tres maneras de encender uno de los cuatro.** Con F hasta cuatro campos: 1 · 216 · 231 = 0, 1 · 200 · 231 = 0, 1 · 355 = 0 y 89 · 185 = 0.

| Manera | ¿Hay D = F = 0? | Fuerzas |
|---|---|---|
| 1 y 231 encendidos: solo puede el 89, con 185 = 0 | **sí**, 4·10⁻³² | **12** |
| la misma, con 229 = 52 = 0 (up pesado a primer orden) | no, 3·10⁻⁵, cuatro comienzos | – |
| 231 = 0 | no, 10⁻², dos comienzos | – |
| 1 = 0 | no, 10⁻⁵, dos comienzos | – |

**Alcance.**

- También quedan 13 en los puntos con «cuatro campos» de `core-m51` y en los dos puntos nuevos de `core-hold`.
- El punto con F de tres campos (`core-level2`) sí deja 12. R10986 y R11140 no cambian.
- No he estudiado masas en el punto de 12 fuerzas. El encargo pedía no buscar otros puntos: solo lo uso para saber si el fallo es de P o de la cuerda.

## 5. M51 en P frente a M56 (R12567)

*Solo resultados guardados, salvo la columna de P en fuerzas y salida, que es de aquí. M56: `core-point56` corregido por `core-check70`, `core-neutral` y `core-stop`.*

| Prueba | M51 en P | M56, punto de 28 valores |
|---|---|---|
| D = 0 y F = 0 | sí; F sin términos hasta siete campos | sí, F hasta cuatro campos |
| Fuerzas sobre la materia corriente | **falla: queda B − L** | pasa: solo las nuestras |
| Parejas de más | quedan Q 1, u 1, d 4, e 1 como mínimo | 37 de 41 con masa; cuatro sin comprobar |
| Protón | nada lo prohíbe del todo | pasa, por paridad |
| Las tres fuerzas se juntan | un ejemplo con masas elegidas, no en P | **falla** con sus masas: error 4,3, se admite 0,5 |
| Familias | el Higgs ligero no toca al up antes de ocho valores | tres con masa; charm / top 0,55, hace falta 0,003 |
| Neutrinos | no estudiados; con B − L entera, N no puede pesar por su cuenta | ligeros, unas mil veces de más |
| ¿Se queda en cuatro dimensiones? | **no** | no |

**B − L y el protón.** En P, B − L prohíbe u d d y Q L d entre partículas de las familias: −1 + 3 + 3 = 5, no 0. Los términos que vio `core-m51` usan entonces los d de más, los de carga −2: −1 + 3 − 2 = 0. Q Q Q L sigue permitido: −3 + 3 = 0. *A mano; no he rehecho la tabla del protón.*

**Veredicto.** M51 sigue **en reserva**. P queda descartado como punto de nuestro universo.

## 6. La casa: M1 (R12568)

- **Arreglado** `origin6_other_models.m1`: la hipercarga es 6 · q · G · y. Sale 131, como en `core-hold`. Hacía falta otro cambio: el vector y está guardado con nueve cifras, y el corte de 10⁻⁹ dejaba 42. Ahora se redondea a sextos enteros.
- **Arreglada** la prueba en `origin6_test.py`: 131 neutros y cinco clases con dirección libre en vez de una. Pasa.
- **Qué depende de los 43.** `results.py impact` no puede responderlo: ninguna entrada los cita. He buscado en los textos y supuestos de las entradas que usan `origin-6` o el programa. Ninguna lleva el número. La única que hereda la conclusión es **R8489**, que presenta el sector 3 como *la* dirección neutra de M1. `impact R12484` da seis, todas posteriores y ya con 131: R12485 a R12489 y R12491.
- R8503 a R8505 hablan solo de la pareja (180, 181), que era neutra con las dos cuentas. No cambian.

## 7. Correcciones que propongo

| Entrada | Qué cambia |
|---|---|
| R11143 | «twelve generators left» es falso con 200, 216, 355 y 89 a cero: quedan 13. Lo demás del título sigue |
| R11144 | el «no» con seis campos usaba coeficientes al azar en términos que valen cero. **No se sostiene como está**; en P se puede encender 235 |
| R11145 | añadir: en P queda B − L |
| R11148 | «no queda carga discreta» sigue; añadir que queda una fuerza continua y que u d d y Q L d no unen tres campos de las familias |
| R11720 | la nota «M51 passes in stored data» vale solo con F de tres campos |
| R12482 | «only our twelve generators left» es falso: 13 |
| R12483 | contestada: P no está sujeto |
| R12484 | quitar el aviso de no usar `m1` para hipercargas |
| R8489 | añadir: en M1 hay cinco clases neutras con dirección libre, no solo la del sector 3 |

Dependen de R11143: R11144, R11145, R11146, R11147, R11148 y R11349. Las parejas y masas de R11146 y R11147 se calcularon en P y no usan el número de fuerzas.

**Para otros.** `Signed.broken` corta en 10⁻⁷, el tamaño del resto de un D = 0 resuelto a 10⁻¹⁴. **Hay que mirar el salto entre tamaños, no un corte fijo.** `Signed.broken` lo usan `core_level2_*`, `core_441_writings`, `core_m51_point` y `core_hold`; otros 30 programas tienen su propia función `broken`, que no he mirado.

**Propias.** Mi primera lista de términos largos olvidaba los que llevan 229 o 235 dos veces; está rehecha. También pedí encender 100, 112 o 324 para romper B − L; llevan el signo que no sirve.

## 8. Límites

- Un autor, y el cálculo de coeficientes usa el mismo motor que M30 y M56. No es una revisión independiente.
- P tiene dos tríos encendidos de clases distintas, el del 148 y el del 231. No he estudiado si juntos abren algo. Ya no hace falta para el veredicto.
- Que el final sea D = 6 con los demás valores encendidos es un argumento físico. No he construido esa cuerda.
- F desde nueve campos, sin mirar. La supersimetría rota, tampoco.
- La carga exacta de B − L no depende del punto; que M51 no pueda quitarla con el up pesado a primer orden sí es numérico.

**Ejecutado:** `hand`, `zeros`, `frame`, `long` 7 y 8, `walk` 229 y 235, y `points` con sus nueve casos, casi todos de menos de 40 segundos (`frame`, 68). La prueba `test_m1_and_su3_seven` de `origin6_test.py`: pasa. `ruff` en los tres archivos tocados. Ni pytest completo ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12560 | M51: the six allowed six-field terms that would give 229 or 235 a mass at P (1 25 44 229 231 232, 5 27 40 231 235 237 and their copies) have coefficient exactly zero: one right class and one current of the single plane | numerical, exact cancellation; rule R12080 |
| R12561 | Of the 183 allowed products of six neutral fields of M51 only six are not zero, all with 89 235 237; with at most one more field off, 229 has no term with seven or eight fields and 235 has one with eight | numerical, exact zeros |
| R12562 | From the point P of M51 the trio 229, 237, 263 or the trio 232, 235, 259 grows to X about 11 with D = 0 and F = 0 solved at every step and no other value lost: P is not held at D = 4 | numerical, uses R12481 |
| R12563 | At P thirteen generators are unbroken, not twelve: the extra one is 4Y - 5(B - L), with charges -1, -1, -1, 3, 3, -5 on Q, u, e, d, L, N and three net families; P is excluded as our world | numerical |
| R12564 | In M51 the only neutral fields that can break that force are 89, 200, 216 and 355: with them off, D = 0 makes the hidden doublets parallel and B - L survives | symbolic, by hand, on exact charges |
| R12565 | With F = 0 to four fields M51 has points with exactly our twelve generators, with 89 on and 185, 200, 216, 355 off | numerical |
| R12566 | With 229 = 52 = 0, which keeps the first-order heavy up of M51, no point with D = 0, F = 0 to four fields and B - L broken is found | numerical 'no', a few starts |
| R12567 | M51 stays in reserve: at P it fails the extra force, the light Higgs and the proton, and it is not held at D = 4 | verdict |
| R12568 | origin6_other_models.m1 and its test corrected: 131 neutral fields and five classes of M1 with a neutral free direction | numerical, exact |
| R12569 | A fixed cut of 1e-7 on generator masses counts as broken a force left whole by a D = 0 solved to 1e-14; the gap must be read | method |
| R12570 | One trio against a right plane of level 2 is bounded because 2 appears an even number of times in every norm a^2 - a b + b^2 | symbolic, by hand; known arithmetic |
| R12571 | No stored point of M1, M51, M56 or M60 is known to be held at D = 4; 'two large, six not' stays imposed | verdict, uses R12489 and R12562 |

R12572 a R12579 quedan libres.

**Mapa.** M51: **en reserva**, sin cambio de estado; razón nueva: en P queda una fuerza B − L, y P se abre a D = 6. M56: **candidata**, sin cambio. M1: **abierta**, sin cambio.

## 10. Siguiente paso

Una comprobación corta que afecta a más cuerdas: *¿qué resultados de «solo quedan nuestras fuerzas» usan `Signed.broken` u otro corte fijo cerca de 10⁻⁷?* Basta releer los puntos guardados y mirar el salto. Si alguno esconde una fuerza, cae como P. M51 no pide más trabajo mientras M56 siga en pie.

— opus-5.5-high (Opus 5.6)
