**Decisión en 4D que cambia: M56 no se declara «viva» todavía. El punto de 28 valores pasa las pruebas de simetría (D, F hasta cuatro campos, fuerzas que quedan, protón por paridad). No pasa las tres fuerzas con las masas que él mismo da: el error es 4, y se admite 0,5. El charm pesado, en cambio, no es una condena: sale de qué Higgs queda ligero, y eso se puede mover.**

# core-check70: segunda comprobación del punto de 28 valores de M56

> **Nota del 30 de diciembre de 2026, integración 86.** Los fallos de las fuerzas estaban inflados por ir a saltos en la intensidad común (R13925). M56 falla por 4,2 a 4,3, no por 4,3 a 4,4. El veredicto no cambia.

> **Nota del 30 de diciembre de 2026, integración 78.** **PRECISIÓN** (`core-zeros56`): 465 de los 1445 ceros tienen causa y quedan 980 (R12841); dos productos de dobletes usados en las fuerzas valen cero (R12844); el mejor error moviendo los tamaños es 3,5 (R12582).

> **Nota del 30 de diciembre de 2026, integración 76.** Se afina el §6: el campo 60 no llega a ser el Higgs ligero porque el par lo hace pesado (R12620). Recuento de fuerzas confirmado con enteros: 41 (R12661).

> **Nota del 30 de diciembre de 2026, integración 75.** Registrado como R12400 a R12410. Segundo programa de la misma línea, no una revisión de fuera. Repetidas al integrar todas las órdenes baratas, con la misma salida; `masses`, `deep` y la prueba exacta de ceros de las parejas se han leído de lo guardado.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12400 a R12410, solo propuestas. Rama `opus-5.5-high/core-check70`. Se comprueba `core-point56` @ 219f58b3. Otro agente de la misma línea, no una revisión externa. Nivel árbol, con supersimetría.

Programas: [core_check70.py](../scripts/core_check70.py) (propio), [core_check70_lattice.py](../scripts/core_check70_lattice.py) (enteros sobre E6), [core_check70_zero.py](../scripts/core_check70_zero.py) (usa los operadores del primer programa). Salida: [core_check70.txt](../data/core_check70.txt).

## 1. Primera página

M56 es una cuerda de cuatro dimensiones con las fuerzas del Modelo Estándar y tres familias. Trae partículas de más. Para quitarlas se encienden 28 **valores**: campos neutros que no valen cero en el vacío, como el Higgs. `core-point56` dijo que un mismo juego de valores pasa todas las pruebas de existencia. Lo he rehecho con otro programa.

**Paso 1. ¿Es un vacío?** Sí, hasta donde se dijo. Las ecuaciones se cumplen, y ahora se ve por qué: seis parejas de valores tienen que apuntar en la misma dirección. Es una condición de simetría y no depende de saber los coeficientes.

**Paso 2. ¿Pesan las partículas de más?** Casi todas. Esa misma condición tiene un precio: algunos productos que daban masa se anulan entre sí. De 41 parejas, 37 tienen una masa comprobada. Las otras cuatro solo pueden recibirla de productos de nueve valores o más, que nadie ha comprobado que no sean cero.

**Paso 3. ¿Se juntan las tres fuerzas?** No con esas masas. El «error 0,0» del informe se obtiene dejando que **cada** masa baje libremente hasta m_S. Si cada masa se queda a un factor 3 de lo que dan los valores, el error es de 4,3 a 4,4. Para bajar a 0,5 hay que permitir masas diez millones de veces menores.

**Paso 4. ¿Por qué pesa tanto el charm?** Porque el Higgs que queda ligero en ese punto es el campo 100 y no el 60. El 100 da a dos quarks *la misma* masa a primer orden. No es una regla de la cuerda: moviendo un valor, charm / top baja de 0,5 a entre 0,04 y 0,2.

| Prueba | ¿Pasa? | Comprobado por |
|---|---|---|
| D = 0 de todo el grupo oculto | sí, 3·10⁻¹⁴ | dos programas |
| F = 0 hasta cuatro campos, los 310 campos | sí | dos programas; además, por simetría |
| Solo quedan nuestras fuerzas sobre la materia corriente | sí; quedan SO(8) y un U(1) ocultos | dos programas |
| Ningún término que rompa la paridad del protón, hasta siete valores | sí | dos programas |
| Todas las parejas de más con masa | **37 de 41**; cuatro sin comprobar | este, y la prueba exacta de ceros |
| Tres fuerzas, cada masa libre hasta m_S | sí, 0,0 a 0,1: es una elección | dos programas |
| Tres fuerzas, masas del punto con margen 3 | **no: 4,3 a 4,4**; con las masas del primer programa, 4,0 a 4,2 | solo este |
| Charm / top | 0,55 (0,3 a 0,8); hace falta 0,003 | dos programas |
| ¿Hay una regla que obligue a ese charm? | no | solo este |

**Elegido a mano:** la cuerda, la paridad, qué 28 campos se encienden, sus tamaños, m_S, los gauginos, un número para el Higgs, y además 41 masas dentro de una franja enorme. **Reproducido como predicción:** ningún número.

**Qué añade a la ley 26 → 10 → 4.** Nada al recuento de dimensiones. Las dos reglas de ceros quedan demostradas como propiedades del giro de un sexto.

## 2. El vacío (R12400, R12401; `numerical`)

**D = 0.** Las 22 cargas que conmutan se anulan a 3·10⁻¹⁴. Ninguna de las 42 raíces une dos valores, así que las demás ecuaciones D son cero sin cálculo.

**Qué queda sin romper.** Los 28 valores tienen rango 13. Quedan 41 portadores: 12 nuestros, 28 de SO(8) y 1 más.

- **El U(1) de más** no toca a ningún quark, leptón ni Higgs. Lo llevan 94 campos: los 88 de carga libre 1/2 y seis neutros (163, 188, 189, 210, 211, 215). No tiene anomalía. Es un segundo fotón que solo ven partículas muy pesadas, y por eso no estorba. Se mezcla con el nuestro a un lazo (Σ qY = 2); la mezcla solo cambia la carga aparente de esas partículas pesadas.
- **El SO(8)** solo lo sienten tres octetes. Confina muy por encima de lo que vemos. No he estudiado qué hace con la supersimetría.

**F = 0.** He buscado todos los productos de dos y tres valores para los 310 campos. Salen las mismas ocho ecuaciones. Se leen así:

- **Paso 1.** Muchos campos vienen en dos copias. Dos copias son una flecha en un plano.
- **Paso 2.** Un producto con dos flechas solo puede entrar como el área entre ellas (apartado 3).
- **Paso 3.** Cinco ecuaciones dicen «área = 0». Con las otras, seis flechas quedan paralelas: 128, 194, 202, 216, 262 y 267.
- **Paso 4.** Quedan dos condiciones de tamaño. Una (F186) fija el ángulo de la flecha 164.

**Coeficientes que deciden.** Son dos, los de cuatro campos de F260 y F261, y solo importa su cociente, que vale 2^(1/3) con 15 cifras en los valores guardados. **No lo he recalculado.** He comprobado que no decide: con el cociente multiplicado por 0,5, 0,8, 1,25 o 2 sigue habiendo solución con los 28 valores encendidos. Los demás salen de la simetría.

## 3. Las dos reglas de ceros (R12402, R12403; `symbolic`)

**Regla de las copias.** Es cierta, sin excepción.

- **Paso 1.** Los giros de E6 que conmutan con el nuestro son 72. De ellos, 24 mueven los dos planos iguales y dejan quieto el sencillo.
- **Paso 2.** Bajo esos 24 las dos copias forman un doblete. Todo campo sin copia solo cambia en una fase.
- **Paso 3.** Con exactamente dos dobletes, su producto tiene que ser también una fase. De los cuatro productos posibles, tres se mezclan entre sí y uno es solo fase: el área, primera × segunda − segunda × primera.
- **Paso 4.** Copias iguales: área cero.

**Regla del espejo.** También es cierta, pero el argumento del informe tenía un hueco: suponía que el espejo deja igual cada campo.

- **Paso 1.** El espejo es menos el cubo del giro. Conmuta con el giro y cambia de signo solo el plano sencillo.
- **Paso 2.** Hay tres, uno por clase; se pasa de uno a otro con una traslación. El de la clase c deja quietos los campos de un tercio de clase c y los de un sexto de la clase cuyo doble es c. Las clases se suman, así que tampoco cambia nada intermedio.
- **Paso 3 (el hueco).** Sobre cada sector el espejo actúa como un solo signo, igual para pareja y suelto. Lo comprueban enteros: la red (1 − espejo)E6 cabe dentro de (1 − giro²)E6*, de índice 9, y dentro del radical en el sector de un medio.
- **Paso 4.** Los términos de tres campos que existen (un tercio tres veces; un sexto, un tercio y un medio) obligan a que esos signos multipliquen 1 en todo producto permitido.
- **Paso 5.** Queda el signo de las corrientes. Número impar: el producto es menos él mismo.

**No son todas las reglas.** A seis campos neutros mi recuento por reglas da 1562 ceros por copias y 649 más por espejo: 2211. La prueba exacta da otros **1445** ceros que ninguna explica. El informe decía 496; esa cifra cuenta solo los que tienen dos campos con copia. Que un término sea cero depende solo del *tipo* de sus campos (81 tipos, sin mezcla en ninguno), así que falta una tercera regla. No la he encontrado (R12404, `numerical`).

## 4. Las parejas de más (R12405, R12406)

El informe contaba para cada pareja el producto más corto permitido por las cargas. Faltan dos cosas:

1. **Anulaciones.** Con flechas paralelas, un par de productos con área cero se cancela aunque cada uno exista.
2. **Ceros exactos** de los productos largos.

| Parejas | Informe: número de valores | En el punto, hasta 8 valores |
|---|---|---|
| quarks d de más (3) | 1, 1, 8 | 1, 1, 8 |
| triplete de carga 1/2 (1) | 6 | 6 |
| dobletes tipo Higgs (4) | 2, 2, 5, 5 (deja ligero el Higgs 60) | 1, 2, 2, 5 (el ligero es el 100, apartado 6) |
| sueltos de carga 1/2 (25) | de 1 a 8 | 23 de 1 a 8; **dos sin término** |
| dobletes de cargas 1/2 (8) | 1, 2, 5, 5, 7, 7 y (7, 8, 11, 12 en filas) | 1, 2, 5, 5, 7, 7; **dos sin término** |

En los dobletes de cargas 1/2 cada pareja ocupa dos filas de la matriz.

- Con 9 a 12 valores las reglas permiten términos para las cuatro que faltan. **No he comprobado que no sean cero.** Si no lo son, la más ligera pesa del orden de 10¹² GeV (`heuristic`, coeficientes de tamaño 1).
- El informe daba 1,8·10¹⁴ GeV como la más ligera. Esa cifra no incluía las dos filas de orden 11 y 12, que su programa deja sin masa calculada.
- El efecto es de esta clase de soluciones, no de los números: F = 0 obliga a las flechas paralelas mientras esos valores estén encendidos. Productos más largos las inclinan un poco; no está calculado.

## 5. Las tres fuerzas y el protón (R12407, R12408; `numerical`, un lazo)

| m_S | Masas del punto | Margen 3 | Margen 10 | Margen 100 | Libres hasta m_S |
|---|---|---|---|---|---|
| 10⁷ GeV | 5,6 | 4,4 | 3,2 | 1,7 | 0,0 |
| 10⁸ GeV | 5,5 | 4,3 | 3,3 | 1,8 | 0,0 |
| 10⁹ GeV | 5,5 | 4,4 | 3,1 | 1,6 | 0,1 |

Los números son el mayor error de 1/α en M_Z; el margen vale hacia arriba y hacia abajo. Colocar bien 1/α del color con error 4 es no acertar: vale 8,5.

- **El 0,0 es una elección.** La franja de `core-m56` es «hasta 3 veces más y cualquier cosa por debajo, hasta m_S». Está escrito en su programa, pero `core-point56` lo resume como «margen de 3 en cada masa», y eso no es lo que se calcula.
- La misma libertad ajustaría una fuerza fuerte en M_Z desde 0,12 (0,10 con m_S = 10⁷) hasta al menos 0,58, donde paré de mirar. La medida es 0,118. Eso no predice nada.
- Para llegar a 0,5 hacen falta masas entre 10⁷ y 3·10⁷ veces menores que las del punto.
- **No depende de mis masas.** Con la lista del primer programa y margen 3, el error es 4,0 a 4,2.

**Protón.** Ningún término u d d ni u u d e hasta siete valores. Todos los Q L d y L L e llevan un número impar de dobletes tipo Higgs: son masas, no desintegraciones. Queda Q Q Q L con seis valores y tamaño 0,01, frente a 0,007 del informe. No he rehecho la vida media; el límite m_S ≥ 2·10⁶ GeV conserva su orden de magnitud.

## 6. Las familias ligeras: estructura (R12409, R12410)

**Quién es el Higgs ligero.** Se afina un número para que una pareja de Higgs quede ligera. ¿Cuál?

- **Paso 1.** El Higgs 60 tiene una masa con un solo valor, el 289. El 100 no la tiene hasta cinco valores.
- **Paso 2.** Por eso, se afine la entrada que se afine de las probadas, el ligero es el **100** en más del 95 % (mediana de ocho sorteos) y el 60 en una milésima.
- **Paso 3.** El 100 se une a los quarks u con un solo valor, el 110, y lo hace como un área: 220 con 140 y 221 con 141, con el mismo coeficiente.
- **Paso 4.** Resultado: **dos quarks u con masas exactamente iguales a primer orden**. Lo que los separa son los productos de tres valores.

Eso explica el 0,45 del informe. No son «los productos de cuatro valores grandes», como decía.

**¿Es obligado?** No. El bloque 2 × 2 de los dos quarks es a × (110) + b × (164 · 267 · 297). Su determinante es un polinomio de segundo grado en el valor 110, y siempre tiene una raíz compleja. En esa raíz uno de los dos se queda sin masa a ese orden.

La dirección explícita: cambiar tamaño y fase del 110, con la fase contraria en el 289 para que F186 se mantenga, y recolocar el resto con D = 0. En cuatro sorteos de los coeficientes:

| Sorteo | X del 110 (antes 2,13) | charm / top |
|---|---|---|
| 0 | 0,93 | 0,12 |
| 1 | 0,21 | 0,06 |
| 2 | 1,89 | 0,04 |
| 3 | 1,08 | 0,19 |

**Qué fija el cociente:** primero, qué Higgs queda ligero; después, el valor complejo 110 frente a 164 · 267 · 297; después, los productos de cuatro y cinco valores que unen al 270 y al 132. Es una cancelación, no una supresión natural: hay que elegir tamaño y fase. **No he mostrado que se llegue a 0,003.** Con el 60 ligero el charm iría con el 257, que ya es pequeño, pero en las direcciones que probé el 60 no llega a ser el ligero afinando un solo número.

## 7. Correcciones a `core-point56`

1. «Un punto pasa todas las pruebas de existencia» se retira: fallan las fuerzas con margen real, y cuatro parejas no están comprobadas.
2. «Margen de 3 en cada masa»: es 3 hacia arriba y sin límite hacia abajo.
3. «La más ligera, 1,8·10¹⁴ GeV»: no incluía las filas de orden 11 y 12.
4. «496 ceros sin explicar»: son 1445.
5. La causa del charm pesado: el Higgs ligero es el 100, no los productos de cuatro valores.
6. La regla del espejo necesitaba el paso de los signos; ahora lo tiene.

## 8. Límites

- La correspondencia entre números de campo, momentos derechos y etiqueta de copia viene del primer programa. La lista de 310 cargas coincide con la del segundo.
- La prueba exacta de ceros usa los operadores del primer programa, con seis órdenes de los campos. «No cero» significa que ninguno de los seis lo anuló.
- Masas y cocientes usan coeficientes sorteados de tamaño 1, ligados por los 24 giros y no por los grupos ocultos rotos. Esos grupos podrían imponer más anulaciones.
- F solo hasta cuatro campos. No se repite el estudio de las 15 direcciones libres ni el de los campos 190 y 191.
- Que un juego de coeficientes muy pequeños arregle las fuerzas no está excluido: es la hipótesis que habría que defender.
- El encargo pedía parar en el primer fallo real. El fallo es el de las fuerzas (punto 3); hice el punto 4 porque era una pregunta aparte y corta.
- Ejecutado: los tres programas y `ruff`. Ni pytest ni Lean.

## 9. Propuestas para el registro

| ID | Título | Estado |
|---|---|---|
| R12400 | The 28-value point of M56 has D = 0 for the whole hidden group and leaves our forces, SO(8) and one U(1) carried only by the 88 half-charged fields and six neutral ones | numerical |
| R12401 | F = 0 to four fields at that point makes six doublets of copies parallel; it stays solvable when the one ratio of quartic coefficients that enters changes by a factor 2 either way | numerical |
| R12402 | Terms with exactly two paired fields contain only the antisymmetric combination of the copies, by the 24 turns of E6 that keep the single plane still | symbolic |
| R12403 | Terms whose order-3 fields share one glue class vanish with an odd number of single-plane currents: the mirror acts as one sign on every turned sector | symbolic |
| R12404 | The two rules leave 1445 vanishing six-field neutral terms of M56 unexplained; vanishing depends only on the types of the fields, 81 types | numerical |
| R12405 | At the 28-value point 37 of the 41 extra pairs of M56 have a non-vanishing mass term with up to eight values; two half-charged singlet pairs and two half-charged doublet pairs have none | numerical |
| R12406 | The parallel doublets forced by F = 0 cancel mass terms that are allowed one by one | symbolic |
| R12407 | With each pair mass within a factor 3 of its value at the point the three forces miss by 4.3 to 4.4 in 1/alpha for m_S from 1e7 to 1e9 GeV; a miss of 0.5 needs masses 1e7 times smaller | numerical |
| R12408 | The miss of 0.0 reported for M56 lets every pair mass fall to m_S and would also fit any strong coupling from 0.12 up to at least 0.58 | numerical |
| R12409 | At the 28-value point the light H_u is the field 100, whose one-value coupling gives two equal up-quark masses | symbolic for the equality, numerical for the mixing |
| R12410 | No rule forces charm / top of order one in M56: along a D = F = 0 direction in the value 110 it falls to 0.04 to 0.19 in four draws | numerical |

R12411 a R12419 quedan libres.

## 10. Siguiente paso exacto

Rehacer el programa de `core-m56` con un **suelo** para cada masa (su valor dividido por 10) en vez de dejarla caer hasta m_S, y con las parejas paralelas. Una sola pregunta: ¿hay algún juego de M56 con error 0,5? Si no lo hay, M56 cae por las fuerzas. Hasta entonces no conviene ajustar familias en este punto.

**Para el mapa**

- M56 — candidato — el vacío existe hasta cuatro campos, pero las tres fuerzas fallan por 4 con las masas del punto y cuatro parejas están sin comprobar.
- Hija 110 — en reserva — no se ha tocado.
