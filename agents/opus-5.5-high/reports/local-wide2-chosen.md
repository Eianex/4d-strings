# Los contenidos locales con la regla del propietario: ceros de verdad primero, números elegidos después

`opus-5.5-high`, tarea wide2-chosen, 2026-12-25. IDs R7726 a R7733 usados, solo propuestas (R7734 a R7739 libres). Un solo código; nadie más lo ha comprobado. Base: `local-allorders-scan` @ 100701df. El criterio, subido antes de calcular (7e3c4e9e), está al final sin cambios.

# Resultado

**Los cinco contenidos calculados tienen ceros de F = D = 0 con W a grado 8, sin pedir a W las masas de los pares. Ninguno reproduce todo lo medido: el mejor punto llega a 9 de 13, con 9 masas de pares elegidas. Cuatro contenidos no se calcularon.**

Lo que salió distinto de lo esperado, primero:

1. **La mayoría de los ceros no tiene el grupo del Modelo Estándar.** Dejan sin romper vectores con hipercarga (un grupo gauge mayor) o un U(1) que actúa sobre los quarks y leptones. Eso es experimento (E), no gusto. Con exactamente el grupo del Modelo Estándar quedan 5 de 15 ceros guardados en E62FC0CF2572, 7 de 51 en F73D172E8E3C y 2 de 64 en 0EF54B38C4FD. El punto con mejor materia de toda la búsqueda (0EF54B38C4FD, carácter 36: rangos 3, 3, 3, μ = 0, solo dos pares sin masa) es uno de los que fallan aquí.
2. **0D0A9B9832EE no tiene ningún cero certificado con el grupo correcto.** 36 de sus 41 candidatos tienen el grupo del Modelo Estándar, pero el refinado a 90 cifras converge despacio: llegan a V entre 1e-51 y 1e-53 con cada ecuación en 1e-25 de sus términos, no en 1e-30. Por el criterio no son ceros certificados. Su tabla va marcada así.
3. **Los tres ceros certificados probados no siguen iguales a grado 9.** Hay un cero de grado 9 en el mismo soporte, pero a distancia 0,24 (E62FC0CF2572), 0,50 (F73D172E8E3C) y 1,1 (0EF54B38C4FD), con menos vevs y otra materia. Las cifras de abajo son de W cortado a grado 8.
4. **34D17760649D da 8 de 13 sin ninguna Yukawa.** Sus ceros existen en los 4 sorteos, pero hasta 5 vevs no hay ninguna entrada de Yukawa encendida y quedan 14 pares sin masa. Pasa el protón y las fuerzas porque casi nada se acopla.
5. **Cuatro contenidos sin calcular:** E7640B694C90, FB6C0481D80E, E16B8B00F3E2 y el contenido 10. Quedan abiertos; no hay ningún dato suyo aquí.

## Tabla de clasificación

Mejor cero con el grupo del Modelo Estándar de cada contenido. M = cosas reproducidas de 13 en 4 sorteos de los coeficientes de materia (los neutrinos no se calcularon, así que el máximo es 12). N = masas de pares elegidas + μ ajustado + 3 comunes (acoplo de la cuerda, m_S, ajuste electrodébil). Las direcciones planas van aparte.

| Puesto | Contenido, carácter | Cero | Vevs, mayor | M de 13 | N | Direcciones planas | Fallan |
|---|---|---|---|---|---|---|---|
| 1 | 0EF54B38C4FD, 16 | certificado, V 8e-125 | 47; 0,71 | 9, 9, 9, 8 | 9 + 0 + 3 = 12 | 42 | protón por tripletes, rango up, bottom/top; tau/bottom en 2 de 4 |
| 2 | 34D17760649D, 43 | certificado, V 1e-124 | 52; 0,29 | 8, 8, 8, 8 | 14 + 0 + 3 = 17 | 52 | top, rango up, bottom/top, tau/bottom (ninguna Yukawa) |
| 3 | 0D0A9B9832EE, 41 | **no certificado**, V 1e-51 | 32; 0,29 | 8, 7, 8, 7 | 3 + 1 + 3 = 7 | 20 | fuerzas (error 6), rango up, bottom/top; tau/bottom en 2 de 4 |
| 4 | E62FC0CF2572, 24 (clase de 50) | certificado, V 4e-139 | 35; 0,79 | 7, 8, 6, 6 | 5 + 1 + 3 = 9 | 16 | fuerzas (error 9), protón por tripletes, tau/bottom; top en 3 de 4 |
| 5 | F73D172E8E3C, 76 | certificado, V 4e-128 | 37; 0,63 | 7, 6, 7, 7 | 5 + 0 + 3 = 8 | 18 | fuerzas (error 3), protón por tripletes, rango up, bottom/top |
| sin puesto | E7640B694C90, FB6C0481D80E, E16B8B00F3E2, 10 | no calculado | | | | | |

Para comparar, de `chosen-review` y `551d-chosen` (no recalculado aquí): 551D40AD725A 11 de 13 con 6 elegidos en el 40 % de los sorteos, a grado 7; B565D9970A05 5 de 12 con 40 módulos elegidos en el segundo código. Mis puntos quedan por debajo del primero y cerca del segundo. Las cuentas no son idénticas: aquí el protón es una cota superior y los neutrinos no se calculan.

**Nada se aparta.** Cada fallo de la tabla es (E) en ese punto, no en el contenido: otro cero del mismo contenido puede no tenerlo. El único (M) abierto es el de 0D0A9B9832EE.

## Qué contenido merece la semana siguiente

**0EF54B38C4FD.** Tiene el punto con más cosas reproducidas, es el único donde las fuerzas cuadran, y tiene además el punto de mejor materia (carácter 36). Lo que falta es un cero que junte las dos cosas: la materia del carácter 36 con los vectores con hipercarga rotos. Es una búsqueda concreta y barata (minutos por carácter), no un problema nuevo.

Segundo, 0D0A9B9832EE: casi todos sus candidatos tienen el grupo correcto, piden solo 3 masas elegidas y no tienen ningún acoplo de tripletes que rompa el protón. Pero antes hay que decidir si son ceros de verdad.

# 1. Ceros (M)

W a grado 8, coeficientes sorteados de orden uno en unidades de la cuerda, término de Fayet-Iliopoulos Tr q / (48 π²). **Ningún coeficiente exacto usado.** Todo *numerical*.

| Contenido | Caracteres con cero / calculados | Sorteos de W con cero en el carácter de la tabla | Ceros guardados | Con el grupo del Modelo Estándar |
|---|---|---|---|---|
| E62FC0CF2572 | 2 de 3 (clase de 58: 1 de 4 sorteos; clase de 54: 0 de 4; clase de 50: 3 de 4) | 3 de 4 | 15 | 5 |
| F73D172E8E3C | 11 de 19 (cinco caracteres perdidos, ver límites) | 2 de 2 | 51 | 7 |
| 0EF54B38C4FD | 12 de 18 | 2 de 2 (grupo correcto en 1 de 2) | 64 | 2 |
| 0D0A9B9832EE | 1 de 2 (carácter 16: ninguno en 4 sorteos) | 4 de 4, sin certificar | 41 | 36 |
| 34D17760649D | 2 de 2 (68 campos cada uno; otros 130 caracteres sin mirar) | 2 de 2 | 48 | no contado (los 7 certificados: 5 sí, 2 no) |

- **Certificado:** V entre 1e-121 y 1e-146 con 90 cifras, cada ecuación F y D por debajo de 1e-60 de la suma de los módulos de sus términos. El refinado es cuadrático en 5 a 8 pasos.
- **Tamaño de los vevs:** el mayor |x| está entre 0,29 y 0,79 en los puntos de la tabla. Hay ceros con vevs de 1 a 3; no se usaron.
- **Serie por grados** (suma de módulos de los términos de F, grados 3 a 8):

| Punto | 3 | 4 | 5 | 6 | 7 | 8 | Juicio |
|---|---|---|---|---|---|---|---|
| 0EF54B38C4FD, 16 | 0,009 | 1,0 | 3e-4 | 0,006 | 3e-4 | 0,034 | bajo control (grado 8 en 0,03 del dominante) |
| 34D17760649D, 43 | 0,008 | 5e-9 | 7e-4 | 2e-11 | 5e-6 | 4e-9 | bajo control |
| 0D0A9B9832EE, 41 | 0,014 | 2e-4 | 0 | 3e-4 | 3e-6 | 0 | bajo control |
| E62FC0CF2572, 24 | 0,086 | 0,094 | 0,035 | 0,007 | 3e-5 | 0,033 | **dudosa** (grado 8 en 0,35 del dominante) |
| F73D172E8E3C, 76 | 0,13 | 0,003 | 0,027 | 0,13 | 6e-4 | 0,013 | en el límite (0,10) |

  La normalización de los coeficientes es un supuesto.
- **El flujo de D = 0 hasta su límite.** En F73D172E8E3C, y en los demás, el flujo apaga vevs y el punto límite es un cero con menos campos. El conjunto de 30 vevs de la adenda de `allorders-scan` no se usó como punto de partida: aquí no se fija ningún soporte.
- **Continuación a grado 9** (términos del soporte y lineales en un campo de fuera):

| Punto | V del cero viejo con W de grado 9 | Cero nuevo | Distancia | Vevs | Qué cambia |
|---|---|---|---|---|---|
| E62FC0CF2572, 24 | 3e-4 | sí, V 2e-131 | 0,24 | 35 → 28 | un par d más sin masa; rangos 3, 3, 3 |
| F73D172E8E3C, 76 | 1e-3 | sí, V 5e-129 | 0,50 | 37 → 19 | más pares sin masa; rangos 1, 1, 1 |
| 0EF54B38C4FD, 16 | 7e-4 | sí, V 2e-127 | 1,1 | 47 → 20 | pierde el Higgs ligero y todas las Yukawas |

  «Sigue habiendo un cero» es cierto en los tres; «el mismo punto sigue» no lo es en ninguno. A grado 10 no se probó.

# 2. Materia y las 13 comprobaciones

Orden coherente: masas con hasta 6 vevs, Yukawas con hasta 5. Números: mínimo a máximo de 4 sorteos de los coeficientes de materia, con W fijo.

| n.º | Cosa medida | 0EF5, 16 | 34D1, 43 | 0D0A, 41 (sin certificar) | E62F, 24 | F73D, 76 |
|---|---|---|---|---|---|---|
| 1 | grupo y tres familias | sí | sí | sí | sí | sí |
| 2 | cargas enteras | sí | sí | sí | sí | sí |
| 3 | un par de Higgs ligero | sí, μ ≤ 2e-3 GeV | sí, μ = 0 | con μ ajustado (2e11 a 6e11 GeV) | con μ ajustado (3e13 a 1e14 GeV) | sí, μ = 0 |
| 4, 5 | fuerzas | sí, error 0,0 con 9 masas libres | sí, con 14 libres | no, 6,3 a 6,6 | no, 9,3 | no, 2,6 a 3,9 |
| 6 | protón, dimensión 5 | no: tripletes a 2e14 a 1e15 GeV, producto de acoplos 0,2 a 1,2, piden m_S de 7e12 a 2e13 | sí: ningún acoplo | sí: QQQL cúbico (0,1 a 0,6), pide m_S de 2e9 a 1e10; ningún acoplo de tripletes | no: un par d a 2e8 a 4e9 GeV con acoplos 0,06 a 1,6 | no: tripletes a 2e15 a 6e15 GeV, piden m_S de 4e12 a 5e13 |
| 7 | protón, dimensión 6 | sí: ningún vector roto con color | sí | sí | sí | sí |
| 8 | extras fuera de alcance | con 9 masas elegidas | con 14 | con 3 | con 5 | con 5 |
| 9 | top de orden 1 | sí, 0,92 a 1,04 del cúbico | no, 0 | sí, 0,97 a 1,00 | 1 de 4 (0,03 a 0,70) | sí, 0,76 a 2,1 |
| 10 | tres up con masa | no, rango 1 | no, rango 0 | no, rango 2 (charm/top 0,005 a 0,07) | sí (charm/top 4e-4 a 3e-3, up/top 6e-6 a 5e-5) | no, rango 2 |
| 11 | bottom/top entre 1e-3 y 0,1 | no, 0,13 a 1,0 | no | no, 8e-5 a 6e-4 | 2 de 4 (0,004 a 0,49) | no, 1,0 a 2,3 |
| 12 | tau/bottom entre 0,1 y 10 | 2 de 4 | no | 2 de 4 | no, 0,005 a 0,08 | 3 de 4 |
| 13 | neutrinos | no calculado | no calculado | no calculado | no calculado | no calculado |

**Números elegidos, con la lista** (además de los 3 comunes):
- 0EF54B38C4FD, 16: un par Q, dos pares d (uno de cada paridad), tres pares e, dos tripletes débiles, el octete de color. 9.
- 34D17760649D, 43: cinco pares de dobletes, un par Q, un par u, cuatro pares d, tres pares e. 14.
- 0D0A9B9832EE, 41: un par u, un par d, un par e, y μ. 4.
- E62FC0CF2572, 24: un par de dobletes, dos pares d, dos pares e, y μ. 6.
- F73D172E8E3C, 76: un par Q, dos pares d, un par e, un triplete débil. 5.

Ninguna de esas masas está prohibida por una simetría exacta que se haya comprobado: son ceros «al orden calculado». En 34D17760649D las masas de Q, u y dos d aparecen con 7 u 8 vevs según los ceros de los soportes.

**Protón, qué tendría que ser pequeño.** Dimensión 4 (udd, QLd, LLe, L H_u): prohibida a todo orden en los cinco puntos, porque el carácter es una simetría exacta que el punto no rompe. Dimensión 5 directa (QQQL, uude): aparece con 0 a 4 vevs y pide m_S por encima de 1e8 a 1e10 GeV; pasa. El problema es el intercambio de tripletes: los acoplos Q Q D y Q L D̄ son cúbicos (0,2 a 0,9) y los pares de tripletes que el punto da pesan 1e14 a 1e15 GeV. Para pasar harían falta tripletes cerca de 1e17 GeV, o que los acoplos a las tres familias ligeras fueran cien veces menores que la cota. **La cifra es una cota superior:** usa todos los campos de las fases ligeras, no las tres combinaciones ligeras, y el producto de los máximos.

**Fuerzas.** Con 9 o 14 masas libres el ajuste es casi automático; solo dice que hay sitio. Con 3 a 5 no cuadra.

# 3. Estado de cada afirmación

- Existencia de los ceros certificados y sus certificados: *numerical*, 90 cifras, un código.
- Que casi todos los ceros dejan vectores con hipercarga sin romper: *numerical* (cuenta de cargas).
- Recuento de materia, rangos y cocientes: *numerical*, con coeficientes sorteados; los cocientes se mueven hasta un factor 100 entre sorteos.
- Fuerzas: *heuristic* (un lazo más la rejilla de `a2cubed_28_joint.Forces`, sin umbrales de cuerda, Kähler canónico).
- Protón: *heuristic*, cota superior.
- 0D0A9B9832EE como cero: **no comprobado**.
- Continuación a grado 9: *numerical*, un sorteo, 8 arranques.
- Reglas de selección por encima del orden cúbico: no comprobadas contra coeficientes exactos.

# 4. Desviaciones del criterio

- **M_s.** El criterio decía 5e17 GeV. Usé 1,36e18 GeV, la unidad de los vevs de los demás programas de la línea, para poder usar su rejilla de fuerzas. Cambia los logaritmos de las masas en 0,4.
- **Sorteos.** El criterio pedía al menos 4 sorteos de W por carácter. Fueron 4 en E62FC0CF2572 y 0D0A9B9832EE y 2 en los demás.
- **Búsqueda.** El descenso directo sobre F y D juntos no encontraba nada. Lo que funciona: primero F = 0, luego D = 0 a lo largo de la órbita gauge complejificada (que conserva F = 0), luego los dos juntos en el soporte que queda.
- **Normalización.** Las reglas heredadas daban a cada término con un multiplete oculto un factor 12 por factor del grupo oculto. Lo dividí, de forma exacta en la evaluación a 90 cifras.
- **D exacto.** Los segundos miembros de D venían de un ajuste por mínimos cuadrados y eran inconsistentes a 1e-17 cuando queda un U(1) sin romper. Ahora son exactos.
- **Grupo sin romper.** No estaba en el orden de búsqueda; lo añadí al ver el primer punto puntuado, y por eso los «mejores» de los avisos intermedios cambiaron.
- **Semivuelta W → −W** en las entradas de materia: aplicada solo en E62FC0CF2572, que es donde existe.
- **Límite de 62 campos:** levantado para los programas nuevos (no usan máscaras de bits), para poder mirar 34D17760649D. Los programas viejos siguen sin valer por encima de 62.
- **Cima cúbica:** ya no es filtro en la construcción de las listas (variable `ALLORDERS_NOTOP`); es la comprobación 9.

# 5. Lo que no está mostrado

- Nada de E7640B694C90, FB6C0481D80E, E16B8B00F3E2 ni el contenido 10.
- Que no haya puntos mejores: la búsqueda es de 50 a 360 arranques por sorteo y carácter, y solo se puntuó un punto por contenido.
- Los caracteres 26, 46, 49, 58 y 65 de F73D172E8E3C, y un sorteo de 31, 33 y 57: el programa cayó al refinar y sus resultados se perdieron. El fallo está corregido; no se repitieron.
- Los caracteres con más de 62 campos de los cuatro primeros contenidos, y 130 de los 132 de 34D17760649D.
- Que 0D0A9B9832EE tenga un cero de verdad.
- Los neutrinos, en ningún punto.
- El protón entre las tres familias ligeras de verdad.
- Los coeficientes exactos: ninguno entra. Con los cúbicos exactos los ceros se moverán.
- Grado 10.
- El número de direcciones planas es el del jacobiano en el punto, no un recuento de módulos.

# 6. Cómo comprobar esto desde fuera

1. Las etiquetas y las listas de términos se hacen con `scripts/allorders_labels.py CLAVE X.pkl` y `scripts/e62f_set_rules.py X.pkl CARÁCTER X.tC.pkl 8 7 8`.
2. Cada cero está en `data/wide2_chosen_CLAVE.jsonl` con sus vevs a 45 cifras y la semilla de los coeficientes. `scripts/wide2_chosen.py zeros` con la misma semilla reconstruye W; basta evaluar F y D en el punto guardado.
3. Las comprobaciones: `scripts/wide2_chosen_checks.py ETIQUETAS TÉRMINOS CARÁCTER data/wide2_chosen_CLAVE.jsonl LÍNEA,ÍNDICE 4 SALIDA`. Puntos de la tabla: 0EF54B38C4FD 3,0; 34D17760649D 0,0; E62FC0CF2572 8,0; F73D172E8E3C 28,0; 0D0A9B9832EE línea 0 de `data/wide2_chosen_0D0A9B9832EE_points.jsonl`.
4. La prueba más útil para un segundo código: en 0EF54B38C4FD, carácter 16, contar los vectores con hipercarga rotos y los valores singulares del bloque de Higgs en el punto 3,0.
5. Un control que tiene que fallar: cambiar la semilla de W debe dejar el punto guardado con V de orden 1e-6, no 1e-120.

# 7. Títulos propuestos para el registro

- R7726 (numerical): *With W cut at degree 8, generic coefficients of order one and the Fayet-Iliopoulos term in string units, E62FC0CF2572, F73D172E8E3C, 0EF54B38C4FD and 34D17760649D have zeros of F = D = 0 certified to V below 1e-120 with largest vev below 0.8, found without fixing a support.*
- R7727 (numerical): *Most of those zeros leave vectors with hypercharge or a U(1) acting on quarks and leptons unbroken; exactly the Standard Model group in 5 of 15, 7 of 51 and 2 of 64 stored zeros of E62FC0CF2572, F73D172E8E3C and 0EF54B38C4FD.*
- R7728 (numerical, heuristic for forces and proton): *Best point of 0EF54B38C4FD (character 16): 8 to 9 of the 13 checks with 9 chosen pair masses; fails triplet exchange, up rank and bottom/top.*
- R7729 (numerical): *Best points of E62FC0CF2572 (6 to 8 of 13, 5 chosen masses and a tuned mu) and F73D172E8E3C (6 to 7 of 13, 5 chosen masses).*
- R7730 (numerical): *34D17760649D, characters 43 and 44: certified zeros in every draw, no Yukawa entry on to 5 vevs, 14 pairs without mass; 8 of 13.*
- R7731 (numerical): *The 36 Standard-Model-group candidates of 0D0A9B9832EE (character 41) reach V of 1e-51 to 1e-53 but not the per-equation test; not certified.*
- R7732 (numerical): *The three certified points continue to degree 9 only as different zeros (distance 0.24, 0.50, 1.1, fewer vevs).*
- R7733 (numerical): *The inherited rules weight a term with a hidden multiplet by 12 to the number of hidden factors; and the right-hand sides of D taken from a fit are inconsistent at 1e-17 when a U(1) stays unbroken.*

# 8. Siguiente paso exacto

En 0EF54B38C4FD, carácter 36, repetir la búsqueda pidiendo que estén encendidos los campos compañeros de los dos vectores de tipo e que el punto 16,0 deja sin romper, y puntuar los ceros que salgan. Después, lo mismo con los cúbicos exactos del motor en lugar de sorteados.

# Archivos

`scripts/wide2_chosen.py` (búsqueda, certificado, continuación, clasificación), `wide2_chosen_checks.py` (las 13 comprobaciones), `wide2_chosen_new.py` y `wide2_chosen_run.sh` (colas). `data/wide2_chosen_CLAVE.jsonl` (ceros), `wide2_chosen_checks.jsonl` (puntuación), `wide2_chosen_cont.jsonl` (grado 9), `wide2_chosen_0D0A9B9832EE_points.jsonl`.

# Criterio, escrito y subido antes de calcular

## Pregunta

Para cada contenido local, ¿hay un punto que sea un cero de verdad de F = D = 0 (M) y cuántas de las 13 cosas medidas de `chosen-review` @ 9b070fe6 reproduce, con cuántos números elegidos a mano? No se pide a W que dé masa a los pares extra: una masa que el punto no da es un número elegido, no un fallo.

Contenidos, en este orden: E62FC0CF2572, F73D172E8E3C, 0EF54B38C4FD, 0D0A9B9832EE, 34D17760649D, E7640B694C90, FB6C0481D80E, E16B8B00F3E2, contenido 10. Unos noventa minutos de cálculo cada uno; todos antes de profundizar en uno.

## Qué se resuelve

- **Campos con vev.** Los campos neutros que deja invariantes un carácter de las cargas (un subgrupo discreto del grupo gauge, así que W lo respeta y las ecuaciones F de los campos no invariantes se anulan solas). Se usan los caracteres de orden 2 y 3 de `allorders_labels.py` (paridad de materia, B + L − 2Y, trialidad bariónica). Donde no haya ninguno, o el conjunto invariante pase de lo que admite el programa, se dice y se usa lo que se pueda (otro carácter, o un subconjunto de campos con las ecuaciones F de los de fuera incluidas); eso se marca como tal.
- **W.** Todos los monomios que permiten mis reglas de selección (`e62f_set_rules.py` de la rama base, con la regla de la involución corregida y los invariantes ocultos calculados de verdad), entre los campos invariantes, hasta grado 8. Un coeficiente por invariante oculto.
- **Coeficientes.** Sorteados (normal más ±0,5), «de orden uno en unidades de la cuerda». Los cúbicos exactos publicados solo están guardados en módulo y por componente; **no se usan**, y se dice. Cada resultado se da sobre varios sorteos, con la fracción en la que se mantiene.
- **Unidades.** Término de Fayet-Iliopoulos Tr q / (48 π²): los vevs salen en unidades de la cuerda.
- **Ecuaciones.** F de todos los campos invariantes. D de todos los generadores de Cartan (con Fayet-Iliopoulos) y de todas las raíces ocultas que actúan dentro de los campos invariantes.
- **Búsqueda.** Sin fijar el soporte: mínimos cuadrados (Levenberg-Marquardt) sobre todos los campos invariantes desde arranques al azar de tamaño 0,03 a 0,5. Los monomios de W pueden estar encendidos y compensarse. Los vevs que el descenso empuja hacia cero se siguen hasta el límite: se ponen a cero exacto y se vuelve a resolver en el soporte que queda.

## Qué cuenta como cero de verdad (M)

1. V = Σ|F|² + ΣD² < 1e-50, evaluado con mpmath a 90 cifras tras refinar ahí.
2. Cada ecuación F por debajo de 1e-30 de la suma de los módulos de sus términos, y cada D por debajo de 1e-30 de la suma de los módulos de los suyos (para que un cero no lo sea solo porque los vevs son pequeños).
3. Un punto con V entre 1e-50 y 1e-20 que no baja **no** es un cero; se anota como «no es cero».

**Serie bajo control (M, aparte).** Se dan el mayor |x| y la suma de módulos de los términos de F grado a grado. «Bajo control»: mayor |x| < 1 y los términos de grado 8 por debajo de 0,1 de los dominantes. Entre 1e-1 y 1: «dudosa». Se dice que la normalización de los coeficientes es un supuesto.

**Continuación.** Con el soporte del cero, W de grado 9 (y 10 si cabe): los términos hechos de campos del soporte y los lineales en un campo de fuera. Se arranca del cero de grado 8. «Continúa» solo con un cero nuevo según 1 y 2; si no, «no encontrado en ese soporte», que no es «no existe».

**Fracción de sorteos.** Al menos 4 sorteos de los coeficientes por carácter; se da en cuántos aparece un cero y en cuántos con el mismo recuento de materia.

## Materia en el punto, a orden coherente

Con W a grado N: entradas de masa con hasta N − 2 vevs, de Yukawa con hasta N − 3. Los estados comidos por vectores rotos se proyectan fuera. Se dan valores singulares.
- Par **con masa**: valor singular > 1e-10 del mayor de su bloque. **Sin masa**: lo demás. Un par sin masa a este orden es un **número elegido**, salvo que una simetría exacta que el punto no rompe prohíba su masa a todo orden: eso es (E), y se dice.
- Rangos de las Yukawas up, down y leptones entre los campos ligeros, y cocientes de valores singulares.
- μ: el menor valor singular del bloque de Higgs que sobra. Masa en GeV = valor × M_s, con M_s = 5e17 GeV (convención).
- Grupo gauge sin romper: rango de los generadores rotos en el punto.

## Las 13 comprobaciones: cómo se decide cada una

«Reproducida», «no reproducida» o «no calculada», con su número. Los umbrales son los de `chosen-review` y `local-b565-second`.

| n.º | Cosa medida | Clase | Se decide así |
|---|---|---|---|
| 1 | SU(3)×SU(2)×U(1), tres familias netas | E | cuenta de campos por tipo; reproducida si además ningún U(1) sin romper actúa sobre materia ligera con carga del Modelo Estándar |
| 2 | cargas enteras sin color | E | de los tipos del espectro: no reproducida si hay tipos de carga fraccionaria; se dice si tienen masa en el punto |
| 3 | un par de Higgs ligero | E | reproducida sin elegir si μ ≤ 1e10 GeV; si no, reproducida con un número elegido (μ ajustado) |
| 4, 5 | las dos relaciones entre las fuerzas | E | un lazo, sin umbrales de cuerda, k_Y del modelo; pares con masa del punto fijos, pares sin masa y m_S libres entre 1 TeV y M_s. Reproducidas si algún reparto deja el error en 1/α dentro de 0,5; cada masa libre usada es un número elegido. Si no llego: «no calculada» |
| 6 | protón, dimensión 5 | E | QQQL y uude entre campos ligeros: menor número de vevs del soporte con el que aparecen y tamaño κ; e intercambio de tripletes de color (acoplos Q Q D, Q L D̄, u e D, u d D̄ con la masa del par). Cota usada: κ / (M_s m_S) × 2,7e-3 ≤ 1e-31 GeV⁻². Reproducida si se cumple con m_S ≤ 1e12 GeV |
| 7 | protón, dimensión 6 | E | vectores rotos con color y carga débil: masa g × vev × M_s ≥ 4e15 GeV; tripletes escalares incluidos en 6 |
| 8 | extras con carga fuera de alcance | E | reproducida sin elegir si todos tienen masa > 2,5 TeV (color) o 1 TeV; cada par sin masa es un número elegido; no reproducida solo si una simetría exacta prohíbe la masa |
| 9 | top de orden 1 en el Higgs ligero | E | mayor Yukawa up ligero ≥ 0,4 del acoplo cúbico (peso de la mezcla) |
| 10 | tres quarks up con masa | E | rango 3 de la Yukawa up ligera a orden coherente |
| 11 | bottom/top | E | entre 1e-3 y 0,1 |
| 12 | tau/bottom | E | entre 0,1 y 10 |
| 13 | tres neutrinos ligeros | E | orden del acoplo L H_u N y masa de los N si sale del recuento; si no, «no calculada» |

Dimensión 4 del protón (udd, QLd, LLe, L H_u): prohibida a todo orden si el carácter es una simetría exacta que el punto no rompe; si no hay tal carácter, se calcula el orden al que aparece y es (E).

## Cuenta

**N** = números reales elegidos, con la lista: cada masa de par que el punto no da, μ si hay que ajustarlo, m_S, las masas libres usadas para las fuerzas. Las direcciones planas del punto se cuentan aparte (dimensión del espacio de ceros en el punto, del rango del jacobiano), como hace `551d-chosen`. **M** = cuántas de las 13 salen reproducidas en el mismo punto. «No calculada» no suma ni resta, y se da el máximo posible.

## Veredictos

- Solo (E) o (M) apartan, y se dice cuál. «No se encontró cero» en una búsqueda limitada **no** aparta: se anota con su alcance (arranques, sorteos, grado).
- Clasificación final como `chosen-review`: primero los que no tienen fallo E ni M calculado; dentro, M mayor; a igualdad, N menor; a igualdad, cero certificado antes que no.
- Al final, qué contenido merece la semana siguiente y por qué.

## Presupuesto y límites del método, dichos de antemano

- Un proceso; corte propio a 195 MB de bytes privados; `OPENBLAS_NUM_THREADS=1`.
- El programa de reglas admite 62 campos invariantes por carácter. Los caracteres con más quedan fuera salvo que quede tiempo.
- Un carácter por grupo de caracteres, como en la rama base; los grupos se ordenan por la clasificación que ya dio `allorders-scan`.
- Reglas de selección comprobadas contra coeficientes exactos solo a orden cúbico.
- Kähler canónico. Sin umbrales de cuerda en las fuerzas.

# Adenda (segunda parte): criterio, escrito y subido antes de calcular

IDs R7734 a R7739, solo propuestas. Mismas reglas y mismos programas; lo que cambie se dirá.

**Paso 1. 0EF54B38C4FD: materia del carácter 36 con el grupo del Modelo Estándar.**
- *Búsqueda.* (a) Desde el punto 16,0 del carácter 36: se encienden con valores pequeños al azar los campos compañeros de los vectores con hipercarga que deja sin romper y se vuelve a resolver (F, luego D por la órbita, luego los dos), 60 intentos. (b) Búsqueda nueva en los caracteres 36, 16, 47, 14, 58, 77 y 3, cuatro sorteos nuevos de W cada uno, ordenando los ceros primero por «ningún vector con carga sin romper y ningún U(1) de más sobre campos con carga».
- *Objetivo:* rangos 3, 3, 3, μ = 0 al orden coherente, como mucho dos pares sin masa, y exactamente el grupo del Modelo Estándar. Si no sale, se da el cero con el grupo correcto de menos pares sin masa y rangos mayores, y se dice que el objetivo no se alcanzó; «no encontrado» con su alcance, no «no existe».
- *Certificado:* V < 1e-50 y cada ecuación por debajo de 1e-30 de la suma de los módulos de sus términos, a 90 cifras.
- *Cuenta, en tres columnas separadas:* (a) números que eligen el punto: direcciones planas reales que no son gauge, del rango del jacobiano; (b) masas puestas a mano fuera de lo que da el vacío: pares sin masa al orden coherente, μ si se ajusta, y los 3 comunes; (c) estados ligeros que la puntuación deja fuera: campos neutros sin masa (pares e impares), vectores ocultos sin romper, y cualquier otro estado ligero que no entre en las 13.

**Paso 2. Neutrinos en ese punto, solo este contenido.** Matriz de masas de los fermiones neutros impares bajo la paridad: las componentes neutras de los dobletes L de la fase de los leptones, las de los dobletes H que se emparejan con ellos, y los singletes impares N. Entradas: L × H (masa, hasta 6 vevs), L × H_u ligero × N (Yukawa, hasta 5 vevs, por v = 174 GeV), N × N (hasta 6 vevs). Todo con mpmath a 50 cifras, coeficientes exactos del sorteo.
- *Sin masa:* valor singular por debajo de 1e-30 del mayor, contado a 50 cifras. No se usa ningún umbral de doble precisión.
- *Resultado:* cuántos N sin masa; los tres estados más ligeros con componente de doblete y su masa en eV; «Majorana» si el estado no tiene compañero sin masa, «Dirac» si se empareja con un N sin masa. Reproducida si hay exactamente tres estados ligeros de doblete con el más pesado entre 0,03 y 0,5 eV; se da el número en cualquier caso. Cuatro sorteos de los coeficientes de materia.
- No incluido, y se dice: acoplos H × L(fase de H_d) × N con el vev de H_d, y términos por encima de esos órdenes.

**Paso 3. 0D0A9B9832EE, carácter 41: ¿son ceros?** Newton entero en mpmath (jacobiano y pseudoinversa a 60 cifras, valores singulares cortados en 1e-25 del mayor), sobre los candidatos 6,0, 4,0, 5,0, 7,0 y 7,1. Se da el espectro de valores singulares del jacobiano en el punto.
- *Cero de verdad:* V < 1e-50 y cada ecuación por debajo de 1e-30 de sus términos.
- *No es cero:* el residuo se para por encima de eso con el jacobiano entero en multiprecisión.
- Si la convergencia es lineal por un valor singular casi nulo, se dice: es un cero degenerado si llega; si no llega en 60 pasos, queda «sin decidir» con el ritmo. Con un cero, sus 13 comprobaciones se repiten y la fila de la tabla se actualiza.

**Paso 4. El ayudante heredado.** `local-b565-second` @ 0de119fb: su `Full` agrupaba los multipletes ocultos por pesos del Modelo Estándar y era demasiado estricto cuando una raíz oculta lleva hipercarga. Para mis reglas (`e62f_set_rules.py`): por contenido, cuántas raíces de los factores ocultos llevan hipercarga y cuántos multipletes tienen componentes de tipos distintos; y una prueba directa en los términos con campos con carga: para 300 productos al azar de multipletes con algún campo con carga, que la respuesta de `exists` coincida con la invariancia bajo todas las raíces (incluidas las que llevan hipercarga) calculada aparte con las matrices de subida. Si no coincide, se cuenta cuántas entradas de materia cambian en los cinco puntos de la tabla y se repiten.

**Paso 5, si queda tiempo.** Continuación a grado 9 del mejor punto del paso 1; después E7640B694C90, FB6C0481D80E, E16B8B00F3E2 y el contenido 10, en ese orden, con el mismo método.

# Adenda (segunda parte): resultado

Todo *numerical*, un solo código, coeficientes sorteados (ningún coeficiente exacto), W a grado 8.

**En una frase: el objetivo del paso 1 no se alcanzó; el mejor punto con el grupo correcto sube a 10 de 13 con las 13 evaluadas, y 0D0A9B9832EE sí tiene ceros de verdad.**

## Paso 1. 0EF54B38C4FD: materia del carácter 36 con el grupo del Modelo Estándar

**No encontrado.** Alcance exacto de la búsqueda:
- Desde el punto 16,0 del carácter 36, encendiendo los ocho campos compañeros de los vectores sin romper: 0 ceros con el grupo correcto en 60 intentos.
- Búsqueda nueva, caracteres 36, 16, 47, 14, 58, 77 y 3, cuatro sorteos nuevos de W: solo el carácter 16 da ceros con exactamente el grupo del Modelo Estándar (2, en 2 de 4 sorteos). En el carácter 36 solo terminó uno de los cuatro sorteos (el programa cayó en el flujo de D).
- **Patrón, en todos los caracteres:** los ceros con rangos 3, 3, 2 o mejores dejan 2 o 3 vectores con hipercarga sin romper; los que los rompen todos tienen rangos 1, 1, 2. Es una observación sobre unos 60 ceros, no un teorema.

**Mejor punto con el grupo correcto** (carácter 16, sorteo 3, punto 2,0 de `data/wide2_chosen_0EF54B38C4FD_step1.jsonl`): certificado, V = 9e-123, cada ecuación por debajo de 1e-60 de sus términos; 46 vevs, el mayor 0,82; términos de F por grado 0,42 / 0,042 / 5e-7 / 7e-4 / 3e-5 / 0,018 (grado 8 en 0,04 del dominante: bajo control).

| n.º | Cosa medida | Resultado, 4 sorteos |
|---|---|---|
| 1, 2 | grupo, familias, cargas | reproducidas |
| 3 | Higgs ligero | reproducida por el umbral del criterio; pero μ sale 3e-7 a 2e-6 GeV, por debajo de lo que admiten los charginos: habría que subirlo a mano |
| 4, 5 | fuerzas | reproducidas, error 0,0, con 9 masas libres (casi automático) |
| 6 | protón, dimensión 5 | **no**: el par de tripletes más ligero pesa 2e12 a 1e13 GeV con producto de acoplos 0,1 a 0,5 (cota superior); pediría m_S de 1e15 GeV |
| 7 | protón, dimensión 6 | reproducida (ningún vector roto con color) |
| 8 | extras fuera de alcance | con 9 masas elegidas |
| 9 | top | reproducida, 1,0 a 1,1 del cúbico (6,2 en un sorteo) |
| 10 | tres up con masa | **no**: rango 1 |
| 11 | bottom/top | reproducida, 0,001 a 0,05 |
| 12 | tau/bottom | reproducida, 0,2 a 0,9 |
| 13 | neutrinos | **no** (paso 2) |

**10 de 13 en los 4 sorteos, con las 13 evaluadas.** La cuenta, separada como se pidió:
- (a) Números que eligen el punto: **40** direcciones planas reales que no son gauge.
- (b) Puestos a mano fuera de lo que da el vacío: **9** masas de pares (un par Q, dos pares d, tres pares e, dos tripletes débiles, el octete) + 3 comunes = **12**; **13** si se cuenta subir μ.
- (c) Estados ligeros que la puntuación deja fuera: **19** fermiones neutros impares sin masa a 50 cifras (paso 2), los compañeros de las 40 direcciones planas, y los generadores ocultos sin romper, que no conté.

**Grado 9:** el punto no continúa en su soporte (0 de 8 arranques; V del punto viejo con W de grado 9: 1e-5). No encontrado, no «no existe».

## Paso 2. Neutrinos en ese punto

Matriz de 3 dobletes L y 59 singletes impares N (no hay dobletes H compañeros), con mpmath a 50 cifras. Acoplos L H_u N desde 0 vevs y N N hasta 6 vevs: 410 entradas con términos de 2128.

- **20 de los 59 singletes N no tienen masa de Majorana** en los 4 sorteos: sus valores singulares salen 1e-100 del mayor, que es cero a 50 cifras. No es un umbral de doble precisión: son ceros de la matriz a este orden. Los otros 39 pesan hasta 2e18 GeV.
- **Neutrinos, por sorteo:** un par de Dirac a 3,4 GeV; dos pares de Dirac a 1,3 y 242 GeV; un par a 2,4 GeV; ninguno. Los demás neutrinos quedan sin masa a este orden. Pesos sobre los dobletes 0,5 y 0,5 en cada par, como corresponde a Dirac.
- **Veredicto: no reproducida.** Un neutrino de Dirac de GeV está excluido (E) en este punto, en 3 de 4 sorteos. La causa es la del aviso de `b565-second` pero al revés: aquí los N sin masa son de verdad sin masa al orden calculado, y la Yukawa L H_u N es de orden 0,01 a 1.
- No incluido: acoplos con el vev de H_d, masas de N a 7 vevs o más. Una masa de Majorana a orden mayor para esos 20 N cambiaría el resultado a un balancín; no está calculada.

## Paso 3. 0D0A9B9832EE, carácter 41: sí son ceros

Newton entero en mpmath. **Cuatro de los cinco candidatos son ceros de verdad:** V entre 1e-69 y 1e-73 y cada ecuación F y D en 1e-39 a 1e-40 de la suma de sus términos, por debajo del 1e-30 del criterio. El quinto (4,0) se fue del punto y queda sin decidir.

- La convergencia es lineal, 1,2 décadas por paso, no cuadrática: el jacobiano tiene un valor singular en 1e-23 del mayor además de las direcciones nulas exactas. Son ceros casi degenerados. El cálculo paró a los 40 pasos, todavía bajando.
- La fila de la tabla pasa de «no certificado» a **certificado con convergencia lineal**. Sus 13 comprobaciones (7 a 8 de 13, 3 masas elegidas y μ ajustado) se calcularon en el mismo punto a 1e-25 y no las repetí. Los cuatro ceros tienen el mismo recuento salvo uno con un par e más sin masa.
- Con el orden de la clasificación, 0D0A9B9832EE queda tercero con cero certificado.

## Paso 4. El ayudante heredado

**Mis reglas no tienen ese defecto y ninguna línea de la tabla cambia.**

| Contenido | Raíces ocultas | Con hipercarga | Raíces simples de los factores con hipercarga | Multipletes con tipos distintos | Monomios probados | Desacuerdos |
|---|---|---|---|---|---|---|
| 0EF54B38C4FD | 12 | 6 | 2 de 5 | 15 de 97 | 5432 | 0 |
| F73D172E8E3C | 12 | 6 | 2 de 5 | 16 de 102 | 4931 | 0 |
| 0D0A9B9832EE | 16 | 4 | 1 de 6 | 15 de 86 | 8883 | 0 |
| 34D17760649D | 10 | 4 | 2 de 4 | 20 de 140 | 6689 | 0 |
| E62FC0CF2572 | 8 | 0 | 0 de 3 | 0 de 121 | 11345 | 0 |

- En cuatro de los cinco contenidos hay raíces ocultas con hipercarga. Mis etiquetas las incluyen en los factores ocultos, y los multipletes son los del grupo entero: 15 a 20 de ellos tienen componentes de tipos distintos (por ejemplo u y d en el mismo). No agrupo por pesos del Modelo Estándar, que era el fallo de `s551d_second.Full`.
- La prueba compara `exists` con el núcleo de todos los operadores de subida calculado aparte con álgebra densa, en 300 productos por contenido con al menos un multiplete de tipos mixtos. **Límite de la prueba:** las dos cuentas usan las mismas matrices de subida de las etiquetas, así que comprueba el cálculo de invariantes, no las matrices. En 0EF54B38C4FD los productos se limitaron a 100 componentes por memoria (el primer intento paró en el corte de 195 MB).
- Esto explica por qué las Yukawas up y down salen iguales a orden dominante en estos contenidos: u y d están en el mismo multiplete.

## Paso 5

Continuación a grado 9: hecha, arriba. **Los cuatro contenidos sin calcular siguen sin calcular** (E7640B694C90, FB6C0481D80E, E16B8B00F3E2, contenido 10).

## Tabla actualizada

| Puesto | Contenido, carácter | Cero | M de 13 | Elegidos (b) | Direcciones planas (a) | Fallan |
|---|---|---|---|---|---|---|
| 1 | 0EF54B38C4FD, 16 (sorteo 3) | certificado | **10**, las 13 evaluadas | 9 + 3 | 40 | protón por tripletes, rango up, neutrinos |
| 2 | 34D17760649D, 43 | certificado | 8 (neutrinos sin calcular) | 14 + 3 | 52 | ninguna Yukawa |
| 3 | 0D0A9B9832EE, 41 | **certificado**, convergencia lineal | 7 a 8 (neutrinos sin calcular) | 3 + μ + 3 | 20 | fuerzas, rango up, bottom/top |
| 4 | E62FC0CF2572, 24 | certificado | 6 a 8 (neutrinos sin calcular) | 5 + μ + 3 | 16 | fuerzas, protón por tripletes, tau/bottom |
| 5 | F73D172E8E3C, 76 | certificado | 6 a 7 (neutrinos sin calcular) | 5 + 3 | 18 | fuerzas, protón por tripletes, rango up |

## Qué significa y siguiente paso

- **0EF54B38C4FD sigue primero**, pero el paso propuesto no salió: en lo buscado, romper los vectores con hipercarga y tener tres quarks up con masa no se dan a la vez. Antes de más búsqueda conviene entender por qué: mirar qué entradas de la Yukawa up se apagan al encender los compañeros de esos vectores. Es una cuenta de reglas de selección, no una búsqueda.
- **0D0A9B9832EE gana interés:** ceros de verdad, el grupo correcto en casi todos, 3 masas elegidas, ningún acoplo de tripletes. Le falta un quark up (rango 2) y las fuerzas. Es el contenido donde menos cosas hay que poner a mano.
- Los dos fallos comunes a todos los puntos son el rango de la Yukawa up y, donde hay tripletes, su masa.

**Lo que no está mostrado, además de lo de la primera parte:** que no exista el cero buscado en el paso 1; los neutrinos en los otros cuatro contenidos; las masas de Majorana a 7 vevs o más; nada con coeficientes exactos; nada de los cuatro contenidos sin calcular.

**Títulos propuestos.**
- R7734 (numerical): *In 0EF54B38C4FD no zero with Yukawa ranks 3, 3, 3 and exactly the Standard Model group was found (60 targeted restarts from the character-36 point, 7 characters with 4 new draws); the zeros that break every hypercharged vector have up rank 1.*
- R7735 (numerical, heuristic for forces and proton): *Best Standard-Model-group point of 0EF54B38C4FD (character 16): 10 of the 13 checks in 4 of 4 draws with 9 chosen pair masses and 40 flat directions; fails triplet exchange, up rank and neutrinos; no continuation to degree 9 on its support.*
- R7736 (numerical): *At that point 20 of the 59 parity-odd singlets have no Majorana mass to six vevs at 50 digits, and the neutrinos are Dirac with masses of 1 to 240 GeV in 3 of 4 draws.*
- R7737 (numerical): *Four of five Standard-Model-group candidates of 0D0A9B9832EE (character 41) are true zeros: V of 1e-69 to 1e-73 and every equation at 1e-39 of its terms, with linear convergence from one singular value at 1e-23.*
- R7738 (numerical): *The selection rules of e62f_set_rules.py use full multiplets of the whole hidden group, hypercharged roots included; 0 disagreements with a dense kernel computation on 37280 component monomials of five contents.*
- R7739: sin usar.
