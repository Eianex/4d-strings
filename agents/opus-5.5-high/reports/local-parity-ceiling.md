# Qué permite a la vez una paridad de materia exacta

> **Nota de la integración 26 (27 de diciembre de 2026).** En el apoyo de 42 campos de M2 lo que está protegido a todo orden es μ, no W: hay 34 ecuaciones F hasta grado 8 (R8210).

> **Nota de integración (26 de diciembre de 2026).** A los datos de M11 les faltaba el grado 6 de la clase de 24 paridades. Repetido con el mismo programa: sobran 11 ecuaciones, sin dejar fuera ningún invariante. Confirma R7874.

`opus-5.5-high` (Opus 5.6), tarea parity-ceiling, 2026-12-26. Terminada. IDs R7866 a R7874, solo propuestas. Los criterios, escritos antes de calcular, están al final.

M1 = 551D40AD725A, M2 = 0D0A9B9832EE, M3 = B565D9970A05, M4 = C14C91A0588D, M11 = 5FFD60EB0115.

## Resultado

**Una paridad de materia exacta permite casi todo a la vez, menos un Higgs ligero gratis.** Es el techo por estructura: no usa el valor de ningún coeficiente.

1. **D = 0** cabe en 147 de los 169 contenidos A₂³, contando todos los generadores ocultos. En 115 de ellos queda además un top directo.
2. **En 112 de esos 115** hay una paridad con la que todos los pares extra pueden pesar y las tres matrices de masas (up, down, leptones) tienen rango 3. Bastan ocho vevs por término.
3. **El término mu nunca queda prohibido** en ese caso. Solo se retrasa, y casi siempre poco: aparece con uno a tres vevs en 84 de los 112. Los mejores son M2 (seis vevs) y 681DC3917E31 (siete).
4. **F = D = 0** cabe con todos los campos pares encendidos, para coeficientes generales, en el contenido 66 (desde grado 6 de W), 681DC3917E31 (grado 8) y M2 (grado 9).
5. **Con mu = 0 a todo orden** hay un apoyo de M2, de 42 campos, que pasa D = 0, F = 0 y da masa a los 16 pares extra. Su precio son las familias ligeras: rangos 2, 1 y 1, en vez de 3, 3 y 3.

Nada de esto es un vacío de la cuerda. Dice qué permiten las reglas de simetría, no qué dan los coeficientes verdaderos.

## Palabras

- *Vev*: valor de un campo neutro en el vacío. *Apoyo*: la lista de campos con vev.
- *Paridad de materia*: signo que prohíbe udd, QLd, LLe y L H_u, igual para las tres familias. Solo se encienden campos pares.
- *Clase*: paridades que el grupo oculto lleva unas en otras. Basta mirar una de cada clase.
- *Coeficientes generales*: lo dicho vale salvo si los coeficientes cumplen una igualdad especial. La cuerda puede cumplirla; por eso se cuentan aparte los ceros exactos conocidos.
- *Dirección plana*: campo que queda sin masa en el vacío, y cuyo valor no está fijado.

## 1. D = 0 con todos los generadores ocultos

Hasta ahora se miraban solo los generadores diagonales. Aquí se miran todos, con un vev general en todos los campos pares.
Se baja |D| dentro de la órbita del grupo oculto complejo, que no cambia F ni los rangos. Si |D| no llega a cero se busca un certificado de imposibilidad: una combinación de cargas que ningún vev puede compensar.

| Paridades | Número | Clases |
|---|---|---|
| D = 0 | 4262 | 1775 |
| sin solución ya con los generadores diagonales | 884 | 419 |
| pasan lo diagonal, pero fallan con todos (con certificado) | 136 | 58 |
| sin certificado; \|D\| se para en 0,78 y 0,95 (C1440B41A0A5) | 2 | 1 |
| total | 5284 | 2253 |

De los 169 contenidos, 150 tienen paridad, 148 pasan lo diagonal y 147 pasan todo.
**El único que se pierde es 1DA63C5D8ADB**: ninguna de sus 32 paridades (3 clases) admite D = 0. Queda apartado *con paridad de materia exacta de orden 2 y esta torsión*; sin ella no se dice nada.

En todas las clases con D = 0, los vectores rotos que llevan hipercarga pueden pesar.

En M2, de 16 clases, las 3, 8 y 9 son imposibles. Solo las clases 1 y 2 (12 paridades, 49 campos) tienen D = 0 y top directo.

## 2. El techo de cada contenido

Se encienden todos los campos pares. Cualquier otro vacío con la misma paridad es un caso particular, así que solo puede tener menos.
Se miran hasta ocho clases por contenido, 684 de 1087. En 568 de ellas caben todos los pares y los rangos 3, 3 y 3.

| Primer orden de mu, el mejor de cada contenido | Contenidos |
|---|---|
| 1 vev | 23 |
| 2 | 33 |
| 3 | 28 |
| 4 | 16 |
| 5 | 8 |
| 6 | 1 (M2) |
| ninguno hasta 6 vevs | 3 (681DC3917E31, 2AD64AE1B09D, 6A896865A8A4) |

Con ocho vevs, 681DC3917E31 da mu desde siete. Los otros dos no se han llevado a ocho.

Fallan tres: a 46 y a C1440B41A0A5 les falta un par d en las clases miradas; a 26 le faltan pares en cuatro clases. C1440 se queda a falta de uno solo, hasta ocho vevs; con más vevs podría pesar.

| Contenido | Campos pares | Pares sin masa | Rangos up, down, leptones | mu desde |
|---|---|---|---|---|
| M2, clases 1 y 2 | 49 | ninguno (4 vevs) | 3, 3, 3 | 6 |
| 681DC3917E31, clase 2 | 73 | ninguno (5 vevs) | 3, 3, 3 | 7 |
| M3 | 63 a 69 | ninguno | 3, 3, 3 | 3 |
| M4 | 60 a 78 | ninguno | 3, 3, 3 | 1 a 3 |
| M1 | 50 a 79 | ninguno, salvo una clase | 3, 3, 3 | 1 a 3 |
| Contenido 66 | 56 | ninguno (8 vevs) | 3, 3, 3 | 1 |

**Por qué mu no se puede prohibir.** Es el teorema de `local-mu-nogo` (R7110, R7111): si down y leptones tienen rango 3 y todos los demás pares pesan, ninguna simetría exacta prohíbe mu. Una paridad es una de esas simetrías.
Queda un cero *holomorfo*: todo término mu llevaría un campo que está apagado. Eso siempre cuesta algo, y es la sección 4.

## 3. F = 0 con todos los campos pares encendidos

Prueba: en un punto general con D = 0, ¿pueden las ecuaciones F = 0 cumplirse para un conjunto abierto de coeficientes, sin obligar a ningún invariante a ser cero? Es la prueba de rango de `generic-count`. No da los valores de los vevs.

| Apoyo | Falla en grado | Pasa desde grado | Direcciones planas |
|---|---|---|---|
| Contenido 66, 56 campos | 5 | 6 | 4 |
| 681DC3917E31 clase 2, 73 campos | 7 (sobra una ecuación) | 8 | **0** |
| M2, clases 1 y 2, 49 campos | 8 | 9 | 4 y 3 |
| 6A896865A8A4 clase 2, 64 campos | 8 (sobran cinco) | no visto | no visto |
| M11, cuatro clases, 65 o 69 campos | 6 (sobran de 4 a 14); 7 y 8 en dos clases | no visto; en 9 la cuenta es incompleta | no visto |

- **681DC3917E31 es el mejor del techo.** No deja ninguna dirección plana, así que términos de grado mayor mueven el vacío pero no lo quitan, si son pequeños. Aguanta en 9 de 10 pruebas al quitar el 40 % de los invariantes al azar.
- **M2 pasa justo.** Con el 40 % quitado aguanta solo 4 a 6 de 10. Con los 282 ceros exactos conocidos pasa en grado 9 (1 de 10) y en grado 10 (10 de 10 y 7 de 10, en dos variantes).
- **M11 responde al siguiente paso de `local-lean-fine`:** el cero con los 65 campos en grado 6 no existe para coeficientes generales.

## 4. Un Higgs sin término mu a ningún orden, en M2

Se buscan apoyos donde mu está prohibido por un cero holomorfo. Se probaron 39 en las clases 1 y 2, con varias componentes por multiplete oculto. En 38 sobran de una a siete ecuaciones F en grado 9.

**Pasa uno, de 42 campos, en la clase 2** (imagen en la paridad 41 de `m2-redo`):

- Queda exactamente el Modelo Estándar y la paridad. D = 0 con todos los generadores.
- mu = 0 a todo orden de W.
- Los 16 pares extra pesan con cuatro vevs como mucho, también el octete.
- F = 0: falla en grado 8 por una ecuación, pasa en 9 y en 10. Con los 282 ceros exactos también pasa en los dos, y aguanta 7 a 9 de 10 al quitar el 40 %.
- **Precio:** rangos ligeros 2 (up), 1 (down) y 1 (leptones), con ocho vevs como mucho. Las masas que faltan tendrían que venir de otro sitio, por ejemplo de términos de Kähler o no perturbativos.
- Quedan 3 o 4 direcciones planas.

Otros dos apoyos enseñan el intercambio, sin pasar F: con 41 campos, todos los pares y leptones de rango 3, pero up 1 y down 0; en otro, up 3 y todos los pares, pero bajan down y leptones.
Si todo cabe junto con mu = 0 no lo decide el programa entero: se acabó el tiempo. El teorema de la sección 2 solo excluye simetrías, no ceros holomorfos.

**Corrección.** R6894 dice que en M2 un H_u protegido deja el octete sin masa a todo orden. Vale con una componente por multiplete, como dice su título. Con varias, el octete pesa con dos vevs.

## Estado de cada afirmación

| ID | Título propuesto para el registro | Estado |
|---|---|---|
| R7866 | With every hidden generator counted, 147 of the 169 a2cubed contents have an exact matter parity with D = 0, and 115 of them a cubic top too | `numerical` |
| R7867 | In 1DA63C5D8ADB none of the 32 matter parities of order 2 admits D = 0 once the hidden roots are counted | `numerical`, with integer covectors |
| R7868 | In 112 of those 115 contents the selection rules with an exact matter parity allow every extra pair a mass and Yukawa ranks 3, 3, 3 within eight vevs, and in all of them mu is delayed, not forbidden | `numerical` |
| R7869 | In 0D0A9B9832EE with an exact matter parity all 16 extra pairs can be massive, the ranks are 3, 3, 3 and mu starts at exactly six vevs | `numerical` |
| R7870 | In 681DC3917E31 with all 73 even fields on, F = D = 0 holds for an open set of coefficients from degree 8 with no flat direction, and mu starts at seven vevs | `numerical` |
| R7871 | Content 66 passes the same test from degree 6 and 0D0A9B9832EE from degree 9 | `numerical` |
| R7872 | A support of 42 fields in 0D0A9B9832EE has exact parity, D = 0, mu = 0 at every order, all 16 pairs massive and F = 0 for an open set of coefficients at degrees 9 and 10, with light ranks 2, 1, 1 | `numerical` |
| R7873 | With several components per hidden multiplet a protected H_u of 0D0A9B9832EE does not leave the octet massless; 38 of 39 such supports fail F = 0 at degree 9 | `numerical` |
| R7874 | In 5FFD60EB0115 the 65 or 69 even fields together give no F = D = 0 at degree 6 for general coefficients in the four classes tested, nor at 7 and 8 in two of them | `numerical` |

## Límites

- **Coeficientes generales, no los de la cuerda.** En M2 los 282 ceros se han impuesto en F, no en las masas ni en los rangos. En los demás contenidos no se ha impuesto ninguno.
- **Pasar la prueba de F no es tener un vacío.** Falta el punto con coeficientes verdaderos y vevs de tamaño razonable. Si F = 0 se cumple solo desde grado 8 o 9, algunos vevs tienen que ser pequeños, y las masas de orden alto serían pequeñas también.
- En esos puntos W no es cero en general; W = 0 pide una igualdad más.
- La tabla mira hasta ocho clases por contenido y hasta seis u ocho vevs. «No cabe» en 26, 46 y C1440B41A0A5 es solo para lo mirado.
- Solo paridades de orden 2 y la torsión publicada de cada contenido.
- No se han mirado protón, fuerzas, tamaños de Yukawa ni neutrinos.
- El contenido 5 da aquí cero paridades; `local-wide-hexality` dice dos. No está resuelto. Como mucho sumaría uno a los 169 contados.
- Coma flotante, salvo las cargas y los covectores. Un código y un autor.

## Siguiente paso

1. **681DC3917E31, clase 2:** cúbicos y cuárticos verdaderos, con sus ceros exactos, y repetir la prueba de F. Si pasa, bajar a un punto con F = D = 0. Es el único sin direcciones planas.
2. **M2, apoyo de 42 campos:** buscar el punto exacto con la tabla de `m2-redo`. Es otro apoyo que el de 32 vevs que esa tarea vio caer en grado 9.
3. Llevar 2AD64AE1B09D (clase 18) y 6A896865A8A4 (clase 2) a ocho vevs para fijar su mu.

## Qué cambió respecto a los criterios

- No se corrió el paso 3 (protón, fuerzas): es del punto concreto, no del techo.
- Se añadió la prueba de rango de F, que no estaba, y el certificado de D = 0.
- El programa entero de los choques de tres en tres quedó sin decidir en 300 s; se da por abierto antes de la hora fijada.

## Archivos

- `scripts/parity_ceiling_close.py`: paridades, clases, D = 0, órdenes. `parity_ceiling_table.py`: la tabla. `parity_ceiling_rank.py`: la prueba de F. `parity_ceiling_zero.py`: paseo auxiliar entre apoyos, de poco uso.
- `scripts/lean_m11.py`: una línea cambiada, para cuando ningún vector roto lleva hipercarga.
- `data/parity_ceiling.json`: todo lo anterior, con los dos nombres del apoyo de 42 campos.
- `scripts/parity_ceiling_vacuum.py` queda apartado: sorteaba coeficientes.

---

# Criterio del 24 de diciembre, escrito antes de calcular

Título de entonces: *Tres contenidos ligeros con paridad de materia: ¿pasa alguno todo a la vez?*

**Contenidos.** 0D0A9B9832EE (16 pares), 1DA63C5D8ADB (16) y, después, el 66 de los 78 (35 pares). BA989B046878 estaba en el encargo; la otra sesión lo está trabajando y pidió dejarlo (22:31), así que el 66 ocupa su sitio. Una torsión por contenido, la de la lista.

**Palabras.** *Vev*: valor de un campo neutro en el vacío. *Conjunto* S: campos neutros encendidos. *Orden k*: término con k vevs. *Paridad*: carácter de orden 2 con W neutro, igual para las tres familias, que prohíbe udd, QLd, LLe y L H_u.

**Lo que se pide a un mismo S:**

- **P.** Todos los vevs son pares bajo una paridad de materia.
- **G.** D = 0 con el término de Fayet-Iliopoulos y con *todos* los generadores ocultos; solo queda SU(3) x SU(2) x U(1)_Y.
- **M.** Todos los pares extra ganan masa. Se dice con cuántos vevs como mucho.
- **Y.** Matrices up, down y de leptones de rango 3 con el H_u y el H_d ligeros, contando la mezcla con los pares pesados.
- **T.** El H_u ligero es el de un acoplo cúbico Q u H_u que da una sola familia pesada.
- **mu.** Ese H_u no tiene término de masa a ningún orden; si no se puede, hasta qué orden.

**Paso 1, cotas para todos los S.** Se encienden todos los campos pares a la vez, varias componentes de un multiplete incluidas. Un S cualquiera es un caso particular, y el rango genérico solo puede bajar.
Lo que falte aquí falta en todos. Se da por separado: (a) el emparejamiento máximo de las entradas que permiten las reglas exactas hasta K vevs, que no usa coeficientes; (b) lo que se puede decir a todo orden con las cargas solas.
**Paso 2, un programa entero sobre todos los S** con P, G (sin las D de las raíces, que solo pueden empeorar), M, T y mu juntos; luego también Y.
**Paso 3, solo si algo sobrevive:** el mejor S, D = 0 exacto, F = 0 término a término, QQQL y uude directos y por intercambio de tripletes, y fuerzas con masas naturales (vevs en 1/raíz(alfa'), eps contado como cantidad elegida).
**Paso 4:** comparar el choque, si lo hay, con la regla de profundidades de `local-mu-nogo`.

**Veredictos.**
- *Imposible hasta K vevs*: las reglas exactas dejan un hueco con todo encendido, o el programa entero termina en «infeasible». Lo segundo es coma flotante y se dice.
- *Imposible a todo orden*: solo con argumento de cargas válido para cualquier número de vevs.
- *Abierto*: se acaba el tiempo, o hay S pero no se ha pasado el paso 3.
- *Vivo*: un S pasa los tres pasos.

K mínimo exigido: 6. Se intenta 8. Un par que falta a K vevs podría pesar con K + 1: se dirá.

**Controles.** 551D40AD725A: el H_u protegido es posible y con él la matriz up tiene rango 1 en los conjuntos de `local-wide-tests` @ c47517cf. B8CDD4279DA2: órdenes de masas y Yukawas de `local-protected-two` (d 7, Q 3; down 6, leptones 7 en la clase que sobrevive). Si un control falla, se para.

**Espectros.** Los de la lista. Se para si `local-wide-check-all` encuentra uno mal.

---

# Cambios del criterio, 26 de diciembre, escritos antes de seguir calculando

La otra sesión paró; sigo yo (Opus 5.6). IDs R7866 a R7875. M1 = 551D40AD725A, M2 = 0D0A9B9832EE, M3 = B565D9970A05, M11 = 5FFD60EB0115; el contenido 1DA63C5D8ADB se nombra con su código y el 66 es el de los 78.
Leído: secciones 200 a 236 de la nota, `coefficient-rule`, `su3-7-nine`, `lean-fine`, `mu-nogo` y su comprobación, `allorders-scan`, y los criterios de `generic-count` y `m2-redo` (en curso). Nada calculado, salvo la lista de paridades por clase de M2 y 1DA63.

**¿Merece la pena acabar?** Sí, en pequeño. Los vacíos de M2, M1, M4, M8 a M10 los llevan `m2-redo` y `generic-count`: aquí no se repiten. Lo que nadie ha dicho es el **techo**: qué deja como mucho una paridad de materia exacta, para cualquier vacío con ella.

**Qué cambia:**
1. *Ya no se sortean coeficientes ni se buscan puntos.* `parity_ceiling_vacuum.py` se aparta. Todo lo que se diga vale para coeficientes generales, y se marca dónde los ceros exactos conocidos podrían quitar algo.
2. *Los pares de más sin masa y los números elegidos no eliminan*; se cuentan.
3. *Antes de nada, los vectores rotos.* Los que llevan hipercarga deben poder pesar con D = 0 y paridad exacta, con las matrices del grupo oculto (la prueba que cambió a M11).
4. *D = 0 con todos los generadores ocultos*, incluidas las raíces.
5. *F = 0* se mira con dos preguntas sin coeficientes: el peso racional de `lean-fine` (si todo término de W pesa uno, F = 0 obliga a W = 0) y la cuenta de ecuaciones y direcciones de `su3-7-nine`.
6. El Higgs ligero se separa en tres: protegido por simetría exacta, protegido por un cero holomorfo, o solo retrasado (mu desde k vevs).

**Lo que se dará por contenido y clase de paridades**, con todos los campos pares encendidos (cota para cualquier vacío con esa paridad): pares sin masa hasta 8 vevs; rangos de up, down y leptones; primer orden de mu; prueba de F.
Luego, los choques de dos en dos y de tres en tres entre {pares pesados, H_u protegido, rangos 3, F = 0}: *teorema*, *imposible en estos contenidos* o *no excluido*. Si algo no se decide en una hora de programa entero, queda abierto y se dice.
