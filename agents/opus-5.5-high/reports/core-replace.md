**Decisión en 4D que cambia: la ley deja de enunciarse con «Cero». D = 4 se deduce igual con otras frases, y esas sí las cumplen M30, M43 y M51.**

> **Nota del 30 de diciembre de 2026, integración 72.** En la sección 3, la frase Fase se puede debilitar a «la operación no mueve las clases de la red derecha» (R12210). «Ninguna dirección interna tiene tamaño libre» no la sustituye: hay un control con D = 6 (R12209, `core-sizes`).

# core-replace: la misma cadena para las cuerdas que se parecen a nuestro mundo

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11600 a R11612, solo propuestas. Rama `opus-5.5-high/core-replace`. Un autor, sin revisar, a nivel árbol. Programa: [core_replace.py](../scripts/core_replace.py), medio minuto; salida en [core_replace.txt](../data/core_replace.txt).

## 1. En una página

**El problema.** `core-chain` deduce D = 4 de cinco frases. La quinta, **Cero**, dice que ninguna cuerda girada empieza bajo cero por el lado de las cargas. No tiene causa en el tercer paso. Y las cuerdas con tres familias y buena hipercarga la incumplen: de los 684 desplazamientos distintos guardados con tres familias y giro solo a la derecha, **ninguno** la cumple.

**Qué ocupa su lugar.** Dos frases sobre cómo actúa la operación:

- **Carga.** El giro del lado derecho conserva una carga supersimétrica de cada una de las dos clases que hay.
- **Fase.** A la izquierda la operación no mueve ninguna carga. Solo multiplica cada estado por una fase que depende de su carga, como hace una rotación de las propias fuerzas de la cuerda.

Con ellas, la pregunta es qué órdenes puede tener el giro, y cuántas direcciones deja quietas:

1. **Orden 2.** Solo cabe girar dos planos. Quedan 8 − 4 = 4 direcciones quietas. D = 4 + 2 = 6.
2. **Orden 3.** Se pueden girar dos planos o tres. D = 6 o D = 4.
3. **Orden 4.** Igual: D = 6 o D = 4.
4. **Orden 5.** No cabe ninguno.
5. **Orden 6 = 2 × 3.** Girar dos planos deja de ser posible. Hay que girar tres. Quedan 8 − 6 = 2 direcciones. **D = 2 + 2 = 4, y nada más.**

El 2 solo permite D = 6. El 3 solo también. **Juntos obligan a D = 4.** El 2 × 3 es el primer orden que lo hace. También obligan el 7, el 8 y el 12. *Demostrado a mano y listado por código.*

**Por qué cae D = 6 con el 2 × 3.** El lado derecho lleva sus momentos en una red. Si las cargas no se mueven, el número de clases de esa red divide a un entero que fija el giro. Para dos planos girados 1/6 ese entero es 1. Haría falta una red par de cuatro dimensiones con una sola clase, y no existe: solo las hay en 8, 16, 24… Para (1, 1, 2)/6 el entero es 3, y la red existe: es la de E6.

**Qué se gana y qué se pierde.**

| | Versión A, con Cero | Versión B, con Carga y Fase |
|---|---|---|
| D = 4 deducido sin mirar la materia | sí | sí |
| La cumplen M30, M43 y M51 | no | **sí** |
| Hipercarga más baja vista con tres familias | 17/3 | **1,38** |
| Materia distinta de antimateria | se deduce | solo se permite |
| El 2 × 3 | llena el sitio: 2 × 12 = 24 | **se impone** |

**Qué debería oír el propietario como la ley de hoy: la versión B.** Los pasos 1 y 2 no cambian. El tercero se dice así: *una sola operación que une el 2 y el 3 gira el lado derecho y pone fases a las cargas; entonces solo queda sitio para un plano de espacio.*

**Lo primero que falla en B.** El 3 no se deduce: se pone el 2 × 3 y sale el 4. Y el 24 ÷ 12 = 2 deja de ser el motivo. Que M30, M43 y M51 cumplan B no es un acierto de B, porque se construyeron con ese giro. Lo que B gana es no contradecirlas.

## 2. El balance, clase por clase

La regla es de `core-share`:

        suma de (maneras × profundidad) = espacio + ceros

Con orden 2 × 3 y D = 4, el espacio gasta 2 × 12 ÷ 24 = 1. La cuerda sin girar aporta 1 × 1 = 1.

| Cuerda | k_Y | g: 6 × | g²: 3 × | g³: 2 × | Suma | Espacio | Ceros |
|---|---|---|---|---|---|---|---|
| **M30** | 3 | 6 × 1/3 = 2 | 3 × 1/3 = 1 | 0 | 1 + 2 + 1 = **4** | 1 | **3** |
| **M43** | 5/3 | 6 × 1/2 = 3 | 3 × 1/3 = 1 | 0 | 1 + 3 + 1 = **5** | 1 | **4** |
| **M51** | 5/3 | 6 × 1/2 = 3 | 3 × 1/3 = 1 | 2 × 1/2 = 1 | 1 + 3 + 1 + 1 = **6** | 1 | **5** |
| M44 | 5/3 | 3 | 0 | 0 | 4 | 1 | 3 |
| M33 | 5/3 | 1 | 1 | 0 | 3 | 1 | 2 |
| M36, M37, M38 | 5/3 | 2 | 1 | 0 | 4 | 1 | 3 |
| M46, M47 | 3/2 | 2 | 0 | 0 | 3 | 1 | 2 |
| exp(2πiY), M48 | –; 17/3 | 1 | 1 | 1 | 4 | 1 | 3 |

*Fracciones exactas. He comprobado que el nivel más bajo sobrevive a las fases de la operación.* M30 tiene k_Y = 3, no 5/3 como decía el encargo.

**Una lectura sencilla.** Todos los sumandos son enteros. Cada clase girada baja un número entero de peldaños: de 1/6 en g, de 1/3 en g² y de 1/2 en g³. Llamo n al total de peldaños bajo cero. El balance queda así:

        D − 2 = 2 × (1 + n − ceros)

- D = 4 quiere decir n = ceros. En M30 son 3 y 3; en M43, 4 y 4; en M51, 5 y 5.
- D = 6 quiere decir n = ceros + 1.
- Cero es el caso n = 0.

Por eso **el balance no puede dar la frase que falta**. La generalización natural, «cada peldaño bajo cero se paga con un cero», es D = 4 escrito de otra forma.

**Las cuerdas guardadas.** Los 684 desplazamientos tienen n entre 1 y 6. El caso más frecuente es n = 3. Solo cuatro tienen n = 1, uno en cada una de las redes D4⁵, A5⁴, A2¹¹ y A4⁵. Tres de ellas tienen k_Y entre 1,54 y 1,63. Son las que más se acercan a Cero.

## 3. Las frases candidatas

| Candidata | ¿Quita D = 8 y 6? | ¿La cumplen las de tres familias? | ¿Qué es? |
|---|---|---|---|
| **Carga + materia distinta de antimateria** | 8 por Carga; 6 y 10 por el dato | sí, cuando el giro conserva Carga. La segunda parte es casi lo mismo que tener familias | la primera, impuesta; la segunda, **observada** |
| **Carga + Fase + orden 2 × 3** | 8 por Carga; 6 por la red | M30, M43, M51: sí. M1 y 610: no, su izquierda gira | impuestas; ningún dato a favor ni en contra |
| Cada clase da su parte: profundidad 1/(orden) | **no**: caben hasta 8 direcciones, D = 10 | solo 3 de 684. M30, M43 y M51, no | puesta para encajar |
| Ninguna | **no**: hay cuerdas de D = 6 con el signo y el tercio (R11484) | – | – |

**La primera** es la de `core-two` (R10729). Funciona con cualquier giro y con M1 o 610. Pero usa un hecho medido en cuatro dimensiones. Encaja con D = 4 y no lo explica. Tampoco habla del 2 ni del 3: el orden 3 también le sirve.

**La tercera, a mano.** Las clases son cuatro y cada una aporta maneras × 1/(orden) = 1. La suma es 4. Entonces (D − 2) × 12 ÷ 24 ≤ 4, y D − 2 ≤ 8. En el paso 2 daría hasta 16. No sirve.

**La segunda** es la que recomiendo, con la primera como comprobación independiente. *Las dos quitan D = 6 por motivos que no tienen nada que ver:* una por la red del lado derecho, otra porque en D = 6 la antipartícula tiene la misma mano.

### La demostración de B

Frases: **Espín** (supercuerda a la derecha), **Una** (una sola operación), **Todo gira** (lo quieto a la derecha es espacio), **Carga**, **Fase** y **2 × 3** (el giro derecho tiene orden 6).

1. Carga deja los giros (0, a, b, a + b). Las direcciones quietas son 8, 4 o 2, nunca 6 ni 0 (`core-two`, R10722 y R10723). **Fuera D = 8 y D = 2.**
2. Con 8 quietas no hay giro. El orden no es 6. **Fuera D = 10.**
3. Con 4 quietas el giro es (0, 0, a, a). De orden 6 solo hay uno, a = 1/6.
4. Sea N la red de momentos puramente derechos, de rango 4 y par. Por Fase, el giro no mueve la izquierda. Entonces 1 − g lleva la red dual N* dentro de N, y el número de clases de N divide a det(1 − g).
5. Para (1/6, 1/6), det(1 − g) = 1 × 1 = 1. N sería par y de una sola clase, con rango 4. Esas redes piden rango múltiplo de 8. **Fuera D = 6.**
6. Con 2 quietas, (1, 1, 2)/6 da 3 y cabe en E6. **Queda D = 4**, y hay ejemplos: M30, M43 y M51. ∎

Los pasos 4 y 5 ya estaban en `core-complete` (sección 5). Lo que añado es juntarlos con Carga, sin fijar los ángulos ni usar el vacío, y comparar todos los órdenes:

| Orden | D = 6 | D = 4 |
|---|---|---|
| 2 | sí | – |
| 3 | sí | (1, 1, 1)/3 |
| 4 | sí | (1, 1, 2)/4 |
| **6** | cabe el giro, **no la red** | (1, 1, 2)/6 y (1, 2, 3)/6 |
| 7 | – | (1, 2, 4)/7 |
| 8 | – | dos |
| 12 | – | dos |

*La lista de giros es completa hasta orden 30, que es más de lo que admite el rango 6.* El «sí» en orden 3 tiene cuerda explícita (R11080). En 2 y 4 digo que cabe la red D4, con giros de su grupo de Weyl. No he construido esas cuerdas.

**Qué hace cada frase si se quita.**

| Se quita | Qué vuelve |
|---|---|
| Fase | D = 6: la cuerda sobre T⁴/Z₆, donde el giro mueve también las cargas |
| 2 × 3 | D = 6 con orden 2, 3 o 4 |
| Carga | D = 6 con (1, 3)/6, que cabe en D4. *No he mirado si tiene taquión* |
| Todo gira | la misma cuerda enrollada, con D menor |

**Qué dice Fase en física.** Las 22 cargas independientes de la izquierda siguen siendo fuerzas. La operación podría hacerse poco a poco, girando con las fuerzas de la propia cuerda. El giro de 1/6 en dos planos no se puede hacer así: cambia unas clases de carga por otras. Se conocen 4 cargas independientes: dos del color, una débil y la hipercarga. Las demás tendrían que romperse después.

**Sobre la supersimetría.** Carga habla del giro, no del mundo. Un signo aparte puede quitar los supercompañeros después, y D no cambia. M27 es un ejemplo con tres familias y k_Y = 5/3, aunque está apartada por otras razones y usa dos operaciones, así que incumple Una.

## 4. ¿Se sigue el 3?

**No.** En la versión A quedaban 12 ÷ 3 = 4 maneras y 1 + p ≤ 4 daba p = 3. Esa cuenta usa el techo, y el techo usa Cero. Sin Cero:

1. **Se pierde** la deducción del 3, el «llena el sitio» 2 × 12 = 24 y el contenido fijo de 84 fuerzas.
2. **Se pierde** deducir que la materia se distingue de la antimateria. B lo permite. En M30, M43 y M51 se cumple porque se ve en su espectro.
3. **Se pierde** deducir que no hay supersimetría en el espacio.
4. **Se gana** un papel para el 3: sin él, el 2 solo deja D = 6 o, con orden 4, no decide.

**¿Y la fórmula del tercer paso?** (1/6) ÷ (1/24 + 1/48 + 1/72 + 1/144) = 2 sigue siendo exacta para el giro (1, 1, 2)/6 a la derecha. Pero en B es una descripción, no el motivo. El otro giro de orden 6, (1, 2, 3)/6, da también D = 4 y su vacío es 0, no −1/6. Además, ese vacío derecho depende de la forma de escribir la cuerda (`core-check`).

## 5. Las dos versiones de la ley

| | A (`core-chain`) | B (esta) |
|---|---|---|
| **Impuesto** | Espín, Una, Todo gira, Peldaño, Cero | Espín, Una, Todo gira, Carga, Fase, 2 × 3 |
| **Deducido** | D = 4; planos iguales; materia con mano; sin supersimetría | D = 4; a la derecha, (1, 1, 2)/6 o (1, 2, 3)/6; 22 cargas independientes |
| **Observado y usado** | hay espacio; materia distinta de antimateria, para quitar el 10; un número impar de copias, para el 3 | hay espacio |
| **Coincide con lo observado** | D = 4; materia con mano | D = 4; hay cuerdas con tres familias, k_Y entre 1,38 y 5/3 y un quark up pesado |
| **Falla** | k_Y = 17/3 en las cuerdas miradas; energía de vacío grande | no explica el 2 × 3; no garantiza familias; sobran cargas y materia |
| **Contraejemplo a que sea obligatoria** | M30, M43, M51 | M1 y 610 (la izquierda gira); M20 y M21 (orden 3); M50 y M52 (sin Carga): son D = 4 |

**A supone una frase menos y predice más. B no choca con las cuerdas parecidas a nuestro mundo.** Recomiendo B como enunciado de hoy, y dejar A como caso más estricto. **No se excluyen del todo:** la sección 6 da dos cuerdas que cumplen B y también Cero.

**Ninguna de las dos es una ley de la naturaleza demostrada.** Son condiciones bajo las que D = 4 es la única salida.

## 6. Corrección: girar solo la derecha no impide Cero

`core-rank` dice que en el tercer paso una cuerda que solo gira a la derecha «no llega nunca al techo», y `core-least` que M30, M51 y su clase no pueden por fuerza. **Como frase sobre la clase es falsa.**

1. En el punto E6 del toro, el giro izquierdo (1, 1, 2)/6 es una rotación de las propias fuerzas. Se puede escribir como desplazamiento.
2. Entonces la cuerda gira solo a la derecha y tiene rango 22.
3. Con dos parejas de elementos de E8 × E8, las tres clases giradas empiezan en cero o más. Tienen 100 fuerzas: las 88 conocidas de esa clase y 12 del toro.

*Calculado con el programa de la sección 2. Coincide con las listas de `core-rank`, donde el giro (7, 1, 2)/6, con los mismos lados izquierdos, tiene justo dos parejas en el techo.* Los elementos de un ejemplo están en la salida.

La fórmula de `core-least` sigue bien: fuerzas = 18 + lo que añaden los estados bajo cero. El fallo está en el paso siguiente. Esos estados pueden estar **todos en la clase sin girar**, donde llevan además un momento derecho. Los dos informes avisaban de esa posibilidad y luego enunciaron más de lo probado.

**Consecuencia.** La pregunta de `core-chain`, «¿hay una cuerda con Cero, tres familias y k_Y ≤ 5/3?», no está cerrada para el giro a la derecha. En las 684 guardadas la respuesta es no. Esa lista se filtró antes por otras razones, así que no es completa.

## 7. Impuesto, observado, deducido

| Paso | Impuesto | Observado | Deducido | Contraejemplo |
|---|---|---|---|---|
| 1. 24 ÷ 1 = 24 | cuerda bosónica | – | D = 26 | – |
| 2. 24 ÷ (1 + 2) = 8 | supercuerda a la derecha | electrones | D = 10 | – |
| 3. 8 − 6 = 2 | Una, Todo gira, Carga, Fase, 2 × 3 | hay espacio | **D = 4** | sin Fase, T⁴/Z₆ en D = 6; sin el 2 × 3, la cuerda de R11080 en D = 6 |
| Comprobación aparte | Espín y Carga | materia distinta de antimateria | D = 4 otra vez | – |

## 8. Correcciones y límites

- **Al encargo:** M30 tiene k_Y = 3. Y la suma de profundidades de las cuerdas con tres familias empieza en 2, no en 4.
- **A `core-rank`, sección 2.2, y `core-least`, sección 4:** lo dicho en la sección 6. R11462 y R11427 son correctos leídos al pie de la letra («algún estado»). Hay que añadirles «puede estar en la clase sin girar, y entonces se llega al techo».
- **A `core-chain`:** M51 no necesita dos operaciones. Su desplazamiento extra h, que solo toca la izquierda, equivale a cambiar la red de partida. Así cumple Una.
- La exclusión de D = 6 es de `core-complete`; las 8, 4 o 2 direcciones, de `core-two`. No las he rehecho enteras. He repetido el argumento de la red y la lista de giros.
- Fase se refiere a una forma de escribir la cuerda. Lo que no depende de ella: existe un punto y una escritura en que la izquierda no gira.
- B no dice por qué el espacio es grande, ni da masas, ni energía de vacío.
- Las 57 cuerdas de tres familias de `core-families` también incumplen Cero. Ahí he usado las energías guardadas, sin comprobar que el nivel sobreviva.
- No he buscado en la literatura si el enunciado B está escrito. No lo presento como nuevo.
- Ejecutado: `core_replace.py` entero y `ruff` sobre ese archivo. Ni pytest ni Lean. Ninguna lista nueva de modelos. La sección 6 recorre las parejas de E8 × E8 con un único desplazamiento de E6, y solo como control.

## 9. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11600 | Left balance by class: M30 1+2+1+0 = 4, M43 1+3+1+0 = 5, M51 1+3+1+1 = 6; space 1; zeros 3, 4, 5 | numerical, exact levels, survival of the lowest level checked |
| R11601 | Order 2 x 3: D - 2 = 2 (1 + n - zeros), n = whole number of steps below zero (1/6, 1/3, 1/2 in g, g^2, g^3); D = 4 is n = zeros, so the balance cannot supply the missing condition | symbolic, from R11381 |
| R11602 | None of the 684 stored shifts with three families and the right-only turn (1,1,2)/6 has every turned class at zero or above; four have a single step below | numerical, stored lists, not complete |
| R11603 | 'Every class starts at -1/(its order)' leaves room for eight directions at order 2 x 3 and is obeyed by 3 of those 684, not by M30, M43 or M51 | symbolic and numerical |
| R11604 | Superstring on the right, one operation, still right directions are space, one right supercharge of each kind kept, left side only multiplied by phases, right order 6: D = 4 is the only case | symbolic; uses R10722, R10723 and the lattice argument of core-complete |
| R11605 | Under those sentences without the order: 2 gives D = 6; 3 and 4 give D = 6 or 4; 5 nothing; 6, 7, 8, 12 give D = 4 only; 2 x 3 is the first that leaves only D = 4 | symbolic for the exclusions; turns listed to order 30; for orders 2 and 4 in D = 6 only the lattice is shown |
| R11606 | M30, M43 and M51 obey R11604 by construction; M1 and 610 break the phase sentence, M20 and M21 the order, M50 and M52 the supercharge | verdict |
| R11607 | Without 'nothing turned below zero' the 3 is not deduced, nor chirality, nor the absence of supersymmetry | verdict |
| R11608 | D = 6 falls twice for unrelated reasons: no even unimodular lattice of rank 4, and equal handedness of particle and antiparticle | symbolic, joins R11604 and R10729 |
| R11609 | SCOPE of R11427 and R11462: two strings on E8 x E8 x E6 whose operation turns only the right side by (1,1,2)/6 have all turned classes at zero or above, rank 22 and 100 forces; the states below zero sit in the unturned class | numerical, exact levels |
| R11610 | The shift h of M51 is a change of the starting lattice, so M51 is a string with one operation | symbolic |
| R11611 | The third-step formula with -1/6 describes (1,1,2)/6 on the right; (1,2,3)/6 also gives D = 4 with vacuum 0, so in R11604 the formula is not the cause | symbolic |
| R11612 | Recommended statement of the law today: R11604, with R10729 as an independent check and R11480 as the stricter case | verdict |

R11613 a R11619 quedan libres.

**Mapa.** M30, M43, M51: sin cambio de estado; cumplen la versión B. M50, M52: **laboratorio**, sin cambio; son de la versión A.

**Siguiente paso.** Pasar la función `depths` de este programa por las listas completas de desplazamientos con giro (1, 1, 2)/6 a la derecha (`sixth-susy`, 2592 con tres familias, y `sixth-lattices`), no solo por las filtradas. Cuesta unas centésimas de segundo por cuerda. Si alguna cumple Cero con k_Y ≤ 5/3, A y B se juntan en una sola ley. Si no hay ninguna, Cero se retira del enunciado de forma definitiva para esta clase.

## Nota al integrar (30 de diciembre, integración 66)

- Se ha repetido `core_replace.py` entero: misma salida. La lista de giros y sus determinantes se han rehecho aparte en la prueba.
- **Corrección (`core-depths`, R11630).** Las cuatro cuerdas «a un peldaño de Cero» están a dos: dos estados de signo opuesto se tapaban en el balance. R11602 se ha registrado con el título corregido.
- **Ampliación (R11622, R11623).** En E8 × E8 × E6 hay 12 cuerdas con nada girado bajo cero, no dos. Y hay tres con tres familias en N(E6⁴) − A2.
- «Hipercarga más baja vista con tres familias, 17/3» en la versión A era con cargas enteras: con cargas 1/2 sueltas es 5/3 (R11543).
- El orden de la frase «2 × 3» es el del giro derecho (R11621).

## Nota al integrar (30 de diciembre, integración 67)

- «2 × 3» puede cambiarse por «dos primos distintos» (`core-steps`, R11741).
- **CORRECCIÓN (R11746).** El orden 12 tiene un solo giro con D = 4 a la derecha, (1, 4, 5)/12. El otro, (1, 5, 6)/12, falla en su segunda potencia. La conclusión no cambia.
- La recomendación R11612 queda sustituida por R11791.
