# build-lock3: una línea de orden tres que separa, divide y ata

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R18131 a R18139 y R18160 a R18162, solo propuestas.

**Qué se ha construido:** dieciséis cuerdas donde una sola línea de orden tres hace tres cosas: separa color y fuerza débil, deja 9 ÷ 3 = 3 familias y ata toda carga en tercios a una fuerza oculta SU(3).
**Qué predicción o elección cambia:** en ellas ninguna carga 1/3 o 2/3 puede verse *libre*, a ninguna energía. Pero las fuerzas siguen sin juntarse: fallan en 2,9 o más en lo mirado, y el margen era 0,5. Ninguna pasa a cuerda de trabajo.
**Qué es nuevo y qué es comprobación:** nuevos para nosotros son la regla de orden tres, que el candado sobreviva a los valores encendidos y la lista. Conocido: que una fuerza oculta puede atar cargas fraccionarias (lo cita build-noexo).

Un autor, sin lector, nivel árbol y un lazo. F = 0 no está mirado. Sin pytest ni Lean; `ruff` sí.

## Para el propietario, por pasos

**1. El problema.** La línea que separa color y fuerza débil crea estados con carga eléctrica en tercios. Nadie los ha visto. En M74 había 79 parejas sueltas así.

**2. La idea.** La misma línea puede romper a la vez una fuerza oculta. Si las dos roturas van sincronizadas, cada carga suelta lleva también una carga oculta. Entonces la fuerza oculta la encierra, como el color encierra un quark.

**3. La condición.** Con orden tres solo sirve una fuerza oculta E8, E7 o E6, y el giro tiene que haberla dejado entera. De las 604 cuerdas sin línea, y pidiendo nueve familias, queda *una*: (9,5), con E6. Es la misma madre de M74.

**4. Lo que hace la línea.** Corta E6 en tres fuerzas iguales, SU(3) × SU(3) × SU(3). Cada estado tiene en cada una un número que vale 0, 1 o 2: su *trialidad*. La regla exacta es

    carga suelta = (trialidad 1 + trialidad 2 + trialidad 3) ÷ 3, salvo enteros.

La he comprobado en todos los campos sin masa de las dieciséis cuerdas: ningún fallo.

**5. El precio es cero.** Ese corte no cambia las condiciones de la cuerda ni toca las familias. Todo diseño de (9,5) que deja E6 entera tiene un gemelo con candado.

**6. Una sorpresa.** Cuatro cuerdas que conté en el pase anterior ya lo llevaban sin que yo lo viera. Una de ellas es (49,29,5), la que menos fallaba.

**7. ¿Aguanta el candado cuando encendemos los campos neutros?** Sí. Muchos campos neutros mezclan los tres SU(3) entre sí. Al encenderlos no se rompe todo: queda *un* SU(3), el que gira los tres a la vez. Y ese lee justo la suma de las tres trialidades. El candado queda cerrado. En los cinco contenidos las cargas permiten que todos sus tripletes pesen. Al final quedan solo tres cosas: nuestras fuerzas, SO(8) y ese SU(3).

**8. Cómo de fuerte ata.** Poco. El SU(3) conjunto nace tres veces más débil que los demás. Se hace fuerte en algún punto entre 10⁻⁵ y 1 GeV, no a 10¹⁰. Los estados sueltos pesan muchísimo más. Dos de ellos quedarían unidos por una cuerda larga y floja que no puede romperse, porque no hay tripletes ligeros.

**9. Lo que no arregla.** Atar la carga no cambia cuánto pesa. Las parejas sueltas siguen contando en las fuerzas igual que antes, y las fuerzas no se juntan. Era el temor escrito a mano antes de contar, y se cumple.

**10. Decisión.** El candado queda como *herramienta gratis* de diseño. Las cuerdas de (9,5) que lo llevan quedan apartadas por las fuerzas. *(Corregido en build-six2: escribí también que ninguna paridad protegía el protón con el candado cerrado. Es falso para (49,29,5) y (16,47,5).)*

## A. A mano, escrito antes de contar

**1. La regla exacta.** Sea x la raíz visible que une color y fuerza débil. En el sector de a giros y b líneas, un estado tiene momento izquierdo p = l + aV + bW. Su carga eléctrica es entera, contando el color, si y solo si p·x es entero.

- Paso 1. Busco un vector c de la E8 oculta con p·x + p·c entero *siempre*. Hace falta V·(x + c) entero y W·(x + c) entero.
- Paso 2. Si la línea es la que separa, V·x es entero y W·x = ±1/3. Entonces **V·c es entero y W·c = ∓1/3**.
- Paso 3. Para que p·c se lea en el centro de la fuerza oculta H, c tiene que ser una suma de raíces de H *con coeficientes fraccionarios*. Si los coeficientes fueran enteros, W·c sería entero.

Conclusión: H tiene que caber en E8 dejando un hueco de índice tres. Dentro de E8 solo hay tres formas en que una línea de orden tres hace eso:

| Fuerza oculta antes de la línea | Después | Carga suelta |
|---|---|---|
| E8 | SU(9), o E6 × SU(3) | número de nueves ÷ 3, o trialidad |
| E7 | SU(6) × SU(3) | trialidad conjunta |
| E6 | SU(3) × SU(3) × SU(3) | suma de las tres trialidades ÷ 3 |

**2. Qué le pide a V.** Los vectores c con ese hueco incluyen raíces, y con las de H llenan toda la E8, E7 o E6. Como V es entero en todas, *V no puede romperla*: el giro debe dejar entera la E8, E7 o E6 oculta. Es una condición sobre la cuerda sin línea. `symbolic`; la lista de huecos es la clasificación conocida de subgrupos de rango máximo (`literature`, de memoria, sin abrir referencia).

**3. Qué cuerdas sin línea lo cumplen.** Tres familias con una línea piden nueve sin ella. De las 604 cuerdas de build-turn123 (`numerical`):

| E8 oculta tras V | Familias que aparecen |
|---|---|
| E8 entera | 0, en las 30 |
| E7 entera | 6, 12, 24 |
| E6 entera | 0, 3, 6, 9, 12 |

*SU(9) cae aquí, y no por la suma de cuadrados.* Con E8 oculta entera no hay ninguna familia en esta red. Las madres SO(10) y E6 con nueve familias tienen SU(7) oculta: tampoco sirven. Una de las SU(5), (9,16), ya trae SU(9), pero hecha por V: entonces V·c = ±1/3 y la regla falla. **Queda una sola: (9,5), con E6 entera. Es la madre de M74.**

**4. La suma de cuadrados.** Cortar E6 en tres SU(3) añade a W un vector ortogonal a todo lo demás, de norma 2/3. La línea pide W² = 0 módulo 2/3 y V·W = 0 módulo 1/6. Ese trozo suma cero en las dos. **El candado es gratis:** toda línea de (9,5) que deja E6 entera tiene una gemela con candado. `symbolic`. (Para SU(9) la norma sería 8/9 y también se podría completar.)

**5. ¿Sobreviven las tres familias?** Sí. Los sectores con línea llevan toda la carga fraccionaria, así que las familias salen todas de b = 0. Allí el trozo nuevo de W solo se nota en lo que lleva carga de E6. Las familias de (9,5) son singletes de E6. Quedan iguales las familias, los Higgs y el top. `symbolic`, dado que sean singletes.

**6. Qué gana y qué paga cada estado suelto.** En b distinto de cero la parte oculta tiene norma 2/3 como mínimo: un triplete. Queda 4/3 para lo visible, y antes quedaba 2. Hay menos clases de estados sueltos, pero cada uno viene por triplicado.

**7. Qué hace la fuerza oculta.** Cada SU(3) tiene C = 3 y b = 9 menos sus parejas de tripletes. Con toda su materia pesada y 1/α = 24 a 5·10¹⁷ GeV:

- SU(3): 5·10¹⁷ · e^(−2π·24/9) ≈ 3·10¹⁰ GeV.
- SO(8): 5·10¹⁷ · e^(−2π·24/18) ≈ 10¹⁴ GeV.

La energía va con el cubo: la de SU(3) es unas 10⁻¹¹ de la de SO(8). *No compite con el freno.* `heuristic`. **Corregido en C.2:** los tres SU(3) no pueden quedar por separado; queda uno solo, el conjunto, y ata mucho más abajo. Con SU(9) habría sido al revés.

**8. El límite del mecanismo.** Con nueve parejas de tripletes sin masa, b = 0 y SU(3) *no* encierra nada. El candado necesita que la mayoría pese antes. Y para las fuerzas, una pareja suelta que solo pesara 3·10¹⁰ GeV sería peor que en M74, no mejor. Así que **el candado quita la prohibición experimental, no el fallo de las fuerzas.** Ese hay que contarlo otra vez.

**9. Qué la mata, dicho antes de contar.**

- a. Ninguna línea de tres familias deja E6 entera en su versión sin candado.
- b. Algo desparejado fuera de lo oculto, o un compuesto ligero con carga.
- c. Dos tops iguales, o ninguno.
- d. En algún SU(3) quedan nueve parejas o más sin masa: no hay encierro.
- e. Las fuerzas fallan en más de 1 en la cuenta estricta. El margen que daría por bueno es 0,5.

## B. La lista

`numerical`, `scripts/build_lock3.py classes, lines, rules, tops`. Lista completa de líneas de (9,5): 105 × 60 × 9 clases.

| Paso | Con candado | Con E6 entera |
|---|---:|---:|
| Líneas que cierran | 351 | 1053 |
| Cuerdas con tres familias de cada clase | 16 | 64 |
| SO(8) sin demasiada materia, D = 0 y nada desparejado | 14 | no mirado |

De los 68 lugares con E6 entera, en 48 separa solo la línea. Los 48 conservan las familias al añadir el corte. En los otros 20 también separa el giro. La regla de A pide que no lo haga, y ahí las familias cambian.

Los catorce son cinco contenidos:

| Contenido | Campos | Q u H por Higgs | Parejas de más | u d d a primer orden |
|---|---:|---|---:|---:|
| (49,29,5) y tres más | 522 | 1, 1, 1 | 126 | 4 |
| (16,47,5) y tres más | 522 | 1, 1, 1 | 124 | 4 |
| (75,29,8) y (77,47,4) | 612 | 1, 2 | 161 | 12 |
| (51,29,4) y (37,47,8) | 624 | 2: dos tops iguales | 163 | 0 |
| (37,29,4) y (51,47,8) | 588 | 2: dos tops iguales | 141 | 4 |

*Dos de los SU(3) crecen.* En los sectores de la línea aparecen bosones nuevos, y esos SU(3) pasan a SU(4) o SU(5). Los bosones nuevos llevan carga en tercios y también trialidad: cumplen la regla. Todos ganan masa con los campos encendidos. `numerical`

## C. El candado con los campos encendidos

**1. Por qué queda uno.** Los neutros que llevan carga oculta son dobles tripletes, (3, 3̄, 1) y sus vueltas. Un valor igual en las tres componentes iguales, la matriz unidad, gira igual por los dos lados. Cada SU(3) ve una suma igual en sus tres colores, así que D = 0 para él. Queda el SU(3) que mueve los tres a la vez. `symbolic`

**2. Por qué no quedan los tres.** En (49,29,5), si solo enciendo neutros sin carga de E6, quedan 6, 12 y 12 parejas de tripletes sin masa posible. Con nueve o más no hay encierro. Las fuerzas fallan entonces en 7,5. `numerical`

**3. El recuento, con mi regla del momento derecho.** `numerical`; masas `heuristic`: M·xⁿ, con x hasta 0,3 y M = 5·10¹⁷ GeV.

| Cuerda | Neutros encendidos | Tripletes con masa posible | Fallo estricto | Fallo apagando campos |
|---|---:|---:|---:|---:|
| (49,29,5) | 47 | 51 de 51 | 4,0 | 2,9 |
| (16,47,5) | 47 | 51 de 51 | 3,7 | **2,9** |
| (75,29,8) | 39 | 64 de 64 | 3,4 | 3,4 |
| (51,29,4) | 47 | 66 de 66 | 4,4 | no mirado |
| (37,29,4) | 47 | 61 de 61 | 4,3 | no mirado |

La última columna cuenta hasta cuatro campos; la búsqueda, para ir más rápida, contaba hasta tres (daba 2,7 para (16,47,5)). Apagar campos uno a uno no es una búsqueda completa. La cota con las masas de color y débil libres da cero desde x = 0,1 en cuatro de las cinco y desde 0,13 en (75,29,8): el fallo no está demostrado para todo vacío, solo para los mirados.

Los octetos del SU(3) conjunto en (49,29,5), (16,47,5) y (75,29,8): cinco, dos se los comen los bosones y los demás pueden pesar.

**4. Dónde ata.** `heuristic`, un lazo. Al romperse tres fuerzas en una, 1/α se suma: 3 × 22 = 66 en la cuerda. Con b = 9 hasta las supercompañeras y 11 después:

- Sin contar tripletes: 0,8 GeV.
- Con los tripletes de (16,47,5) a x = 0,3: 10⁻⁵ GeV.

Con 1/α = 18 en la cuerda sube a 10³ y 0,02 GeV. SO(8) manda en el freno en todos los casos.

## D. El protón

**Corrección (build-six2).** Las cuentas de esta sección exigen que *todos* los Q y u sean impares. Basta con las tres familias netas. Con esa condición, (49,29,5) y (16,47,5) sí tienen paridad exacta: 24 neutros pares, D = 0, los 51 tripletes con masa y ninguna pareja nuestra sin ella. Las fuerzas fallan en 4,1 y 3,7. (75,29,8) no cambia. `numerical`, orden `wide`.

`numerical`, `proton` y `parity`.

- *(49,29,5) y (16,47,5):* de las 4096 reglas de signos con Q y u impares y un Higgs del top par, ninguna deja tres d, tres L y tres e impares. Hay u d d y Q L d a primer orden. En (16,47,5) aparece además u u d e sin ningún campo neutro, y en (49,29,5) Q Q Q L.
- *(75,29,8):* sí hay reglas buenas, 4096 de 16 384. Dieciséis de sus conjuntos pares permiten D = 0 con el candado. En el mejor quedan cinco fuerzas U(1) de más, 28 de los 64 tripletes sin masa y las fuerzas fallan en 5,7. Con 28 sin masa SU(3) no encierra. *O paridad, o candado cerrado.*

No he buscado paridades en los dos contenidos con dos tops iguales. Tampoco he mirado qué H_d va con el top: las fuerzas fallan antes.

## E. Condiciones escritas antes

- a. Línea con tres familias: *existe*, 16.
- b. Nada desparejado: *sí*, en 14. Compuestos ligeros con carga: *no*, porque todo triplete puede pesar.
- c. Un top: *sí* en (49,29,5) y (16,47,5); dudoso en (75,29,8); no en los otros dos.
- d. Encierro: *sí* con el SU(3) conjunto; no con los tres por separado.
- e. Fuerzas: **falla**, 2,9 frente a 1. No doy etiqueta M.

*Corrección mía.* A mano estimé que SU(3) ataría a 3·10¹⁰ GeV. Valía para tres SU(3) separados, y esos no quedan.

## Límites

- Un giro, una red izquierda y nuestras fuerzas en el primer E8. La regla de A vale para otras redes; la lista no.
- «Puede pesar» es una condición sobre cargas, sectores y momento derecho. El coeficiente no está calculado.
- D = 0 está resuelto en las cargas de Cartan. Para los SU(4) y SU(5) ocultos no he comprobado las componentes no diagonales.
- F = 0: sin mirar.
- El encierro de SU(3) puro se supone, como en el color.

## Títulos propuestos

- R18131. For an order-three line that separates the forces, the fractional charge is a hidden centre charge at every mass if and only if a hidden vector c has V.c whole and W.c = -W.x mod 1; the turn must leave a hidden E8, E7 or E6 whole. *symbolic*
- R18132. With the turn (1,2,3)/6 on E8 + E8 + D4 + A2 and D4 whole, none of the 30 strings with a whole hidden E8 has a net family, and only the class (9,5) has nine families and a whole hidden E8, E7 or E6. *numerical*
- R18133. The piece of the line that cuts E6 to SU(3)^3 has norm 2/3 and is free: level matching and the families do not change when the line alone separates the forces. *symbolic, checked in 48 places*
- R18134. (9,5) has 16 locked strings with three families; fractional charge = sum of the three trialities / 3 on every massless field. *numerical*
- R18135. Neutral bifundamentals leave the joint SU(3), whose triality is the same sum: the lock survives. *symbolic*
- R18136. In the five contents the group left is ours x SO(8) x SU(3), and charges allow a mass for every triplet. *numerical*
- R18137. The joint SU(3) is at level three and binds between 1e-5 and 1 GeV for 1/alpha = 22. *heuristic*
- R18138. With the lock kept the forces miss by 3.4 to 4.4, and by 2.9 at best after switching fields off. *numerical, heuristic masses*
- R18139. *Withdrawn as a statement on parity:* (49,29,5) and (16,47,5) have no sign rule with every Q and u odd; they do have an exact matter parity (R18172). *numerical*
- R18160. In (75,29,8) every parity with D = 0 and the lock leaves at least 28 of 64 triplets massless. *numerical*

R18161 a R18169 quedan libres.

## Siguiente paso exacto

Usar la condición de A.2 como filtro *antes* de poner líneas. En las 227 cuerdas sin línea del giro (1,1,2)/6 en E8 × E8 × E6, quedarse con las que tienen nueve familias y E8, E7 o E6 oculta entera. Son segundos. Con E8 entera saldría SU(9), que nace a nivel uno y ata muy arriba. Se sigue solo si, además, las parejas sueltas quedan en 20 o menos: es lo que pide la cuenta de las fuerzas, no el candado.

Archivos: `scripts/build_lock3.py`, salida en `data/build_lock3.txt`.

— opus-5.5-high (Opus 5.6)
