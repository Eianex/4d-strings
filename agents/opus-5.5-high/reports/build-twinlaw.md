**Qué se ha construido:** el operador de los gemelos, G = E_X · S, y lo que deja en la masa de un lazo del Higgs y de los escalares con color.
**Qué cambia:** *el Higgs ligero de la 73 es una frase de nivel árbol.* El lazo del top se cancela, y el de las fuerzas también, pero queda un resto del tamaño normal. Y las 75 cuerdas de orden seis con una familia por plano quedan fuera por el color: en todas, algún escalar con color sale negativo.
**Nuevo:** la cancelación del top con escalares de color, y una regla de suma exacta en las 75: m²(H) + m²(Q) + m²(u) = 0. **Comprobación:** el reparto de las 12 unidades de build-dtsplit, que aquí queda en 4 deducidas y 8 contadas.

# build-twinlaw: ¿qué obliga la ley de los gemelos en los acoplos y en la masa del Higgs?

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18568 a R18578 y R18650 a R18659, solo propuestas. Un autor, sin lector. Código: `scripts/build_twinlaw.py`. Datos: `data/build_twinlaw.txt`. *La parte A se subió antes de contar (8781911a) y queda sin tocar. Su apuesta A8 era falsa a medias: sección 3.*

## Para el propietario, por pasos

**Paso 1. La pregunta.** En la cuerda 73 aparece un Higgs ligero sin elegirlo. ¿Algo lo mantiene ligero, o las vibraciones del vacío lo hacen pesado?

**Paso 2. El gemelo.** Cada escalar con color o con fuerza débil tiene un fermión gemelo, con color y fuerza débil cambiados. El operador que pasa de uno a otro tiene dos partes:

- una cambia fuerza débil por color;
- la otra cambia bosón por fermión.

La operación de la cuerda cambia el signo de cada parte. El de las dos juntas, no: (−1) × (−1) = +1.

**Paso 3. Qué iguala.** A primer orden, los acoplos de los gemelos son iguales. El número que da masa al top es el mismo que une el quark, el escalar Q y el gemelo del Higgs.

**Paso 4. Qué no es.** No es una simetría completa. Es el producto de dos simetrías que por separado están rotas. Con un lazo, entran partículas sin gemelo y la igualdad se pierde.

**Paso 5. El top se cancela.** El mayor problema del Higgs es el top: su lazo baja la masa al cuadrado. En unidades de g² M_s² ÷ 48π²:

- seis parejas de fermiones: −12;
- seis parejas de escalares, los gemelos: +12;
- total: **0**.

En la supersimetría corriente lo cancela el supercompañero del top. *Aquí lo cancelan otros escalares con color.*

**Paso 6. Las fuerzas también se cancelan.** Fuerzas: +6. Tres fermiones de las fuerzas perdidas: −6. Total: 0. Es así porque 3 = 2 + 1: los colores son uno más que las cargas débiles.

**Paso 7. Lo que queda.** Dos cosas sin gemelo que las cancele: la suma de cargas de todos los escalares, y los escalares sueltos de los cajones impares. Juntas dan −12, −20 o +12. *Es el tamaño normal de un lazo.* Para la cuerda 12 son 6·10¹⁶ GeV, no 125. **El Higgs no está protegido.**

**Paso 8. Una regla de suma.** El top une tres campos: Higgs, Q y u. En las 75 cuerdas de orden seis, las masas al cuadrado de los tres *escalares* suman cero:

| clase | H | Q | u | suma | T, el triplete |
|---|---:|---:|---:|---:|---:|
| A | −12 | 18 | −6 | 0 | 0 |
| B | −20 | 22 | −2 | 0 | −8 |
| C | 12 | 6 | −18 | 0 | 24 |

**Paso 9. Por qué eso las descarta.** Un escalar con color y masa al cuadrado negativa se enciende y rompe el color.

- Para que T no sea negativo, H debe valer −12 o más.
- Para que u no sea negativo, H debe valer −24 o menos.

*Las dos cosas a la vez son imposibles.* Explica por qué caía la cuerda 12: el «otro escalar con color» era este u.

**Paso 10. Qué decisión permite tomar.** La próxima cuerda no debe buscarse entre esas 75. En orden doce la regla de suma no se cumple y hay más libertad. Y a cualquier candidata se le puede pedir, antes de integrar nada, la cuenta de la sección 4.

## 1. El operador

La deducción está en A1 a A4. Resumen de respuestas al encargo:

| pregunta | respuesta | estado |
|---|---|---|
| ¿conmuta con la operación única? | sí; sus dos partes, no | `symbolic` |
| ¿conserva los acoplos del top y de las fuerzas? | sí, a árbol: se heredan de la cuerda madre | `symbolic` |
| ¿es simetría de las amplitudes? | **no**; es un producto de dos cargas y no da una identidad cerrada. Ordena la lista, y la igualdad de árbol viene de la madre | `symbolic` |
| ¿quién no tiene gemelo? | cajones impares, singletes de SU(N) y fuerzas ocultas | `symbolic` |

Los 18 fermiones (3, 3̄) de la 73 son los gemelos de las fuerzas de color y débil.

*Parientes conocidos.* Hay modelos de campos donde los compañeros que cancelan el top llevan otro color (se los conoce como supersimetría plegada). **No he abierto esos artículos en esta pasada, y no los cito.** Lo mío difiere en algo: aquí el compañero lleva *el mismo* color SU(3) y cambia Q por u y e.

## 2. Un lazo: qué cancela (`symbolic` la fórmula, `numerical` la comprobación)

**Fuerzas.** Un escalar movido por R raíces de la madre, de las que sobreviven r, recibe

    2r + 4 − 2(R − r).

H: r = 1, se pierden 3, sale 0. T: r = 2, se pierden 2, sale +4. Una raíz oculta perdida añade −2 a la cuenta; una que sobrevive, +2.

**Productos.** Cada término deja dos fermiones (−2) o dos escalares (+2). En 10ₐ · 10_b · 5:

| escalar | parejas de escalares | parejas de fermiones | suma |
|---|---:|---:|---:|
| **Higgs** | 3 | 3 | **0** |
| Q de 10_b, gemelo del top | 1 | 2 | −2 |
| u de 10ₐ | 2 | 1 | +2 |
| e de 10ₐ | 0 | 3 | −6 |

El Higgs recoge dos de estos términos en las 75: 6 y 6.

**Comprobado en las 75:** fuerzas 0 y productos 0 para H; +4 y 0 para T. La suma de las piezas da la regla completa en las 225 masas.

## 3. Las 12 unidades

T − H = 12 en las 75:

- **4**: deducidas. Son 4 × (3 − 2), colores menos cargas débiles.
- **0**: la traza de cargas, igual en los dos.
- **8**: escalares impares. *No las he deducido.* Las he reducido a contar.

Con a = p_H · p del suelto:

| cajón | a | cuánto da a H | cuánto da a T (media de T₁ y T₂) |
|---|---:|---:|---:|
| 1 | −1/3 | +1/6 | +1/6 |
| 1 | +2/3 | −1/3 | +1/6 |
| 3 | 0 | 0 | 0 |
| 3 | ±1 | +1/2 | 0 |

Por tanto 8 = ½ [n₁(a = 2/3) − n₃(a = ±1)]: hace falta que la resta sea 16. Y lo es en las 75:

| clase | cuerdas | n₁ con X·p = +½ | con −½ | n₃(±1) | (columna 4 − columna 5) ÷ 2 |
|---|---:|---:|---:|---:|---:|
| A | 12 | 32 | 16 | 0 | 8 |
| B | 27 | 40 | 24 | 8 | 8 |
| C | 36 | 56 | 40 | 24 | 8 |

Dos números fijos lo resumen: los sueltos del cajón 1 con X a favor ganan siempre por **16**, y n₃(±1) = n₁ ÷ 2 − 24. *La razón de esos dos números no la tengo.* `numerical`. Sospecha: las funciones de la parte izquierda de estas cuerdas están casi fijadas por la simetría modular. `conjecture`

**La apuesta A8.** Dije que −12, −20 y +12 eran todos de los impares. Falso: son traza más impares.

| clase | traza | impares | H |
|---|---:|---:|---:|
| A | −12 | 0 | −12 |
| B | −22,67 | +2,67 | −20 |
| C | +4 | +8 | +12 |

## 4. Los escalares con color

**Regla de suma, orden seis.** `numerical`, 75 de 75, en la regla de recuento:

    T = H + 12,   Q = 12 − H/2,   u = −12 − H/2.

u es el gemelo de nuestros Q, y Q el gemelo de nuestros u y e. Las tres familias dan el mismo valor. De ahí H + Q + u = 0. Las fuerzas y los productos suman cero por separado, que es deducible; que los impares también, no lo he deducido.

**Consecuencia.** El menor de T y u es como mucho −4, y solo si H valiera −16. En las tres clases es −6, −8 y −18. *La regla falla contra la integral en unas 3 unidades como mucho en los casos de build-dtsplit.* En la clase A la integral exacta ya confirmó el signo: −0,0144 g² M_s² para el campo 109 de la cuerda 12, que es este u.

**Los de la 73.** Los escalares con color gemelos de nuestros quarks:

| escalar | gemelo de | fuerzas | productos | impares | total |
|---|---|---:|---:|---:|---:|
| Q, cajón 6 | **el top** u | 0 | −8 | 0 | **−8** |
| Q, planos 1 y 2 | u de esos planos | +2 | +4 | +8 | +14 |
| u, plano 1 | Q | −6 | −8 | −24 | **−38** |
| u, plano 2 | Q | −6 | +8 | +8 | +10 |
| T, cajón 4 | L | +4 | 0 | +5,3 | +20 (con traza) |

- *El compañero del quark pesado baja por el mismo acoplo que hace pesado al quark.* Es general: cada producto del tipo del top le da −2.
- El −24 viene de parejas de fermiones de los cajones impares.

**Condición para la próxima cuerda.** Para cada escalar con color:

    2r + 4 − 2 (fuerzas perdidas) + 2 (parejas de escalares − parejas de fermiones) + traza + impares > 0.

En palabras:

1. pocos productos de tipo top para el mismo Q;
2. ninguna pareja de fermiones impares unida a un escalar con color, o muchas menos que escalares sueltos;
3. traza de cargas pequeña, porque su signo es opuesto en H y en Q;
4. *fuera de las 75.*

En 112, en el origen, los escalares con color del cajón 0 y del 6 no son negativos. Lo son tres tripletes del cajón 2, con −12. La suma cero tampoco se cumple en 73 ni en 112: sale entre −76 y +28.

## 5. ¿Está protegido el Higgs?

**No.** `numerical`

- Lo que la ley cancela es real: ±12 del top y ±6 de las fuerzas, cada uno tan grande como el total.
- Lo que queda es −12, −20 o +12: un número de orden diez por g² M_s² ÷ 48π². Es justo el tamaño genérico.
- «Un Higgs ligero sin elegirlo» vale solo a nivel árbol.
- La partícula que lo acompaña, el fermión con color de tipo d, sí tarda más en ganar masa: en el origen su término de masa está prohibido por las cargas. Su masa en el vacío no está calculada. `heuristic`

## 6. ¿Qué cuerdas de dos operaciones la cumplen?

W separa color y fuerza débil; s quita las supercompañeras. Hace falta una raíz X con W·X entero y s·X = ½.

| cuerda | W·X | s·X | ¿gemelos? | fermiones perdidos con color y fuerza débil | escalares ordinarios con cargas y gemelo |
|---|---|---|---|---:|---:|
| 13:3 | ½ | 0 | **no** | 0 | 0 de 91 |
| 4:1 | ½ | 0 | **no** | 0 | 0 de 75 |
| 12:0 | ½ | 0 | **no** | 0 | 0 de 151 |
| 10:19 | ½ | ½ | **no** | 0 | 0 de 91 y 0 de 89 (dos sitios) |

`numerical`, y a mano se ve la razón: con dos elementos, E_X cambia de signo con W y S con s. El producto cambia de signo con W. *La ley es propia de una operación que hace las dos cosas a la vez.* En 10:19, E_X cambia con los dos, y tampoco vale. El siguiente paso que propuse en build-weakthree, buscar el Higgs de los dos hermanos en 13:3 y 4:1, pierde esta base; el recuento n − 1 no depende de la ley, y allí habría que mirarlo aparte.

## 7. Límites

- Masas a un lazo por la regla de recuento, en el origen, no en el vacío. Error visto contra la integral: hasta unas 3 unidades en los casos de build-dtsplit; build-onetest avisa de hasta 12 (0,025).
- Con ese segundo error, un −8 o un −6 no es definitivo por sí solo. El caso exacto es uno, la cuerda 12.
- Un escalar negativo no cae si no encuentra dirección con D = 0. En la 12 la hay (build-dtsplit). En las otras clases no lo he mirado.
- La igualdad de acoplos es un argumento de herencia, no una amplitud calculada aquí.
- Frase de las 32 que rompe: la supersimetría en el espacio-tiempo.

## 8. Títulos propuestos

- R18568 `symbolic`: G = E_X S conmuta con la operación única si X·V = ½; no da identidad cerrada entre amplitudes.
- R18569 `symbolic`: a árbol, los acoplos entre estados de cajones pares son los de la cuerda madre; el del top iguala al de su gemelo.
- R18570 `symbolic`: el lazo del top se cancela en la masa del Higgs dentro de 10ₐ·10_b·5.
- R18571 `symbolic`: con color 3 y fuerza débil 2, las fuerzas también se cancelan para el Higgs; el triplete recibe +4.
- R18572 `numerical`: en las 75, T − H = 4 + 8, con 8 = ½ [n₁(2/3) − n₃(±1)].
- R18573 `numerical`: en las 75, T = H + 12, Q = 12 − H/2, u = −12 − H/2; H + Q + u = 0.
- R18574 `numerical`: en las 75, T y u no pueden ser los dos positivos en la regla de recuento.
- R18575 `numerical`: el resto de un lazo del Higgs es de orden diez; no hay protección.
- R18576 `symbolic`: 13:3, 4:1, 12:0 y 10:19 no cumplen la ley.
- R18577 `symbolic`: corrige R18561: los singletes de SU(N) no tienen gemelo.

## 9. Siguiente paso exacto

En la lista de build-freeweak (orden doce), calcular la suma de la sección 4 para cada escalar con color y quedarse con las cuerdas sin ninguno negativo. Es una cuenta de segundos por cuerda. Después, la integral exacta solo del Q gemelo del top en la mejor.

## A. A mano, antes de contar

Llamo t a la operación única y «madre» a la cuerda de t². La madre tiene supercompañeras y una SU(N) que une color y fuerza débil: SU(5) o SU(6).

**A1. El operador.** En la madre hay dos cargas conservadas:

- E_X, la carga de la fuerza X: cambia un índice débil por uno de color. Vive en la parte izquierda.
- S, la supercarga: cambia un bosón por un fermión. Vive en la parte derecha.

La operación t multiplica a cada una por −1: a E_X porque X·V = 1/2, y a S porque los tres ángulos suman una vuelta. Entonces

    G = E_X · S,   t G t⁻¹ = (−1)(−1) G = G.

*G conmuta con t.* E_X y S por separado no. `symbolic`

**A2. Qué es y qué no es.** G es el producto de dos cargas, no una carga. Una carga actúa sobre una partícula cada vez: Σᵢ Eᵢ A = 0. El producto da

    0 = Σᵢ Eᵢ Σⱼ Sⱼ A = Σᵢ (E S)ᵢ A + Σ_{i≠j} Eᵢ Sⱼ A.

Los términos i ≠ j tienen estados que t ha quitado. **No hay identidad cerrada entre amplitudes de nuestra cuerda.** G ordena la lista de estados, y no es una simetría nueva de las amplitudes. `symbolic`

**A3. Pero a nivel árbol los acoplos sí son iguales.** Una amplitud de árbol con estados de cajones pares es la misma que en la madre, salvo la normalización común. La madre tiene SU(N) y supersimetría exactas. Así que los acoplos se heredan. Para el top, con 10ₐ = (Q fermión; u, e escalares) y 10_b = (Q escalar; u, e fermiones):

| término de 10ₐ · 10_b · 5 | lo que sobrevive |
|---|---|
| Qₐ u_b H | quark, quark, Higgs: **el top** |
| uₐ Q_b H | dos escalares y el Higgs |
| Qₐ Q_b T | quark, escalar Q, gemelo T del Higgs |
| uₐ e_b T, eₐ u_b T | escalar, leptón o quark, gemelo T |

*Todos con el mismo número.* Las fuerzas tampoco cambian: el acoplo del fermión perdido λ_X es g. `symbolic`

**A4. Quién no tiene gemelo.**

- Los cajones impares: ahí p · X es un medio y la raíz X no lleva a otro estado sin masa.
- **Los singletes de SU(N)**, también los neutros que se encienden: p · X = 0. *Corrige mi última entrega: «cada escalar» vale solo para los que sienten color, fuerza débil o su U(1).*
- Las fuerzas ocultas, por lo mismo.
- Las fuerzas nuestras sí: su gemelo son los fermiones λ de las fuerzas perdidas, los 18 de la 73.

**A5. Un lazo, cajones pares.** Regla: m² = S + (3/2) C − 2F, en g² M_s² ÷ 48π². En la madre todo suma cero. Sea R el número de raíces de SU(N) que mueven al escalar, y r las que sobreviven. Las otras R − r dejan un gaugino cada una.

    fuerzas y su grupo:  (r/2 + 1) + (3/2)(r + 2) − 2(R − r) = 4r + 4 − 2R

Control: si sobreviven también las supercompañeras, (R/2 + 1) + (3/2)(R + 2) − 2(R + 2) = 0.

| SU(5) | R | r | suma |
|---|---:|---:|---:|
| **Higgs H** | 4 | 1 | **0** |
| triplete T | 4 | 2 | **+4** |
| Q | 6 | 3 | +4 |
| u | 6 | 2 | 0 |
| e | 6 | 0 | −8 |

**A6. El top.** Un producto W = A·B·H deja dos fermiones o dos escalares, nunca uno de cada. Dos fermiones cuentan −2; dos escalares, +2. En 10ₐ·10_b·5 el Higgs tiene tres parejas de cada: Qₐ u_b y uₐ Q_b. **3 · 2 − 3 · 2 = 0: el lazo del top se cancela entero.** Lo cancelan escalares con color, los gemelos. Los supercompañeros del top habrían sido otros: aquí el u escalar viene de la otra decena.

**A7. Entonces las 12 unidades.** T − H:

- cajones pares: 4 − 0 = **4** = 4 (3 − 2), la diferencia de tamaños de color y fuerza débil. Son las «2 + 2» de build-dtsplit;
- cajones impares: 8, sin deducir todavía.

**A8. Lo que apuesto antes de mirar las clases.** En las 75, H tiene suma cero en los cajones pares. Por tanto **−12, −20 y +12 son enteros de los cajones impares**, y T vale 4 + lo suyo. Si es así, el Higgs no está protegido: los impares, que no tienen gemelo, lo mueven en una cantidad del orden de diez.
