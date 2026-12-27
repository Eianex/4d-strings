# Giros de forma 6A con dos bloques E₆ intercambiados (Frente B, #606)

> **Corrección del 24 de diciembre de 2026.** Los «no hay tres familias con N = 1» de este informe usan las cargas del Cartan de rango 14. En la clase Z6-I hay tres modelos N = 1 con tres familias netas exactas a niveles (2, 2, 10/3), 26:1055, 26:1059 y 25:203, comprobados con código independiente (R6680 a R6682, [`local-det192-check.md`](local-det192-check.md)), con color y débil como diagonales de dos factores de nivel 1. No se ha mirado si alguno es de forma 6A.

Tarea `sixa-exchange`, opus-5.5-high (Opus 5.6), 23 de diciembre de 2026. Partida: `next-class` 2a7840be.

## Criterio de aceptación (escrito antes de calcular)

1. **Control.** Reproducir R1442 sin permutaciones: 24 modelos Z6-I consistentes con D₁ = 3 en N(E₆⁴), con det I = 432,
   usando un censo nuevo, y 4 en N(D₁₀E₇²) con el código de front-b-22.
2. **Lista.** Conjunto: todos los automorfismos de N(E₆⁴) con forma 6A, es decir W(E₆)⁴ por las 48 simetrías del código
   de pegado. La lista de los que intercambian bloques tiene que ser completa ahí, salvo conjugación, con su argumento.
   No se afirma nada de otras redes, salvo cuáles tienen dos componentes E₆.
3. **Por cada clase:** plano K, D₁, ajuste de niveles y F² para Z6-I y para los demás giros derechos con K = A₂; álgebra
   y niveles del sector sin torcer.
4. **Índice.** O bien la lista exacta de contenidos netos de color × débil sobre todos los desplazamientos de orden 6,
   o bien una prohibición con sus hipótesis. Cada espectro que se use, por dos métodos: índice neto rápido y motor
   modular exacto.
5. **Éxito:** un modelo con tres familias netas del Modelo Estándar, F² = 4, k_Y/k₂ = 5/3, sin anomalías.
   **Fracaso útil:** ninguna clase lo da en el conjunto del punto 2 con un solo desplazamiento de orden 6. Un múltiplo de
   tres en una carga suelta no cuenta como tres familias.
6. Sin barrido a ciegas: antes de contar se imponen orden 6, ajuste de niveles, grupo de gauge y F.

---

# Resultado

**El plan B no es un plan B.** Los giros de forma 6A que intercambian dos bloques E₆ son un trozo de la clase Z6-I normal, la que ya clasifica `z6i-class`. Si esa clase se cierra sin tres familias, estos también.

1. **Lista completa en N(E₆⁴).** Hay 4 clases de elementos con intercambio, y 6 al elegir el plano del espacio-tiempo. Cinco tienen D₁ = 3 y una D₁ = 9. *Numerical, exhaustivo.*
2. **Cada una es la clase normal más un desplazamiento.** Se reducen a 10 modelos distintos con un solo desplazamiento, de los 234 que tiene la clase normal. *Symbolic; el motor exacto da el mismo espectro en los dos lenguajes en los 15 casos ensayados.*
3. **Con un solo desplazamiento no hay Modelo Estándar.** El grupo de nivel 2 nunca es SU(3) × SU(2). Los dos modelos quirales útiles tienen 6 Q netos y sextetes de color. *Numerical.*
4. **Con un desplazamiento extra de orden 2 o 3 tampoco hay tres familias.** Los números netos iguales de Q, uᶜ, dᶜ, L y eᶜ son 0, 2, 4, 6, 8 o 16. *Numerical, sobre el conjunto de la sección 4.*
5. **Sí hay un múltiplo de tres: un modelo con seis familias exactas,** con el grupo del Modelo Estándar por separado, sin exóticos quirales y con una supersimetría. *Numerical, por dos métodos.*
6. **Hay un modelo con exactamente tres familias, pero no es estable.** Usa el giro Z6-I con (−1)^F y dos desplazamientos de orden 2. No tiene supersimetría y tiene 20 taquiones. *Numerical, por dos métodos.* **Con N = 1 no ha salido ninguno.**
7. **Un solo recuento sirve para cuatro giros derechos** (sección 6). Con Z3 aparecen bosones de gauge escondidos en θ³: sin contarlos salen tres familias falsas.
8. **k_Y/k₂ = 5/3 con cargas normales es posible** en 5 de los 10 modelos de un desplazamiento y en la mayoría de los otros.
9. **Queda una puerta abierta,** que sigue `quotient-three`: en el lenguaje 6A hay cocientes de orden 3 que mueven los tres puntos fijos y no son desplazamientos.

Palabras que uso: «nivel» es el k de 1/α_a = k_a/α. «Neto» es izquierdas menos derechas. «Q» es el doblete de quarks. Un «desplazamiento» H multiplica cada estado de carga p por e^{2πi H·p}. N(E₆⁴) es la red par autodual de dimensión 24 con cuatro bloques E₆.

## 1. Control: R1442

El censo nuevo ([e6_sixa_classes.py](../scripts/e6_sixa_classes.py)) genera los 51 840 elementos de W(E₆), sus 25 clases y las 48 simetrías del código de pegado. Sin permutar bloques salen dos tipos de modelos consistentes con D₁ = 3, los dos con det I = 432:

| bloque del espacio-tiempo | los otros tres | colocaciones |
|---|---|---:|
| A₂ | D₄, D₄, 3A₂ | 4 × 3 = 12 |
| 2A₂ | 2A₂, D₄, D₄ | 4 × 3 = 12 |

Total 24, como dice R1442. Los 4 de N(D₁₀E₇²) **no los he recalculado**: esa parte del punto 1 del criterio queda sin hacer.

## 2. Pregunta 1: la lista

**Conjunto:** todos los automorfismos de N(E₆⁴), es decir W(E₆)⁴ por las 48 simetrías del código.

**Por qué está completa.**
* Conjugar por W(E₆)⁴ lleva toda la parte de Weyl de un ciclo a un solo bloque. Una clase es, entonces, un tipo de permutación con signos y una clase de W(E₆) por ciclo.
* El polinomio característico de un ciclo de longitud l es P(x^l). La forma 6A exige Φ₁⁸Φ₂⁴Φ₃⁴Φ₆². Recorro todas las combinaciones, 36 clases en total: 27 sin permutar ni cambiar signos, 3 con los cuatro signos cambiados, **4 con un intercambio** y 2 con un ciclo de tres bloques.
* Dos intercambios a la vez, o un ciclo de cuatro, no dan nunca esa forma.
* Con Z6-I el plano del espacio-tiempo es un A₂ de raíces (R1441), así que cabe solo en un bloque no intercambiado.

| clase | monodromía del par | bloque 2 | bloque 3 | plano en | det N^w | det I | D₁ |
|---|---|---|---|---|---:|---:|---:|
| E1 | 2A₂ | A₂ | Φ₁²Φ₂²Φ₃ | bloque 2 | 1296 | 432 | 3 |
| E2 | A₂ | A₂ | Φ₃²Φ₆ | bloque 2 | 144 | 432 | 3 |
| E3A | 2A₂ | 2A₂ | Φ₁⁴Φ₂² | bloque 2 | 144 | 48 | 9 |
| E3B | 2A₂ | 2A₂ | Φ₁⁴Φ₂² | bloque 3 | 144 | 432 | 3 |
| E4A | A₂ | 2A₂ | Φ₁²Φ₃Φ₆ | bloque 2 | 1296 | 432 | 3 |
| E4B | A₂ | 2A₂ | Φ₁²Φ₃Φ₆ | bloque 3 | 1296 | 432 | 3 |

**Otras redes.** De las 24 redes pares autoduales, solo N(E₆⁴) tiene dos componentes E₆ en su sistema de raíces: N(A₁₁D₇E₆) tiene una, y Leech no tiene raíces. En N(A₁²⁴), donde M₂₄ permuta, tampoco hay E₆. No he mirado bloques E₆ escondidos dentro de E₇ o E₈.

## 3. La reducción: por qué no es una clase nueva

Una rotación de un A₂ por 120° (elemento de Coxeter) actúa sobre SU(3) igual que un desplazamiento, vista desde otra base. Es la misma matriz escrita de dos maneras: una permutación cíclica de tres colores o la diagonal (1, ω, ω²).

* En los seis casos, w es «intercambiar los bloques y dar la vuelta al bloque 3», llamado ν, por elementos de Coxeter de varios A₂.
* Esos A₂ son perpendiculares al plano del espacio-tiempo. Las corrientes que cambian de base conmutan con él y con el lado derecho.
* Por tanto **w es conjugado de ν por un desplazamiento H = H₀ + h.** H₀ vale ρ/3 por cada Coxeter y ρ/6 en cada bloque de un par intercambiado (ρ es la suma de las dos raíces simples). h es libre en las 6 direcciones que w deja quietas.

ν con un desplazamiento es la clase Z6-I normal, casos A y B. *Hipótesis: plano A₂ y orden 6 en toda la red.*

**Comprobación con el motor exacto.** Corrí el mismo modelo en los dos lenguajes, con rotación w y 6 cargas, y con rotación ν y 14 cargas. Cubre las seis clases y todos los grupos de gauge que salen: 15 modelos, 15 coincidencias en el número de estados sin masa de cada sector y cada carga derecha ([verify_sixa_frames.py](../scripts/verify_sixa_frames.py)).

**Una consecuencia:** D₁ depende del lenguaje. Vale 3 o 9 con w y 1 con ν. «Tres puntos fijos» no es una propiedad del modelo, y no promete tres familias.

## 4. Preguntas 2 y 3 con Z6-I

**Ajuste de niveles.** La energía del vacío izquierdo es −1/2 + H²/2 y la derecha −1/6. La condición es que 3H² sea entero. Pasan 3 888 de los 46 656 desplazamientos de cada clase. Módulo simetrías quedan 2 o 3 por clase y 10 en total:

| modelo | viene de | 3H² | grupo no abeliano (subíndice: nivel) | F² = 4 con 5/3 | contenido de color × débil |
|---|---|---:|---|---|---|
| A33 | E1 | 4 | SU(3)₁ × Sp(6)₁ × SO(8)₂ | F sí, color × débil no | — |
| A36 | E3A | 4 | SO(8)₂ × F₄,₁ | F sí, no | — |
| A38 | E1, E2, E3A, E4A | 6 | SU(3)₁ × SU(3)₂ × SO(8)₂ | F sí, no | — |
| A46 | E2 | 4 | SU(3)₁² × SU(3)₂ × SU(6)₂ | sí | nada neto |
| A55 | E4A | 4 | Sp(6)₁ × SU(6)₂ | sí | nada neto |
| A77 | E1, E3A | 12 | SU(3)₂³ × Sp(6)₁ | sí | 6 Q y sextetes |
| B15 | E3B | 4 | SU(3)₂ × SO(8)₁ × SO(8)₂ | F sí, no | — |
| B30 | E3B | 10 | SU(3)₁³ × SU(3)₂⁴ | sí | 6 Q y sextetes |
| B46 | E3B, E4B | 6 | SU(3)₁³ × SO(8)₂ | F sí, no | — |
| B57 | E4B | 10 | SO(8)₁ × SU(6)₂ | sí | nada neto |

3H² es el del representante usado; solo importa que sea entero. El grupo tiene siempre rango 14.

**Por qué nunca sale SU(3) × SU(2) con un solo desplazamiento.** El grupo de nivel 2 del par es lo que conserva θ² en un E₆, y θ² tiene orden 3 ahí. Los elementos de orden 3 de E₆ conservan E₆, SO(10), SU(6), SO(8), SU(5) × SU(2) o SU(3)³, con sus U(1). SU(3) × SU(2) como factores sueltos no está. *Symbolic, por el diagrama de Kac.* Hace falta otro desplazamiento.

**Con un desplazamiento extra δ** ([e6_sixa_delta.py](../scripts/e6_sixa_delta.py)). Para cada uno de los 10 modelos recorro todos los δ de orden 2 y de orden 3 del toro que ν deja quieto, módulo simetrías, con toda la torsión discreta. Antes de contar exijo orden 6, ajuste de niveles, color y débil de nivel 2, F² = 4, cargas normales y SU(5) no forzado.

| | orden 2 | orden 3 |
|---|---:|---:|
| δ módulo simetrías | 1 874 | 80 128 |
| modelos consistentes | 1 806 | 27 507 |
| con color, débil y F | 1 482 | 25 064 |
| y SU(5) no forzado | 1 386 | 24 709 |
| Q netos que aparecen | 0 a 10, 12, 14, 16 | 0, 2, 4, 6, 8, 12 |
| números iguales de Q, uᶜ, dᶜ, L, eᶜ y nada más | 0, 2, 4, **6**, 8, 16 | 0, 2, 4, 8 |

* **Tres familias: ninguna.** Hay 11 contenidos de orden 2 con 3 Q netos, pero los demás números no son 3.
* Con orden 3 el número de Q es siempre par. No sé por qué.
* Cada modelo pasa la relación de Green–Schwarz, que ata las anomalías entre sí.

## 5. El modelo de seis familias

Clase E4A, modelo A55 más un δ de orden 2 (fila 193 de [e6_sixa.json](../data/e6_sixa.json)).

| | |
|---|---|
| grupo | **SU(3)₂ × SU(2)₂ × U(1)_Y**, y aparte SU(4)₁ × SU(4)₂ × U(1)⁴ |
| ¿Y dentro de los SU(4)? | no: ninguna de sus raíces tiene hipercarga |
| k_Y/k₂ | 5/3, con F² = 4 |
| contenido neto | 6 Q, 6 uᶜ, 6 dᶜ, 6 L, 6 eᶜ, y nada más |
| de más, por parejas | 1 uᶜ, 19 dᶜ, 2 L, 9 eᶜ; ningún par Q |
| de más, sueltos | un triplete débil con carga bajo los U(1) sobrantes, y estados neutros bajo el Modelo Estándar |
| de dónde salen los Q | los seis, de θ²: dos por cada uno de sus tres puntos fijos |
| si todos los singletes tienen vev | queda solo el Modelo Estándar. *Teoría de grupos; no he mirado D = 0 ni F = 0* |
| fermiones de Weyl | 374 |
| supersimetrías, taquiones | 1, 0 |
| adjuntas en algún sector | ninguna |
| anomalías | no abelianas cero; Green–Schwarz se cumple |

Los dos métodos son el índice sobre la red y el motor modular exacto ([verify_sixa_delta.py](../scripts/verify_sixa_delta.py)).

**Seis no son tres.** La sección 7 cuenta lo que pasa al dividir otra vez por dos.

No he mirado si los pares pueden pesar, ni los Yukawas, ni las fuerzas. El contenido por sectores lo imprime [e6_sixa_six.py](../scripts/e6_sixa_six.py).

## 6. Pregunta 2: los demás giros derechos

Con plano A₂ el giro derecho es un elemento de W(E₆) ([e6_sixa_right.py](../scripts/e6_sixa_right.py)). Para tener quiralidad en 4D los tres planos deben girar. De las 25 clases quedan cinco:

| giro | ángulos | orden | N máximo |
|---|---|---:|---:|
| Z3 | 1/3, 1/3, 1/3 | 3 | 1 |
| **Z6-I** | 1/6, 1/6, 1/3 | 6 | 1 |
| **Z6-II** | 1/6, 1/3, 1/2 | 6 | 1 |
| Z9 | 1/9, 2/9, 4/9 | 9 | 0 |
| Z12-I | 1/12, 1/3, 5/12 | 12 | 1 |

* **Los tres de orden 3 o 6 piden lo mismo, 3H² entero.** La lista de 10 modelos vale para los tres.
* **N = 0** sale de añadir (−1)^F, el signo de los fermiones, a Z6-I, o de Z9. Con Z6-II el signo no cambia nada. Con Z3 el resultado no es quiral. Con Z9 o Z12-I el orden total pasa a 18 o 12 y no los he desarrollado.
* Los otros diez giros con determinante 1 dejan algún plano quieto: no hay quiralidad. Los diez restantes invierten una dirección y no son rotaciones.
* Si el plano no tiene raíces, el giro es Z6-II (R1441) y puede cortar los bloques intercambiados. **No lo he cubierto.**

**Regla.** El número neto de cada carga es una suma de dos trozos. B vale 3/2 por cada vector de U y θ². A es todo lo demás: los términos ±1/2 de los vectores fijos, θ y θ³.

| giro derecho | supersimetrías | número neto |
|---|---:|---|
| Z6-I | 1 | A + B |
| Z6-II | 1 | 2A |
| Z3 | 1 | 3A − B |
| Z6-I con (−1)^F | 0 | B − A |

*Numerical:* exacta carga por carga con el motor en 24 espectros, de 6 modelos por 4 giros ([e6_sixa_twists.py](../scripts/e6_sixa_twists.py)). No la he demostrado. En los modelos de un solo desplazamiento B = −3A, y los giros solo difieren en un factor.

**Aviso para quien use Z3.** Si el lado izquierdo tiene orden 6 y el derecho 3, θ³ deja quieto el lado derecho. Entonces θ³ trae bosones de gauge de nivel 2. Al principio no los conté y salieron diez contenidos con tres familias. En los ocho que pasé por el motor hay entre 16 y 28 de esos bosones, y el grupo verdadero contiene SU(7)₂ o SU(6)₂. **Eran falsos.**

Familias completas y nada más, ya con las raíces correctas:

| giro | un δ de orden 2 | un δ de orden 3 | dos δ de orden 2 (muestra de la sección 7) |
|---|---|---|---|
| Z6-I | 0, 2, 4, 6, 8, 16 | 0, 2, 4, 8 | 0, 2, 4, 6, 8, 16 |
| Z6-II | 0, 2, 4, 8 | 0, 2, 4, 8 | 0, 2, 4, 8 |
| Z3 | 0, 6, 12, 24 | 0, 6, 12, 24 | 0, 6, 12, 24 |
| Z6-I con (−1)^F | 0, 2, 4, 8, 16 | 0, 4, 8, 16 | 0, 1, 2, **3**, 4, 8, 16 |

En los 10 modelos de un desplazamiento el motor da N = 1 y cero taquiones con Z6-II y Z3. Con Z6-I y (−1)^F da N = 0 y cero taquiones en cuatro (A38, A77, B30, B46), y entre 6 y 18 en los otros seis.

## 7. Dos desplazamientos de orden 2: tres familias sin supersimetría

[e6_sixa_second.py](../scripts/e6_sixa_second.py) añade un segundo δ de orden 2 a 18 modelos de partida: los que ya tenían números iguales. Son 20 256 modelos consistentes. **Es una muestra, no todo el conjunto de pares.**

Tres familias salen solo con Z6-I y (−1)^F, desde dos partidas (filas 193 y 493), siempre con el mismo grupo y el mismo contenido neto:

| | |
|---|---|
| grupo | SU(3)₂ × SU(2)₂ × SU(4)₂ × SU(5)₁ × U(1)⁴ |
| k_Y/k₂ | 5/3, con F² = 4 y cargas normales |
| contenido neto | 3 Q, 3 uᶜ, 3 dᶜ, 3 L, 3 eᶜ y nada más |
| supersimetrías | 0 |
| **taquiones** | **20**: 16 neutros bajo el Modelo Estándar y 4 con las cargas de un doblete de Higgs |
| anomalías | no abelianas cero; Green–Schwarz se cumple |
| por parejas | 4 Q, 20 dᶜ, 4 L, 8 eᶜ |
| también sin masa | un octete de color y dos tripletes débiles de fermiones |
| fermiones de Weyl | 344 |

* **Es inestable en el orden más bajo.** Un taquión dice que este vacío rueda hacia otro. No sé hacia cuál.
* **La hipercarga no está del todo separada:** ocho raíces del SU(5)₁ la llevan. Hay que romper ese SU(5)₁ para que Y quede sola.
* Lo he pasado por el motor en 14 de los 20 aciertos: los 14 dan 20 taquiones y el mismo contenido ([e6_sixa_three.py](../scripts/e6_sixa_three.py)).
* Cumple a la letra el punto 5 del criterio, que olvidé hacer más estricto: no pedía ausencia de taquiones. **No lo presento como un modelo del universo.**

## 8. La puerta abierta

El barrido cubre los δ que se pueden poner a la vez en la diagonal con el giro. No todos los que conmutan lo son.

En el lenguaje 6A, el grupo que clasifica los puntos fijos, H₁, es Z₃ × Z₃ en las cinco clases con D₁ = 3. Cada elemento distinto de cero da un cociente de orden 3 que **mueve los tres puntos fijos**. En el lenguaje ν es una rotación. En una muestra de unos 60 por clase llevan a otras redes, como N(A₅⁴D₄) o N(A₈³). *Numerical, muestra.* `quotient-three` ya cuenta sus familias.

## 9. Prohibición, con sus hipótesis

No hay tres familias exactas si se cumple todo esto:
* red N(E₆⁴), elemento izquierdo de forma 6A con intercambio de dos bloques;
* plano A₂ y giro derecho Z6-I, Z6-II, Z3 o Z6-I con (−1)^F;
* orden 6 exacto en toda la red;
* un desplazamiento H, y como mucho **un** δ más, de orden 2 o 3, diagonal a la vez que el giro;
* color y débil de nivel 2, k_Y/k₂ = 5/3 y cargas normales, con F² = 4, y SU(5) no forzado.

Con **dos** δ la prohibición ya no vale para N = 0. Para N = 1 solo tengo la muestra. No dice nada de δ de orden 6, cocientes no diagonales, planos sin raíces ni otros niveles. `dot-bridge` encuentra tres familias con N = 1 justo al soltar el nivel, en otras redes.

## 10. Límites

* El índice rápido es código de `z6i-class` (ec10fb81). Lo contrasto con el motor exacto en 6 modelos con un δ de orden 2, en los aciertos con dos δ y en ninguno de orden 3. Los de orden 3 solo llevan la prueba de Green–Schwarz.
* El programa que compara el índice con el motor marcó una diferencia en la fila 97. Era de redondeo: contaba por separado una carga y su opuesta. Al juntarlas, coincide. No afecta a las familias, que se suman por otra vía.
* Las órbitas de δ usan un subconjunto de las simetrías. Alguna puede estar contada dos veces; ninguna se pierde.
* El barrido con un δ se ha repetido entero con el código publicado y da los mismos recuentos que la tabla de la sección 4.
* No he recalculado los 4 modelos de N(D₁₀E₇²).
* No he estudiado vacíos, Yukawas ni fuerzas de ningún modelo.

## 11. Contradicciones con el registro

Con el registro, ninguna. R1764 y R1763 siguen en pie, porque hablan de las 6 cargas del lenguaje w. Sí cambia la lectura: D₁ = 3 no es invariante. El informe `next-class` presentaba esta clase como salida si se cerraba la Z6-I normal, y **no lo es**. También decía que con Z3 no hay intercambio. **Sí lo hay**, con giro izquierdo de orden 6 y derecho de orden 3.

## 12. Propuestas para el registro (R6320 a R6329)

* **R6320** *(numerical)* All automorphisms of N(E6^4) with frame shape 1^2 2^2 3^2 6^2: 36 classes, 4 of them with one transposition of E6 blocks and none with two; with a fixed A2 plane they give 6 classes for Z6-I, five with D_1 = 3 and one with D_1 = 9. The 24 models of R1442 on N(E6^4) are reproduced.
* **R6321** *(symbolic, checked with the exact engine)* Every lift of order 6 of these six classes is conjugate to the plain exchange automorphism times a shift. The 6A twists with exchanged E6 blocks are a subset of the plain Z6-I class, not a separate one, and D_1 is not an invariant of the model.
* **R6322** *(numerical)* The six classes contain exactly 10 one-shift models, listed with gauge algebra and levels.
* **R6323** *(symbolic)* With one shift of order 6 the level-2 algebra of the exchanged pair is the fixed algebra of an element of order 1 or 3 of E6, so SU(3) × SU(2) without enhancement needs a second shift.
* **R6324** *(numerical)* One extra shift of order 2 or 3 in the invariant torus never gives three net families with F^2 = 4; equal net numbers are 0, 2, 4, 6, 8, 16 and 0, 2, 4, 8.
* **R6325** *(numerical, two methods)* An N = 1 model with exactly six net families and no chiral exotics, gauge algebra SU(3)_2 × SU(2)_2 × U(1)_Y times SU(4)_1 × SU(4)_2 × U(1)^4 without hypercharge on the hidden roots, k_Y/k_2 = 5/3, no massless adjoint.
* **R6326** *(numerical, sample)* In the 6A frame H_1 = Z3 × Z3 for the five classes with D_1 = 3: order-3 quotients that permute the fixed points exist and lead to other Niemeier lattices.

* **R6327** *(numerical)* For these classes the net index with right twists Z6-I, Z6-II, Z3 and Z6-I times (−1)^F is A + B, 2A, 3A − B and B − A, with the same A and B (24 exact spectra).
* **R6328** *(numerical)* With right twist Z3 and left order 6, θ³ has massless gauge bosons of level 2. With them included, one extra shift of order 2 or 3 gives only 0, 6, 12 or 24 complete families; Z6-II gives 0, 2, 4, 8 and Z6-I (−1)^F gives 0, 2, 4, 8, 16.
* **R6329** *(numerical, two methods)* With two order-2 shifts and Z6-I (−1)^F there is an N = 0 model with exactly three net families, F² = 4 and k_Y/k₂ = 5/3, algebra SU(3)_2 × SU(2)_2 × SU(4)_2 × SU(5)_1 × U(1)^4. It has 20 tachyons, and 8 roots of SU(5)_1 carry hypercharge.

## 13. Siguiente paso

1. **Soltar el nivel aquí también:** buscar con el mismo índice (k₃, k₂) = (2,1) y (1,2) con N = 1, que es donde `dot-bridge` encuentra tres familias.
2. Dos δ de orden 2 desde todas las partidas, no solo desde 18, si alguien necesita cerrar el caso N = 1.
3. No abrir esta clase como alternativa si se cierra la Z6-I normal.
