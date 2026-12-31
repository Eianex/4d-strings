**Decisión en 4D que cambia: la línea 4 del paso 1 (un Virasoro entero a cada lado del interior) sale de las filas y no es una condición nueva, si la fila 11 dice en exacto lo que ya decía en palabras: «suma de trozos». Siguen siendo 12 filas, 9 impuestas.**

- **Eslabón de la ley:** 26 y 10.
- **Impuesto:** las filas 1 a 13 como están, con la 11 escrita entera (sección 5).
- **Deducido, con hipótesis:** los dos lados, el álgebra entera en cada uno, una sola velocidad y las dos manos del gravitón.
- **Seguir o cerrar:** la junta se cierra. *Queda como hipótesis lo que añade la 11, y que el empujón tenga la forma de R15502.*

# core-review25: ¿de dónde sale la línea 4?

## Una página para el propietario

**La pregunta.** Todo el paso 1 cuelga de una línea: lo pequeño de la cuerda reparte su energía en dos lados, izquierda y derecha, con reglas completas en cada uno. ¿Eso se deduce o se está poniendo?

**Respuesta corta.** *Se deduce, pero solo si se escribe entera una frase que estaba a medias.*

**Paso 1. Lo que faltaba escribir.** Un observador rápido ve la cuerda como una suma de trozos. La tabla lo decía en palabras; en la columna exacta, no. Y hace falta: existe una superficie local, sin escala y con probabilidades positivas, que *no* es una suma de trozos. Ahí la línea 4 falla.

**Paso 2. Con la frase puesta, hay lados.** Un teorema publicado en 2014 dice: suma de trozos + sin escala + probabilidades positivas + energías separadas + nada infinitamente rápido = vibraciones que corren a izquierda o a derecha, con las reglas completas. *Pero permite varias velocidades a la vez.*

**Paso 3. La relatividad deja una sola velocidad.** Si una parte vibrase a otra velocidad, su energía contaría en la masa, pero el empujón no la vería. Las cuentas no cierran. Había un hueco, una pieza que mezclase las dos partes. *Lo he cerrado.*

**Paso 4. Las dos manos del gravitón.** Con una sola, dos cuerdas al chocar darían una raíz cuadrada, no un polo. *Aguanta.*

**Paso 5. ¿Hace falta el álgebra entera?** Miro la cuenta final, número a número:

- Con n = 1 sale el **coste**: 1 o 1/2. El contenido ni aparece.
- Con n = 2 sale el **contenido**: 24 veces el coste, 24 o 12.
- De n = 1 y n = 2 salen todas las demás.

Luego para el 26 y el 10 hace falta entera.

**Lo que no digo.** No explica el 4. No quita ninguna fila.

**Confianza:** *a mano, con la cuenta final comprobada por código. Soy el mismo modelo que escribió la línea; no es una revisión de fuera.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15840 a R15847, solo propuestas. Leído sin fusionar: core-rows (7fbace2e). **Orden:** mi deducción está en [core-review25-derivation.md](core-review25-derivation.md), commit 988b5b3b, anterior a abrir 3.1 y 3.2. *No es ciega del todo:* el resumen de PRIORITY ya decía que la velocidad única se deducía. Programa: [core_review25.py](../scripts/core_review25.py), un segundo, exacto; salida: [core_review25.txt](../data/core_review25.txt).

**Notación.** g = densidad del giro a lo largo de la cuerda. Lₙ = modos de energía de un lado, para velocidad 1. a = coste, c = contenido, k = nivel del giro propio, κ = nivel de una corriente neutra. H, P = energía y giro a lo largo, del interior. v = velocidad de un compartimento; las X corren a 1.

## 1. Los teoremas, hipótesis por hipótesis (R15840)

**Z-P** = Zamolodchikov y Polchinski, por la revisión 1302.0884, sección «Zamolodchikov-Polchinski theorem». **S** = Sibiryakov, 1403.4742. *S es el que nos sirve: no supone relatividad en la superficie.*

| Hipótesis | Z-P | S | ¿La tenemos? |
|---|---|---|---|
| Relatividad *en la superficie* | sí | **no** | no está en la lista. Con S no hace falta |
| Corrientes locales de energía y de g | sí | sí | **solo a medias:** «suma de trozos», en palabras (11) |
| Corriente local de estirar | sí | sí | **solo a medias:** «sin escala propia» (11) da E ∝ 1/longitud, no una densidad |
| Normas positivas | sí | sí | 5, también en el interior |
| Pesos separados; número finito con cada peso | sí | sí | 4, dicha en el círculo; el teorema la pide para los campos en la recta. *Paso habitual, no demostrado aquí* |
| Un estado de energía mínima | sí | sí | 4: si hay varios, se mira uno |
| Nada infinitamente rápido | incluida | sí | parte de «local»: **escribirla** |

**Lo que da S:** el interior es un producto de compartimentos que no se hablan. Cada uno tiene su velocidad vₐ y su Virasoro. *No da una sola velocidad:* el propio autor pone de ejemplo varios campos con velocidades distintas.

**«Solo del interior».** La energía local total menos la de X, que es libre, es local. Por la 4, su integral no toca las vibraciones de X. Lo mismo con g y con el estirar.

**¿Lo da «las energías se suman»?** *Que se sumen las de dos cuerdas lejanas, no. Que se sumen las de los trozos de una cuerda, sí.* Contraejemplo a prescindir de la frase (R15841): un campo libre de un lado con dos puntos 1/z⁶ (la segunda derivada de una corriente). Es local, positivo, sin escala, con un número finito de estados bajo cada energía: 1 en el nivel 0, 0 en el 1 y el 2, 1 en el 3. **L₋₂ sobre el vacío daría un estado de nivel 2, y no hay.** Tiene L₀ y L±₁, y no tiene densidad de energía. Está en la literatura: 1807.04707 cita que esas derivadas no la tienen.

## 2. Una sola velocidad: 3.1 aguanta, con un hueco cerrado (R15842, R15843)

**¿Qué fila rompe un segundo campo con otra velocidad?**

| Fila | ¿La rompe? |
|---|---|
| 11, local y sin escala | no: una velocidad no es una escala |
| 4 y 5 | no |
| 11, girar a lo ancho | solo obliga a que todas las X corran igual |
| 12, unión en un punto | no: cada campo tiene su plano, con la unión en el mismo sitio |
| **9, relatividad** | **sí** |

**Mi razón y la de core-rows son la misma:** el compartimento pesa en la masa y el empujón no lo ve. *Comprobado:* un nivel interior e dentro del empujón mueve el cierre en −2e, lo que pide la masa. Si el empujón no lo ve, el cierre no se mueve, por construcción, y la masa sigue pidiendo 2e.

**El hueco que core-rows señalaba (sección 6).** *Su punto 4 no basta tal cual.* Una pieza W = φ·χ, con φ de velocidad 1 y χ de velocidad v, **sí puede** cambiar energía y giro en la misma cantidad n: basta (v − 1)r + (v + 1)s + 2m̄ = 0, con r y s los cambios de χ y m̄ el cambio derecho de φ. Lo cierro en dos casos.

*Supongo* que lo que lleva una α en el empujón es Σ (1/n) α₋ₙ(Lₙ(X) + Aₙ), con Aₙ lo que cambia energía y giro en n. Aₙ junta los Lₙ de velocidad 1 y piezas n·bₙ, modos de campos W. El cierre de los dos empujones pide

    [Aₙ, A₋ₙ] = 2n A₀ + número(n),   con A₀ = (H + P)/2 a la izquierda y (H − P)/2 a la derecha

con *toda* la energía del interior dentro de A₀.

1. **|v| < 1.** Subo solo el lado derecho de χ, s veces: A₀ cambia en −(1 − v)s/2, sin suelo. Los Aₙ, n > 0, bajan la energía y acaban por anular un estado w. Ahí la norma de A₋₁w es 2A₀ más un número fijo: *negativa*. Prohibido por la 5. Si χ solo corre hacia la izquierda, el mismo argumento vale en el lado derecho.
2. **|v| > 1.** Sobre un estado sin χ, W no puede actuar con n > 0: r, s y m̄ tendrían que ser todos cero. Ahí el número queda fijado por la velocidad 1. Tomo ahora un estado con χ excitado. Para n grande, χ solo puede ceder una cantidad acotada, así que los n los pone φ. La norma de esa parte crece como n² · n^(2h − 1), con h > 0 el peso izquierdo de φ: *más que n*. El cierre pide exactamente 2n × (energía de χ). No puede ser; varias piezas W dan una tabla positiva y no se cancelan. Con h = 0 no hay nada que crezca, y tampoco cuadra. **Luego χ no tiene energía ni giro: no vibra.** ∎

**Consecuencia:** *la relatividad da además el álgebra sin el teorema* (R15843). Mirando α¹₋ₙ α²₋ₘ en el cierre, sin suponer nada de los Aₙ, sale [Aₙ, Aₘ] = (n − m) Aₙ₊ₘ, y los dos lados conmutan. Es otra vía a la línea 4, con otra hipótesis: la forma del empujón. **Peligro de círculo:** esa forma se sacó en R15502 usando ya un T interior local. *Por eso la vía principal es la 1, y esta es un control.* Orden correcto: teorema S (un T local por compartimento), después el empujón, después una velocidad.

*Dónde atacar:* el caso 2 usa que todo campo local es suma finita de productos φ·χ. Lo da la separación de S; aquí se toma de ahí.

## 3. Las dos manos: 3.2 aguanta (R15844)

Rehecho antes de leerlo: el mismo argumento, e^(±2η) y la raíz. Dos añadidos:

- *Una fase entre las dos manos* (carga magnética de la gravedad) tampoco pasa: cos θ · 2 cosh 2η + i sen θ · 2 senh 2η conserva la raíz si sen θ ≠ 0. Con θ = π la gravedad repelería. Sale θ = 0, y la misma fuerza.
- *Hipótesis:* cuerdas pesadas sin giro, o promediar sobre sus giros. No he escrito ese promedio.

Solo hace falta en D = 4. *La fila 6 la da en una línea, pero no hace falta.*

## 4. ¿Entera o el juego corto? (R15845)

La cuenta es (c/12 + k + κ − 2) n³ = (c/12 − 2a) n.

| Pieza | Qué usa | Qué da |
|---|---|---|
| n = 1 | L₀, L±₁ y P | **2a + k + κ = 2.** El contenido se cancela |
| s² ≤ 2k × peso | tabla de normas de S₋₁u y L₋₁u: (k, s; s, 2 × peso) | con lo anterior, y el gravitón: **costes 1 y 1/2** |
| n = 2 | L±₂ | **c = 24a: contenidos 24 y 12** |
| topes 26 y 10 | normas con L±₂ | caben 24, u 8 |

- *Comprobado:* con a = 1 y sin giro propio, el cierre da (24 − c)/12 × (n² − 1) para c = 4, 12, 24 y n = 1, 2, 3. En n = 1 es cero para todo c.
- L±₁ y L±₂ generan todas. **Para el 26 y el 10, la línea 4 hace falta entera.**
- *No abarata la hipótesis.* El juego corto basta para la aritmética del coste, no para llegar a ella: al estirar la cuerda en un punto aparecen todas las Lₙ, con peso 1/n. **No reescribo la línea 4 como juego corto.**

## 5. Veredicto y texto (R15846, R15847)

**La línea 4 se deduce de la 3, la 4, la 5 y la 11 (escrita entera), más la 9 para la velocidad única.** *La 12 entra solo a través del empujón.* De las cuatro filas del encargo (4, 5, 11 y 12) sin la frase, no sale.

| Fila | Texto exacto propuesto |
|---|---|
| **4** | sin cambios. La energía del interior solo sale por resta |
| **11** | «superficie local, sin escala propia, con longitud = p⁺: *lo que la mueve en el tiempo, lo que la gira a lo largo y lo que la estira son sumas de trozos (densidades locales), y nada corre por ella infinitamente deprisa*; girar a lo ancho es una simetría» |

**Debajo de la tabla:** «*Que cada lado del interior tenga su álgebra entera se deduce de la 3, la 4, la 5, la 9 y la 11 (R15840, R15842). Que todas las vibraciones corran igual sale de la 9, no de la 11.*»

**En la línea 4 de core-rows:** filas 3, 4, 5, 9 y 11.

**Cuenta.** Filas: **12 = 9 impuestas + 3 extrapoladas**, igual. *No sube a 13:* la frase completa la 11, que ya decía «una suma de trozos». Quien prefiera contar trozos debe sumar uno: de 20 a 21.

**Si alguien rechaza la frase de la 11:** se pierden el 24, el 12, el 26 y el 10, porque la prueba no tiene con qué empezar. *Quedan* F2 y lo que no usa el paso 1. No he encontrado una cuerda sin esa frase que cumpla lo demás; el contraejemplo es de superficie, no de cuerda.

## 6. Límites

1. Mismo modelo que core-rows. Un autor, a mano, salvo la sección 4 y el control de la 2.
2. S es una carta de 2014 con demostración a nivel físico. He leído el texto entero, sin rehacer su paso 2. Z-P, por la revisión; los artículos originales no los he abierto. La cita de 1807.04707 sobre las derivadas remite a otro trabajo, no abierto.
3. El paso de «círculo» a «recta» en las energías separadas está sin demostrar.
4. La forma del empujón (R15502) se toma como está. *No he revisado las líneas 5 a 16.*
5. Compartimentos en número infinito, con velocidades sin límite: excluidos por la frase nueva, no por cuenta.
6. No he mirado las propuestas de core-rows 4 y 5 («orientada», agrupar 1, 7 y 8). Ni pytest ni Lean.

## 7. Fuentes abiertas

- [1403.4742](https://arxiv.org/abs/1403.4742), texto entero: sin escala ⇒ una o varias álgebras conformes, sin suponer relatividad.
- [1302.0884](https://arxiv.org/abs/1302.0884), la sección del teorema en dos dimensiones.
- [1807.04707](https://arxiv.org/abs/1807.04707), resumen y pasajes sobre superficies sin densidad de energía.
- [1107.2917](https://arxiv.org/abs/1107.2917), solo resumen: caso con escala de un solo lado.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15840 | Line 4 of step 1 (a full Virasoro algebra of the interior on each side) follows from rows 3, 4, 5, 9 and 11 when row 11 states local densities of energy, of translation along the string and of dilation, and finite signal speed; the theorem used does not assume relativity on the surface | literature for the theorem, heuristic for the match |
| R15841 | Locality, no scale, positive norms and finitely many states below each energy do not give a local energy density: the chiral free field of weight 3 has no state at level 2 | symbolic, known |
| R15842 | A part of the interior moving at another speed breaks only relativity (row 9), also when fields mixing it with speed 1 enter the push: negative norms for speed below 1, growth faster than n above 1 | heuristic, by hand; conditional on R15502 |
| R15843 | Closure of the two pushes gives the whole algebra of the interior on each side and the commutation of the sides, without assuming it, if the push has the form sum (1/n) alpha_{-n} A_n | heuristic, by hand; a control, not independent of R15502 |
| R15844 | Second derivation of R15783: both hands of the graviton with equal strength, and no relative phase, from collisions having only poles | heuristic, by hand |
| R15845 | The costs 1 and 1/2 need only L0, L1, L-1 in the closure (n = 1, where the content cancels); the contents 24 and 12, hence 26 and 10, need L2 and L-2, which with L1 and L-1 generate the whole algebra | symbolic; checked by code for one side of bosons |
| R15846 | Exact wording of row 11 with sums of pieces and finite speed; row 4 unchanged | heuristic, wording |
| R15847 | VERDICT: line 4 is not a new row; the count stays 12 = 9 imposed + 3 extrapolated, with one more clause inside row 11 | heuristic |

**Dependencias:** R15842 de R15502, R15782 y R15840; R15843 de R15502; R15844 de ninguna; R15845 de R14460; R15846 y R15847 de R15200, R15840 a R15845. Libres: R15848 a R15859.

**Notas propuestas:** R15782: «second reader R15842: holds; its step on mixed fields needed a proof, given there». R15783: «second derivation R15844». R15780: línea 4, filas 3, 4, 5, 9 y 11.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 9. Siguiente paso

Que Astra lea la sección 2, caso 2, y la frase de la 11. *Nada más en la línea 4.*
