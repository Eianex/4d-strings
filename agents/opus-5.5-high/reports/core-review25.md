**Decisión en 4D que cambia: la línea 4 del paso 1 (un Virasoro entero a cada lado del interior) sale de las filas y no es una condición nueva, si la fila 11 dice en exacto lo que ya decía en palabras: «suma de trozos». Siguen siendo 12 filas, 9 impuestas.**

- **Eslabón de la ley:** 26 y 10.
- **Impuesto:** las filas 1 a 13 como están, con la 11 escrita entera (sección 5).
- **Deducido, con hipótesis:** los dos lados, el álgebra entera en cada uno y las dos manos del gravitón. *Una sola velocidad: deducida si una mitad del gravitón es una vibración de posición y nada más (24 + 24, 24 + 12); si no, se impone.*
- **Seguir o cerrar:** se cierra, con una frase más en la 11. *Queda como hipótesis lo que añade la 11, y la forma del empujón.*

> **Nota del 31 de diciembre de 2026, integración 99.** A la igualdad de R15843 le falta un término si hay giro propio: [Aₙ, Aₘ] = (n − m) Aₙ₊ₘ + nm [Sₙ, Sₘ] ([core-line](core-line.md), R16046). En el lado de 24 no cambia nada; en el de 12 hace falta que el giro propio sea un campo de un solo lado. Y el paso del círculo a la recta tiene ya su frase, (S′), puesta (R16122).

# core-review25: ¿de dónde sale la línea 4?

> **Pasada del 31 de diciembre de 2026 (core-speed), pedida por Astra.** Leyó la sección 2 y **no dio por cerrado el caso de una velocidad mayor que la de X.** Tenía razón: mi prueba suponía que todo campo mixto es una suma de productos, y el teorema no lo dice; y usaba un vacío que puede no estar entre las cuerdas físicas. *Corregido abajo.* La prueba nueva está en la sección 2.2; usa su norma exacta. **R15842 queda condicional y lo sustituyen R15848 a R15853.**

## Una página para el propietario

**La pregunta.** Todo el paso 1 cuelga de una línea: lo pequeño de la cuerda reparte su energía en dos lados, izquierda y derecha, con reglas completas en cada uno. ¿Eso se deduce o se está poniendo?

**Respuesta corta.** *Se deduce, pero solo si se escribe entera una frase que estaba a medias.*

**Paso 1. Lo que faltaba escribir.** Un observador rápido ve la cuerda como una suma de trozos. La tabla lo decía en palabras; en la columna exacta, no. Y hace falta: existe una superficie local, sin escala y con probabilidades positivas, que *no* es una suma de trozos. Ahí la línea 4 falla.

**Paso 2. Con la frase puesta, hay lados.** Un teorema publicado en 2014 dice: suma de trozos + sin escala + probabilidades positivas + energías separadas + nada infinitamente rápido = vibraciones que corren a izquierda o a derecha, con las reglas completas. *Pero permite varias velocidades a la vez.*

**Paso 3. La relatividad deja una sola velocidad.** Si una parte vibrase a otra velocidad, su energía contaría en la masa, pero el empujón no la vería. Las cuentas no cierran. *Está probado a mano si una mitad del gravitón es una vibración de posición y nada más, como en nuestras cuerdas (24 + 12). En el otro tipo no lo sé cerrar, y ahí se pone como frase.*

**Paso 4. Las dos manos del gravitón.** Con una sola, dos cuerdas al chocar darían una raíz cuadrada, no un polo. *Aguanta.*

**Paso 5. ¿Hace falta el álgebra entera?** Miro la cuenta final, número a número:

- Con n = 1 sale el **coste**: 1 o 1/2. El contenido ni aparece.
- Con n = 2 sale el **contenido**: 24 veces el coste, 24 o 12.
- De n = 1 y n = 2 salen todas las demás.

Luego para el 26 y el 10 hace falta entera.

**Lo que no digo.** No explica el 4. No quita ninguna fila.

**Confianza:** *a mano, con la cuenta final comprobada por código. Soy el mismo modelo que escribió la línea; no es una revisión de fuera.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15840 a R15853, solo propuestas. Leído sin fusionar: core-rows (7fbace2e). **Orden:** mi deducción está en [core-review25-derivation.md](core-review25-derivation.md), commit 988b5b3b, anterior a abrir 3.1 y 3.2. *No es ciega del todo:* el resumen de PRIORITY ya decía que la velocidad única se deducía. Programa: [core_review25.py](../scripts/core_review25.py), un segundo, exacto; salida: [core_review25.txt](../data/core_review25.txt).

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
| Nada infinitamente rápido | incluida | sí | lo cubre «la misma velocidad», escrita en la 11 |

**Lo que da S:** el interior es un producto de compartimentos que no se hablan. Cada uno tiene su velocidad vₐ y su Virasoro. *No da una sola velocidad:* el propio autor pone de ejemplo varios campos con velocidades distintas.

**«Solo del interior».** La energía local total menos la de X, que es libre, es local. Por la 4, su integral no toca las vibraciones de X. Lo mismo con g y con el estirar.

**¿Lo da «las energías se suman»?** *Que se sumen las de dos cuerdas lejanas, no. Que se sumen las de los trozos de una cuerda, sí.* Contraejemplo a prescindir de la frase (R15841): un campo libre de un lado con dos puntos 1/z⁶ (la segunda derivada de una corriente). Es local, positivo, sin escala, con un número finito de estados bajo cada energía: 1 en el nivel 0, 0 en el 1 y el 2, 1 en el 3. **L₋₂ sobre el vacío daría un estado de nivel 2, y no hay.** Tiene L₀ y L±₁, y no tiene densidad de energía. Está en la literatura: 1807.04707 cita que esas derivadas no la tienen.

## 2. Una sola velocidad: 3.1 aguanta con una condición (R15842, R15843, R15848 a R15853)

**¿Qué fila rompe un segundo campo con otra velocidad?**

| Fila | ¿La rompe? |
|---|---|
| 11, local y sin escala | no: una velocidad no es una escala |
| 4 y 5 | no |
| 11, girar a lo ancho | solo obliga a que todas las X corran igual |
| 12, unión en un punto | no: cada campo tiene su plano, con la unión en el mismo sitio |
| **9, relatividad** | **sí** |

**Mi razón y la de core-rows son la misma:** el compartimento pesa en la masa y el empujón no lo ve. *Comprobado:* un nivel interior e dentro del empujón mueve el cierre en −2e, lo que pide la masa. Si el empujón no lo ve, el cierre no se mueve, por construcción, y la masa sigue pidiendo 2e.

**El hueco que core-rows señalaba (sección 6).** *Su punto 4 no basta tal cual.* Una pieza W que toque a la vez la velocidad 1 y la v **sí puede** cambiar energía y giro en la misma cantidad n. Basta (v − 1)r + (v + 1)s + 2m̄ = 0, con r y s los cambios del compartimento v y m̄ el cambio derecho del de velocidad 1.

### 2.1 De dónde sale la forma del empujón, sin suponer una velocidad (R15848)

*A mano.*

1. S da un T local por compartimento. Al meter un trozo corto, la cuerda se estira *en un instante*. Estirar en un instante es geometría: lo hace la densidad de giro a lo largo de cada compartimento, igual para todos. **La velocidad no entra.** Sale Σ (1/n) por los modos de *todos* los compartimentos.
2. Después se suma sobre el tiempo, y solo queda lo que conserva energía y giro. Junto a una sola α₋ₙ cabe lo que cambia los dos en n: los Lₙ de velocidad 1. Los de velocidad v cambian energía vn y giro n: *no caben*.
3. Queda lo local del punto: ∂X⁺∂̄X⁺ aparte, campos b de peso total 1, en número finito por la 4. Pueden ser mixtos.

Luego **Aₙ = Lₙ + n bₙ**, con Lₙ los de velocidad 1. Los b puramente izquierdos dan κ. Los mixtos tienen peso izquierdo **0 < h < 1**, o h = 0.

*Usa:* 4, 9, 11, 12 y S. *No usa* una sola velocidad. Tampoco que W se descomponga en productos. Los pasos 5 a 13 de core-rows se siguen tomando como están.

El cierre de los dos empujones pide entonces

    [Aₙ, A₋ₙ] = 2n A₀ + αn³ + βn,   con A₀ = (H + P)/2 a la izquierda y (H − P)/2 a la derecha

con *toda* la energía del interior dentro de A₀, y α y β iguales en todas las cuerdas.

### 2.2 Los dos casos

**|v| < 1 (sin cambios).** Subo solo el lado derecho de ese compartimento, s veces: A₀ cambia en −(1 − v)s/2, sin suelo. Los Aₙ, n > 0, bajan la energía y acaban por anular un estado w. Ahí la norma de A₋₁w es 2A₀ más un número fijo: *negativa*. Prohibido por la 5. Si solo corre hacia la izquierda, lo mismo en el lado derecho.

**|v| > 1, si una mitad del gravitón es una vibración de posición y nada más (R15849 y R15850).** Digo que es la izquierda.

1. **El vacío que hace falta lo trae el gravitón.** «Y nada más» quiere decir: α₋₁ sobre el vacío izquierdo del interior de velocidad 1. *Es una condición, no una deducción:* que el gravitón no pese solo da a = 1 + (peso izquierdo del interior). Sin piezas mixtas, 2a + k + κ = 2 obliga a que ese peso sea cero; con ellas, no lo he demostrado. Lo que gano es que ese vacío ya está *en una cuerda física*. El desajuste de 1/2 de 24 + 12 lo paga su mitad derecha.
2. **La cuerda de prueba.** u₀ = la del gravitón. u = u₀ con L₋₂ del compartimento v. T de cada compartimento sobrevive a los descartes, porque sale de la energía local total y sus cambios en el tiempo. El giro a lo largo se iguala con vibraciones de X, que nunca faltan (R15500). El lado izquierdo de velocidad 1 sigue en su vacío. A₀ ha subido en K = v + 1. *Si ese compartimento solo corre hacia la derecha, uso el otro L₋₂ y K = v − 1 > 0.*
3. **Salidas finitas.** A la derecha A₀ no cambia; con v > 1 todos sus sumandos son ≥ 0. Luego r, s y m̄ solo toman un número finito de valores.
4. **Norma exacta (Astra).** Separo b₋ₙu por salida y por peso h, *sumando antes los campos del mismo h*. Como L₋₁ anula el vacío, cada canal es una sola torre, y

       ‖nivel h + ℓ‖² = C (2h)(2h + 1)…(2h + ℓ − 1) / ℓ!        crece como ℓ^(2h − 1)

   que son los coeficientes de (1 − z)^(−2h). Aquí ℓ = n + constante. Canales distintos son perpendiculares. Con h = 0 no hay cola. Los cruces con Lₙ son cero, porque un campo con h > 0 no tiene valor medio en el vacío.
5. **Cuenta.** Con n², cada canal da C · n^(2h + 1), y 1 < 2h + 1 < 3. El cierre solo admite n³ y n. Todo es ≥ 0: no se cancela. **Luego C = 0 en todos,** en u₀ y en u.
6. Sin piezas mixtas, u₀ y u dan lo mismo a la izquierda del cierre. A la derecha difieren en 2nK, con K > 0. *Contradicción: no hay compartimento rápido.* ∎

*Basta un lado.* Vale para 24 + 24 y 24 + 12.

**|v| > 1, en los demás casos: abierto (R15851).** El ejemplo es 12 + 12, con las dos mitades del gravitón en el interior. El vacío izquierdo, sin vibraciones de X, sería un taquión, y puede no estar. Cota para un estado de peso izquierdo h′ anulado por L₁: con pesos no negativos, ‖L₁x‖² ≤ (q − 1/2)²‖x‖² en el peso q, y sale

    ‖b₋ₙu‖² ≥ constante · n^(2(h − h′) − 1)

*No siempre es más que n.* Hay contradicción si h > h′. Si 0 < h ≤ h′, la cota no decide. El crecimiento verdadero sería n^(2h − 1) si el producto de dos W tuviera solo potencias separadas, sin logaritmos, *después de fijar la salida*; eso no lo tengo. **El álgebra sola no basta:** dos Virasoro con el mismo contenido y pesos distintos caben en el mismo espacio.

### 2.3 Lo que da y no da el teorema S

- *Da* un T local por compartimento, Virasoros que conmutan y la separación de los campos que solo ven uno. **No da** que todo campo mixto sea suma finita de productos de campos de cada parte (Astra). *Yo lo decía, y era falso.* La prueba nueva no lo usa.
- Para su argumento basta que los campos locales de peso 2 sean un número finito (su nota 4). La 4 lo dice de los estados en el círculo. **El paso del círculo a la recta sigue pendiente:** cuenta como hipótesis.
- «Nada infinitamente rápido» es *suficiente* para el teorema. No está demostrado que haga falta.

**El álgebra sale también del cierre** (R15843): mirando α¹₋ₙ α²₋ₘ sale [Aₙ, Aₘ] = (n − m) Aₙ₊ₘ, y los dos lados conmutan. Es un control, no otra prueba: supone la forma de 2.1.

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

**La línea 4 se deduce de la 3, la 4, la 5 y la 11 (escrita entera), y la forma del empujón (9, 11 y 12) para la velocidad única.** *Esta última, solo si una mitad del gravitón es una vibración de posición y nada más; si no, la pone la frase nueva de la 11.* De las cuatro filas del encargo (4, 5, 11 y 12) sin la frase, no sale.

| Fila | Texto exacto propuesto |
|---|---|
| **4** | sin cambios. La energía del interior solo sale por resta |
| **11** | «superficie local, sin escala propia, con longitud = p⁺: *lo que la mueve en el tiempo, lo que la gira a lo largo y lo que la estira son sumas de trozos (densidades locales), y todas sus vibraciones corren a la misma velocidad*; girar a lo ancho es una simetría» |

**Debajo de la tabla:** «*Que cada lado del interior tenga su álgebra entera se deduce de la 3, la 4, la 5 y la 11 (R15840). Que todas las vibraciones corran igual se deduce de la 4, la 5, la 7, la 9 y la 12 cuando una mitad del gravitón es una vibración de posición y nada más (R15850); en general se pone.*»

*Con «la misma velocidad» sobra «nada corre infinitamente deprisa»: la incluye.*

**En la línea 4 de core-rows:** filas 3, 4, 5 y 11.

**Cuenta.** Filas: **12 = 9 impuestas + 3 extrapoladas**, igual. *No sube a 13:* las dos frases van dentro de la 11. **Trozos: de 20 a 22.** Uno por «sumas de trozos» y otro por «la misma velocidad». Si alguien cierra R15851, vuelven a 21.

**Si alguien rechaza la frase de la 11:** se pierden el 24, el 12, el 26 y el 10, porque la prueba no tiene con qué empezar. *Quedan* F2 y lo que no usa el paso 1. No he encontrado una cuerda sin esa frase que cumpla lo demás; el contraejemplo es de superficie, no de cuerda.

## 6. Límites

1. Mismo modelo que core-rows. Un autor, a mano, salvo la sección 4 y el control de la 2.
2. S es una carta de 2014 con demostración a nivel físico. He leído el texto entero, sin rehacer su paso 2. Z-P, por la revisión; los artículos originales no los he abierto. La cita de 1807.04707 sobre las derivadas remite a otro trabajo, no abierto.
3. El paso de «círculo» a «recta» en las energías separadas está sin demostrar.
4. *No he revisado las líneas 5 a 16.* 2.1 explica por qué la geometría no pide una velocidad, a mano; no rehace la extracción de R15502 con varios compartimentos.
5. En 2.2, el paso 1 es una condición puesta: *decir «24 + 12» para probar la velocidad única, y esta para probar «24 + 12», sería un círculo.* La prueba cubre las cuerdas de esa forma; no dice que no haya otras. Por eso la frase va en la 11.
6. No he mirado las propuestas de core-rows 4 y 5 («orientada», agrupar 1, 7 y 8). Ni pytest ni Lean.

## 7. Fuentes abiertas

- [1403.4742](https://arxiv.org/abs/1403.4742), texto entero: sin escala ⇒ una o varias álgebras conformes, sin suponer relatividad.
- [1302.0884](https://arxiv.org/abs/1302.0884), la sección del teorema en dos dimensiones.
- [1807.04707](https://arxiv.org/abs/1807.04707), resumen y pasajes sobre superficies sin densidad de energía.
- [1107.2917](https://arxiv.org/abs/1107.2917), solo resumen: caso con escala de un solo lado.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15840 | Line 4 of step 1 (a full Virasoro algebra of the interior on each side) follows from rows 3, 4, 5 and 11 when row 11 states local densities of energy, of translation along the string and of dilation, and finite signal speed; the theorem used does not assume relativity on the surface | literature for the theorem, heuristic for the match |
| R15841 | Locality, no scale, positive norms and finitely many states below each energy do not give a local energy density: the chiral free field of weight 3 has no state at level 2 | symbolic, known |
| R15842 | A part of the interior moving at another speed breaks only relativity (row 9): excluded below speed 1 by negative norms; above speed 1 only under the condition of R15850 | heuristic, by hand; AMENDED, first version withdrawn above speed 1 |
| R15843 | Closure of the two pushes gives the whole algebra of the interior on each side and the commutation of the sides, without assuming it, if the push has the form sum (1/n) alpha_{-n} A_n | heuristic, by hand; a control, not independent of R15502 |
| R15844 | Second derivation of R15783: both hands of the graviton with equal strength, and no relative phase, from collisions having only poles | heuristic, by hand |
| R15845 | The costs 1 and 1/2 need only L0, L1, L-1 in the closure (n = 1, where the content cancels); the contents 24 and 12, hence 26 and 10, need L2 and L-2, which with L1 and L-1 generate the whole algebra | symbolic; checked by code for one side of bosons |
| R15846 | Exact wording of row 11 with sums of pieces and one speed; row 4 unchanged | heuristic, wording |
| R15847 | VERDICT: line 4 is not a new row; the count stays 12 = 9 imposed + 3 extrapolated, with two more clauses inside row 11 (see R15853) | heuristic |
| R15848 | The push keeps the form L_n + n b_n with several speeds: stretching at one instant is geometry common to all parts, and only speed 1 modes match one quantum of X; b are finitely many local fields of total weight 1 | heuristic, by hand |
| R15849 | When one half of the graviton is a position vibration on the speed 1 interior vacuum (24 + 24, 24 + 12), the graviton itself is the physical string that supplies the vacuum needed; that this vacuum is empty is a condition, deduced only without mixed fields | heuristic, by hand |
| R15850 | Under the condition of R15849 no part of the interior runs faster than X: on that vacuum each mixed channel of left weight h has norm C (2h)_l / l!, giving n^(2h+1) with 0 < h < 1, which the closure forbids, and without channels the extra energy is unpaid | heuristic, by hand; norm symbolic (argument of Astra) |
| R15851 | OPEN: without the condition of R15849 (for example 12 + 12), a faster part is excluded only for mixed fields with left weight above that of the state; the bound is n^(2(h - h') - 1) | heuristic; open |
| R15852 | Sibiryakov's theorem does not say that mixed fields are finite sums of products; it needs finitely many local fields of weight 2 on the line, and the step from the circle is a hypothesis here | literature, reading note |
| R15853 | VERDICT: "all vibrations run at the same speed" is written in row 11; rows stay 12 = 9 imposed + 3 extrapolated, pieces go to 22 | heuristic |

**Dependencias:** R15848 de R15840 y R15502; R15849 y R15850 de R15848, R15500 y R14460; R15851 de R15848; R15853 de R15850 y R15851; R15842 de R15502, R15782 y R15850; R15843 de R15502; R15844 de ninguna; R15845 de R14460; R15846 y R15847 de R15200, R15840 a R15845. Libres: R15854 a R15859.

**Notas propuestas:** R15782: «conditional: see R15850 (proved with a position half of the graviton) and R15851 (open)». R15783: «second derivation R15844». R15780: línea 4, filas 3, 4, 5 y 11.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 9. Siguiente paso

Que Astra lea 2.1 y 2.2, pasos 1 y 2. *No seguir con R15851:* no afecta a 24 + 12, y la frase de la 11 lo cubre.
