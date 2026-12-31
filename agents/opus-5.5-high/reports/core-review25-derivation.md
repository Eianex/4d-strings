# core-review25: derivación propia, escrita antes de leer 3.1 y 3.2 de core-rows

**Leído antes de escribir esto:** la tabla de condiciones de core-law, la tabla de 21 líneas de core-rows (sección 1), core-partner entero y el resumen de core-rows en PRIORITY. *Ese resumen ya decía «una sola velocidad: deducida a mano»: sabía la respuesta, no el argumento.* No he abierto 3.1 ni 3.2. No es ciega del todo. Mismo modelo que el autor.

**Notación.** Cuerda de longitud 2π, tiempo t, posición σ. h = densidad de energía del interior, g = densidad del giro a lo largo de la cuerda (su integral mueve σ), j = flujo de energía. αₙ = vibraciones de X de un lado, frecuencia n. H, P = energía y giro a lo largo, del interior.

## 1. ¿Hay densidad de energía del interior solo?

1. Que haya campos locales, sin escala, con normas positivas y energías separadas **no** da una densidad de energía. Contraejemplo: el campo libre generalizado de peso 3, de un lado. Dos puntos 1/z⁶, el resto por productos. Es positivo, tiene L₀ y L±₁, y un número finito de estados bajo cada energía: ∏ 1/(1 − qⁿ), n ≥ 3. Una L₋₂ sobre el vacío daría un estado de nivel 2, y no hay ninguno.
2. Luego hace falta decir que *la energía es una suma de trozos*. La fila 11 lo dice en su columna de palabras («ve una suma de trozos»), no en la exacta.
3. Con eso, la del interior sale por resta: h = h_total − h_X, porque X es libre y h_X es local. Quito de h lo que lleve vibraciones de X: su integral ya no las lleva (fila 4), y lo que queda sigue siendo local.
4. Flujo: ∂ₜh = −∂j, con j local.

## 2. Vía A: sin escala ⇒ dos lados

1. Longitud ℓ: E = e/ℓ. Estirar un poco: dE/dℓ = −E/ℓ. Luego la presión media es igual a la densidad media en cada estado. *Solo la media.* Para la igualdad punto a punto hace falta el teorema (Zamolodchikov, Polchinski), con normas positivas y pesos separados.
2. Si además j = g, entonces ∂ₜh = −∂g y ∂ₜg = −∂h: h ± g van cada una en un sentido. Sin teorema.
3. Con dos velocidades, h = Σ vᵢ(Tᵢ + T̄ᵢ), g = Σ (Tᵢ − T̄ᵢ), j = Σ vᵢ²(Tᵢ − T̄ᵢ). Todo local, sin escala, positivo, separado. **La vía A no da una sola velocidad.** El síntoma exacto: j ≠ g.

## 3. Vía B: la relatividad da las dos cosas

Al unir una cuerda corta de longitud ε, la larga se estira en un punto. Estirar es Σ (1/n) gₙ sobre el interior; al sumar sobre los tiempos solo queda la parte con energía n. A eso se suman campos locales del punto. El empujón queda, en lo que lleva una α:

    Λⁱ = Σ (1/n) αⁱ₋ₙ (Lₙ(X) + Aₙ) + (giro propio) + el otro lado

*No supongo nada de los Aₙ, salvo que suben o bajan la energía en n.* La relatividad pide [Λ¹, Λ²] = 0 en cuerdas de verdad. Miro lo que acompaña a α¹₋ₙ α²₋ₘ, con n + m ≠ 0:

- de los A entre sí: [Aₙ, Aₘ] / (nm);
- de los cruces con Lₙ(X), usando [Lₙ, α₋ₘ] = m α₍ₙ₋ₘ₎: Aₙ₊ₘ (1/n − 1/m) = −Aₙ₊ₘ (n − m)/(nm).

Luego **[Aₙ, Aₘ] = (n − m) Aₙ₊ₘ**. Con n + m = 0 entra la masa: [Aₙ, A₋ₙ] = 2n A₀ + número, con A₀ = (H + P)/2. Lo que acompaña a α¹₋ₙ con α̃²₋ₘ da [Aₙ, Ãₘ] = 0.

**El álgebra entera, por lados, sale del cierre.** No hace falta ponerla.

**Una sola velocidad.** Un trozo del interior con otra velocidad v no puede dar Aₙ con energía n, en general. Entra solo en la masa, como e = v × nivel. Entonces [Aₙ, A₋ₙ] = 2n(L₀ + e) + número, y el lado izquierdo no sabe nada de e. Luego e es la misma en todos los estados: ese trozo no vibra. **Rompe la fila 9.** Si v es racional, algunos campos suyos sí casan en energía, pero no en el giro a lo largo: energía vn, giro n; hace falta que los dos sean iguales. No rompe la 4, la 5, la 11 ni la unión en un punto: cada campo tiene su propio plano, con la unión en el mismo sitio.

## 4. ¿Álgebra entera o juego corto?

La cuenta final es (c/12 + k + κ − 2) n³ = (c/12 − 2a) n.

- **n = 1:** el contenido se cancela. Queda **2a + k + κ = 2**. Basta L₀, L±₁.
- **Giro contra peso:** S₋₁u y L₋₁u tienen tabla de normas (k, s; s, 2w). Positiva ⇒ s² ≤ 2kw. Basta L±₁.
- Luego los **costes 1 y 1/2** salen con el juego corto.
- **n = 2:** hace falta para c = 24a. Los contenidos 24 y 12 piden L±₂. Y L±₁ con L±₂ generan todas.

## 5. Las dos manos del gravitón

En D ≥ 5 son un solo grupo de giro: nada que probar. En D = 4: intercambio de un gravitón entre dos cuerdas sin giro, de masas m₁ y m₂, en el polo t = 0. Con p₁·p₂ = m₁m₂ cosh w, la mano +2 da e^{2w} y la −2 da e^{−2w}. Pero sinh w es una raíz cuadrada de una función de la energía: con una mano sola, el choque tendría un corte. «Solo polos» (fila 2) y relatividad (fila 9) piden e^{2w} + e^{−2w}, con la misma fuerza. *La fila 6 lo da también, más corto, si se quiere usar.* Caso raro: una fase entre las dos (carga magnética de gravedad); no la excluyo aquí.

## 6. Pronóstico, antes de leer

La línea 4 sale; 3.1 sale de la 9, no de la 11; 3.2 sale de la 2 y la 9. Falta una frase en la columna exacta de la 11: la energía es una suma de trozos.
