# core-anti: derivación propia de la fila 6

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. Escrita antes de abrir fuentes. *No es ciega:* he leído las secciones 0 a 4 de core-proof @ 64ec7234, core-pieces @ 6c5acb03 y la frase de core-review19 sobre la fila 6.

**Qué se busca.** Si una partícula X con representación ρ de SO(D − 2) y cargas r la siente alguna fuerza, hay otra Y, de igual masa, con ρ̄ y r̄, volando igual, y esa fuerza la siente.

## Idea

Un choque A + B → A′ + B′ en el que se cambia algo de cargas. Sea k = p_A − p_B′. El choque tiene un polo en k² = −M², y lo hace una cuerda que viaja entre las dos uniones. La cuerda que viaja tiene longitud positiva, |k⁺|.

- k⁺ > 0: A se parte en B′ + X, y X se une luego a B.
- k⁺ < 0: A es más corta que B′ y no puede partirse así. B se parte antes en A′ + Y, e Y se une a A. **Y lleva las cargas opuestas.**

En un choque real k es de tipo espacio: girando el laboratorio se pasa de un caso al otro. La relatividad pide el mismo resultado, luego el mismo polo. **Si X existe, existe Y con la misma masa.**

## Pasos

1. *Una sola función.* U₁ y U₂ son los choques reales con k⁺ > 0 y k⁺ < 0. Una transformación de Lorentz real lleva un abierto de U₁ a U₂. A orden más bajo solo hay polos: la función sigue a momentos complejos, y es la misma en los dos.
2. *Punto del polo.* k_⊥ = 0, k⁺ > 0, k⁻ = M²/2k⁺. A lleva p⁺ real mayor que k⁺ y p_⊥ complejo con p_⊥² fijado por las masas. Si todo es sin masa, p_⊥² = 0 con p_⊥ ≠ 0: hace falta D − 2 ≥ 2. **Aquí entra D ≥ 4.**
3. *Residuo no nulo.* B = B′ y A′ = A, con momentos complejos conjugados: p_A′ = p_A*, p_B = p_A* − k, p_B′ = p_A − k. La energía es hermítica, luego el residuo es Σ_X |V_X|² > 0 si la fuerza siente a X.
4. *El espacio que viaja.* E(k) = lo generado por los vectores V(A → B′ X), al variar A, B′ y p_A. Es un espacio de funciones *antilineales* de X: como representación, funciones lineales de ρ̄ ⊗ r̄.
5. *De k a −k.* El empujón complejo e^{iθK} a lo largo del vuelo, θ de 0 a π, lleva k a −k. K conmuta con SO(D − 2) y con las cargas. Luego E(−k) ≅ E(k). El empujón cambia también p_A⁺ de signo; se devuelve a un valor positivo rodeando el cero, con k y p_⊥ quietos. En D = 4 hay dos familias, p_⊥ ∝ (1, ± i): ninguna de las dos operaciones pasa de una a otra.
6. *Leerlo con k⁺ < 0.* Allí el residuo es Σ_Y ⟨B′|V|A Y⟩⟨A′ Y|V|B⟩: E(−k) son funciones *lineales* de Y. Comparo con 4: **Y lleva ρ̄ ⊗ r̄**, igual masa, y la misma fuerza la siente. ∎

## ¿De dónde sale que solo haya polo si algo viaja?

ρ(z) = Σ± p⁺ ln(z − z_r) dibuja las cuatro cuerdas como tiras de anchura p⁺. Si A y B′ se acercan a distancia x, la unión que los toca está en el tiempo

    τ = k⁺ ln|x| + constante,

y la otra se queda quieta. Con x → 0: si k⁺ > 0, esa unión va muy *antes*; si k⁺ < 0, muy *después*. El mismo cuello largo, recorrido al revés. *Así entra una cuerda de p⁺ negativo: es una de p⁺ positivo que sale.* Si las dos uniones coinciden, el operador no lleva los momentos marcados (fila 12): lo que salga ahí es una potencia fija y no da polos en k².

## Descartes

La prueba habla de las cuerdas que quedan *después* de descartar. No necesita saber cómo se descartó. Comprobación: si g deja a X con fase 1, a Y la deja con fase 1⁻¹ = 1. En el sector N − k el vacío lleva la fase inversa que en el k, porque los dos se unen en algo que g no mueve.

## El mundo que rompe solo la fila 6

Quitar toda cuerda de carga negativa y dejar las neutras y las positivas. Se conserva la carga, las normas son positivas, las vibraciones de X quedan enteras. Con k⁺ > 0 está X; con k⁺ < 0 falta Y. **Rompe también la relatividad.** No hay ejemplo que rompa solo la 6 si valen 2, 9, 11 y 12.

## Control

Y tiene todos los giros con el signo cambiado. El producto de signos cambia en (−1)ⁿ, con n = (D − 2)/2 planos. D = 10: n = 4, misma mano. D = 4: n = 1, mano contraria.
