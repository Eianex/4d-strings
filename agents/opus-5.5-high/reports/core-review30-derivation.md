# core-review30: deducción propia, escrita antes de leer core-shift y core-review29

*Leído antes de escribir esto: el encargo, las reglas y core-proof @ 64ec7234 (secciones 0 a 4). No leídos todavía: core-shift @ 610441fa y core-review29 @ a828271b; de ellos solo conozco las frases del encargo. Por eso no es una deducción a ciegas de 4.2 y 4.3: es una ruta distinta, con el texto actual a la vista.*

## 1. ¿Puede pagar algo que no sea B?

Primer orden de un bucle. S₀ = acción de orden más bajo, invariante bajo las transformaciones ordinarias δ₀ (esto es (A0)). Γ₁ = términos locales nuevos. δ₁ = corrección de las transformaciones. Hace falta

> Anomalía(λ) + δ₀Γ₁ + Σ_Φ δ₁Φ · E(Φ) = 0, con E(Φ) = δS₀/δΦ.

**Dónde se mira.** Orden λ·A⁴ con los demás campos a cero (escalares, fermiones, B, h). La anomalía es λ ε ∂A∂A∂A∂A: 4 derivadas + 4 vectores = 8 vectores, y ε tiene 8 huecos. *No queda ningún vector para un producto escalar.*

**Γ₁.**
- Con un escalar, un fermión o h: δ₀ es lineal en ese campo, que sigue presente. A cero, no cuenta. *Vale para cualquier potencia de escalares: basta que Γ₁ sea regular en φ = 0.*
- Solo vectores: contactos. Mueven la anomalía entre patas; su suma no cambia.
- Un B: δ₀B = dΛ + ω₂, con dω₂ la variación de k₃ tr C² + k₂ tr W². Queda B∧Y₆ con Y₆ cerrado e invariante: Y₆ = α tr C³ + términos con U(1). Paga (k₃ tr C² + k₂ tr W²) α tr C³.
- Dos B: tras una variación queda un B. No cuenta.

**δ₁Φ·E(Φ), con E sin ε.** Si E(Φ) contiene un producto escalar hacen falta 10 vectores: no entra. Sin producto escalar, E(Φ) lleva exactamente sus índices libres:

| Φ | E(Φ) sin producto escalar | Qué sería | Por qué no está en S₀ |
|---|---|---|---|
| escalar | constante, V′(0) | el vacío no está en calma | es un vacío |
| vector | A_ν | masa de la fuerza | la fuerza no tiene masa |
| vector | ∂_ν(escalar) | desplazamiento de orden cero | (A0); además φ = 0 |
| B | F_μν de un U(1) | masa de B | B no tiene masa |
| h | η_μν V(0), A_μA_ν | energía del vacío, masa | espacio plano, sin masa |
| fermión | lleva un fermión | – | a cero |

*No he usado el número de derivadas de S₀: vale con todas las correcciones de la cuerda al orden más bajo.*

**δ₁Φ·E(Φ), con E de un término con ε en S₀.**
- B∧X₆ en S₀: δ₀ da (k₃ tr C² + k₂ tr W² + …)∧X₆ = 0. Los polinomios no tienen divisores de cero y k₃ ≠ 0: X₆ = 0. *Así B entra una sola vez: desplazamiento de orden cero por vértice de un bucle.*
- X₈(F) con coeficiente constante: derivada total, E = 0. Con h: la variación de p₁ lleva una curvatura, cero en plano.
- φ·X₈, por ejemplo φⁱ Wⁱ tr C³: E(φ) = X₈ gasta los 8 vectores, y δ₁φ solo puede ser una constante, c(λ). **Este es el único peligro: δ₁φⁱ = λⁱ pagaría exactamente.** Es el escalar que la W absorbe.
  - Color: no hay escalares sin masa con color, y un octete no da un número neutro: c(λ_C) = 0 también por el argumento siguiente.
  - Cierre del álgebra en φ = 0: c([λ, μ]) = T(λ)c(μ) − T(μ)c(λ). *Lema de Whitehead:* para un grupo semisimple, c(λ) = T(λ)v. Eso es correr el vacío φ → φ + v, y se quita con esa redefinición. En el triplete, δφⁱ = λⁱ daría 2 en vez de 1 en el cierre.
  - Para un U(1) sí sería posible: es el mecanismo conocido. Pero λ aquí es de color o de la débil.

**Resultado 1.** *Con (A0), solo paga B, y paga (k₃ tr C² + k₂ tr W²)·α tr C³.* La hipótesis (E) no hace falta: la sustituye (A0) más Whitehead. Lo que (A0) excluye es un término como H/|H|, que no es regular en H = 0.

## 2. Color sin {G, G} = 2T

Las corrientes de color conmutan con el giro propio (el gluon blando no lee el espín, Lema 3). En un lado de 12, en D = 8, viven en lo que sobra: contenido 12 − 6 − 3 = 3.
1. SU(3) de nivel k ocupa 8k/(k + 3): k = 1 da 2; k = 2 da 16/5 > 3. Así k = 1, y los pesos mínimos son 0 (neutro) y 1/3 (triplete); el octete aparece con peso 1.
2. Estados sin masa de un lado de 12 (peso total 1/2): vector 6 con interior 0; escalar con interior 1/2; espinor 4 o 4̄ (peso 3/8) con interior 1/8.
3. Por tanto el vector y los espinores son neutros de color, y el escalar es 1, 3 o 3̄, nunca octete.
4. **12 + 12.** Gluon = vector: 6 × escalar (neutro × no octete) o 4 × 4, 4̄ × 4̄ (neutro × neutro). No hay octete. Fuera.
5. **24 + 12.** En el lado de 24 no hay espinores. 6 × escalar: el octete tendría que venir del lado de 12: no. Queda escalar de peso 1 en el lado de 24 × 6 en el de 12. *El gluon es siempre una corriente del lado de 24.*
6. **24 + 24.** Giros enteros en los dos lados; un quark gira 1/2. Fuera por F1, con el Teorema 1 y la fila 8.

**k₃ ≠ 0.** B y el gravitón son el mismo producto 6 × 6. El trío (gluon, gluon, 6 × 6) es (lado izquierdo)·(lado derecho); el izquierdo es la norma de la corriente por un momento. La gravedad tira del gluon, luego los dos factores no son cero, y tampoco su parte antisimétrica.

**Resultado 2.** *El Lema 9 no hace falta.* Se usa en su lugar: contenido de una corriente (Sugawara) y pesos de SU(3) de nivel 1.

## 3. El paso entero

F1 quita 24 + 24. Sección 2 quita 12 + 12. En 24 + 12: F3 da b = 0; F2 da N ≠ 0; la suma es N tr C³ tr W²/12 (y 0 en tr C³ tr C²). Por el resultado 1, k₃α = 0 en tr C³ tr C², así que α = 0 y N/12 queda sin pagar. Contradicción.

**Hipótesis:** Teorema 1 con sus filas; Lema 3; filas 5, 6, 7, 8, 9, 13; F1, F2, F3; (A0) con la fuerza débil sin masa en el punto φ = 0. F4 entra solo para decir que ese punto existe cerca de nuestro mundo.
