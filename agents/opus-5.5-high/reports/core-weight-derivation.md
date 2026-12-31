# core-weight: derivación propia, escrita antes de leer el añadido de Astra

*Aviso:* la escribí después de leer core-nobind (59e013dd) entero, no antes. Es una segunda cuenta a mano, no una cuenta a ciegas. El añadido de Astra no lo he abierto todavía; el coordinador me ha adelantado su idea en una línea (una fuerza lineal diminuta).

Unidades de la cuerda; d = D − 1; H = Σ√(pᵢ² + mᵢ²) + U.

1. **Suelo.** Kato: |pᵢ| ≥ c/|xᵢ − xⱼ| con las demás quietas; promedio sobre los N − 1 vecinos: Σ|pᵢ| ≥ (2c/(N − 1)) Σ_pares 1/r. Si U ≥ −κ Σ min(1, r^(3−D)), entonces −U ≤ ε Σ|p| con ε = (N − 1)κ/2c. Y √(p² + m²) − ε|p| ≥ m√(1 − ε²). **Sale**, para todo N y D ≥ 4. Sin masas el suelo es 0.
2. **Techo.** Peso ≤ Σm. Pongo las piezas lejos: hace falta que U → 0. *El suelo U ≥ −κ… no lo da.* Con U = σr, σ > 0, el suelo se cumple con κ = 0 y el techo falla: por escala, dos piezas sin masa pesan √σ × número y miden 1/√σ. En cualquier D, y tan débil en la cuerda como se quiera.
3. **Consecuencia lógica.** El protón se excluye por el *techo*, no por el suelo. El techo es la frase «los quarks se pueden separar gratis» = «no hay confinamiento». Kato, Hardy y ε no trabajan ahí.
4. **Lo que sí añade T1b.** El techo solo dice que el más ligero pesa Σm. T1b, con U → 0 y pendiente acotada, dice que tampoco hay cuerpo exacto *por encima*. Rehecho (virial, Hardy, raíz monótona, r = 1 lo peor si D ≥ 5): **sale**. También usa la pendiente a distancia larga, o sea, otra vez que no hay cuerda de color.
5. **¿g² = 4π es «lo peor débil»?** Es un número de D = 4. En la cuerda heterótica, 1/α = V/g_s² con V en celdas (2π)^(10−D): g² = 2(2π)^(D−3) g_s²/V en unidades de √α′. Eso es 4π g_s²/V *solo si la longitud es 2π√α′*. Si la fuerza se corta en √α′, con g_s = 1 sale ε > 1. Hay que decir el corte.
6. **Sección 4B.** Rehechos 3 a 7: T con 2q vecinos, ∫₁^∞ s^(−d−2)(s − 1)^d ds = 1/(d + 1); solape ≤ 2q (desigualdad estricta); resto 2e/T; Tᵢ ≤ 5δᵢ; álgebra final. **Salen**, si el corte suave da e ≤ 4A·d·vol, que compruebo por programa. *Para tres quarks no se usa nada de esto.*
7. **Sección 4C.** «Si ninguna pieza tiene un vecino a menos de R» no es una propiedad de un cuerpo cuántico: su onda siempre tiene algo de probabilidad de cerca. Vale para ondas *recortadas* a esa región.
