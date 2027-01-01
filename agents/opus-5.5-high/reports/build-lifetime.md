# build-lifetime: ¿importa la caída, o el vacío dura bastante?

*Entrega en curso. La parte A está escrita a mano y subida antes de poner los números de 73.*

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18526 a R18529 y R18620 a R18629, solo propuestas. Un autor, sin lector.

## A. A mano, antes de los números

**A1. El potencial, con g a la vista.** M_s² = 1/α'. Campos complejos canónicos. φ es el conjunto de neutros, con pesos uᵢ que suman 1, y χ el escalar suelto:

    V = g² [ μ |χ|² + K |χ|² |φ|² + q |χ|⁴ + p |φ|⁴ ]

- μ es la masa² de χ por un lazo, en unidades de g² M_s². *La masa² de 73 es, pues, 0,080 g² M_s², no 0,080 M_s².*
- p es el freno de φ: 1/2 para un campo solo, 0 en una dirección plana.
- K, q y p salen a nivel árbol. Por eso g² es factor común, y el tamaño en que χ se vuelve negativo, φ² = μ/|K|, no depende de g. `symbolic`

**A2. La dirección más empinada.** Sea R² = |φ|² + |χ|², y s la parte de χ. El campo real canónico es x = √2 R. Entonces V = −(λ/4) x⁴ + (m²/2) x², con

    λ = g² f,   f = máximo en s de [ |K| s(1 − s) − q s² − p (1 − s)² ],   m² = g² μ s

- en dirección plana (p = 0): f = K² / 4(|K| + q);
- f > 0 exactamente cuando |K| > 2√(pq), que con p = 1/2 es el límite √(2q) de la prueba de la caída. `symbolic`

**A3. La acción sin masas.** x(r) = x₀ / (1 + λ x₀² r²/8) da S = 8π²/(3λ) para cualquier x₀. `literature`, Fubini y Lipatov; no he abierto los artículos, lo compruebo por sustitución en el programa

**A4. Dos cotas.** Para un perfil cualquiera, sea T la parte de gradientes y W la integral de V. Al cambiar el tamaño por a, S = a² T + a⁴ W. Si W < 0, el punto estacionario da

    S = T² / (4 |W|)

- *Por arriba:* la acción del rebote es el mínimo de T²/4|W|. Cualquier perfil de prueba da una cota superior de S, o sea, una vida como mucho así de larga.
- *Por abajo:* si V ≥ −(λ/4)|x|⁴ en todas las direcciones, con λ la mayor de todas, |W| solo puede ser menor que sin masas. Entonces S ≥ 8π²/(3λ). Vale para el potencial de cuarto orden entero, no fuera de él. `symbolic`

**A5. Qué hacen las masas positivas.** Suman a W un término positivo. En un perfil de altura x₀, el aumento relativo de S es del orden de 12 (m²/λ)(L/x₀²), con L un logaritmo de orden 1 a 3. La acción baja hacia 8π²/3λ solo si x₀ → ∞. *El rebote se va a campos grandes.* Ahí el cuarto orden deja de valer. Por tanto hay que calcular S(x₀): la acción mínima con campos que no pasan de x₀. `heuristic` en el tamaño, exacto en el sentido

**A6. La acción necesaria.** La desintegración esperada en el volumen observado es (M_s/H₀)⁴ e^(−S), salvo un factor. Así S > 4 ln(M_s/H₀). En la cuerda heterótica M_s = g M_Pl/2, con M_Pl = 2,4 · 10¹⁸ GeV reducida. Con g ≈ 0,63, M_s ≈ 7,6 · 10¹⁷ GeV, y H₀ = 1,4 · 10⁻⁴² GeV:

    ln(M_s/H₀) ≈ 138,   S necesaria ≈ 4 · 138 ≈ 550

El factor de delante cambia esto en unas pocas decenas como mucho. `heuristic`

**A7. El umbral, antes de mirar 73.**

    λ < 8π² / (3 · 550) = 0,048,   o sea   g² f < 0,048

| 1/α | g² = 4πα | f máximo | |K| máximo en dirección plana, q = 1/4 |
|---:|---:|---:|---:|
| 20 | 0,628 | 0,076 | 0,46 |
| 25 | 0,503 | 0,095 | 0,54 |
| 32 | 0,393 | 0,122 | 0,64 |
| 40 | 0,314 | 0,152 | 0,75 |

Por debajo de ese f, el vacío del origen dura más que el universo *sea cual sea la masa*. Por encima, decide S(x₀), y hay que mirar a qué campo vive el rebote.

**A8. Cuándo vale el cuarto orden.** A nivel árbol los campos entran siempre como gφ/M_s. El sexto orden, comparado con el cuarto, es del tamaño de g²φ²/M², con M la masa de los estados pesados que se intercambian, en unidades de M_s. Hace falta g² x₀² bastante menor que M². `heuristic`

**A9. El vacío no está en el origen.** Si los neutros están encendidos con |φ|² = P₀, la masa² de χ baja a g²(μ − |K|P₀) y aparece un término cúbico. En cuatro dimensiones, con un cúbico, S cae a cero cuando P₀ llega a μ/|K|, y el rebote vive en campos pequeños. *Cerca del borde la cuenta de cuarto orden sí decide.* Espero un P₀ máximo algo menor que μ/|K|.
