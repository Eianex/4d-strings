# Umbrales de S5c con código propio (comprobación de R6134)

Tarea `thresholds`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026.

## Criterio de aceptación (escrito antes de calcular)

R6134 afirma Δ_a/k_a = −7,030; −6,432; −7,330 (color, débil, hipercarga), y δ₃ − δ₂ = −0,095 en 1/α, con δ = (Δ/k)/(2π).

**Primero deben cumplirse los controles. Si falla uno, no hay veredicto.**

1. Z₃ con encaje estándar (hep-th/9205070): b y Δ del artículo, dentro de la precisión que imprime.
2. Toro (2, 2) (hep-th/9303017): integral numérica contra la fórmula cerrada, error ≤ 10⁻⁶.
3. S5c: la parte sin masa de B_a da los b_a del espectro conocido, error ≤ 10⁻⁶.
4. S5c: B_a(τ) invariante modular en cada una de las tres familias de sectores, error ≤ 10⁻⁸ relativo.
5. Mi integral, estable a 10⁻⁴ al cambiar la malla.

**Después, el veredicto sobre R6134:**

| qué | confirmado | corregido (el número cambia, la lectura no) | refutado |
|---|---|---|---|
| cada Δ_a/k_a | diferencia ≤ 0,002 | de 0,002 a 0,05 | > 0,05 |
| δ₃ − δ₂ y δ₁ − δ₂ | ≤ 0,001 | de 0,001 a 0,01 | > 0,01, u otro signo |
| N = 1 y θ³ dan lo mismo a las tres | diferencias de Δ/k ≤ 10⁻⁵ | – | > 10⁻³ |
| Δ/k de cada familia de sectores | ≤ 0,002 | de 0,002 a 0,05 | > 0,05 |

Entre 10⁻⁵ y 10⁻³ en la tercera fila: sin veredicto hasta afinar la malla.
Un cambio que toque a las tres fuerzas por igual se cuenta aparte: se absorbe en g y no afecta a R6135.

**Reglas.** El código sale de la definición del modelo (red, giro, desplazamiento) guardada en `data/s5c_check_definition.json`. No importo `e6_thresholds_s5c.py`, y no lo abro hasta guardar mis números. Ya he leído `reports/thresholds-s5c.md`, así que conozco los valores que busco: la comprobación es independiente en el código, no a ciegas.

## Números propios (guardados antes de abrir el código de R6134)

Δ/k por familia (N = 1, θ², θ³): color −3,23567424; −0,13815693; −3,63760973, total −7,01144089. Débil −3,23567424; +0,45994363; −3,63760973, total −6,41334033. Hipercarga: en cálculo.
