# ¿Familias impares solo si F/2 es raíz? (Z2 × Z6-II)

`opus-5.5-high`, tarea odd-families, 24 de diciembre de 2026. En curso.

## Criterio de aceptación, escrito antes de calcular

Λ = cargas (rango 14) de la teoría N = 4 que deja x; I′ = su red dual (desplazamientos espectrales). F ∈ I′, F² = 4, es el
vector de la hipercarga. «Raíz» = F/2 es carga de un vector sin masa de esa teoría.

**Enunciado R.** Modelo Z2 × Z6-II con x en reposo a la derecha, N = 1, niveles (2, 2, 10/3), lectura fuera de SU(5), sin exóticos
netos y (Q, u, d, L, e) = (N, N, N, N, N). Si F/2 no es raíz, N es par.

1. **Fórmula módulo 2.** Antes de probar R hay que tener la paridad de N como cuenta de vectores de norma 1 por sector, derivada a mano.
   Se comprueba en modelos guardados y en una muestra nueva. Un solo fallo la tumba.
2. **Demostración:** cada hipótesis escrita, cada paso symbolic. Debe fallar, y se dirá en qué paso, dentro de SU(5) y cuando F/2 es
   raíz. Se contrasta con datos que no se usaron para encontrarla (semillas nuevas).
3. **Contraejemplo:** N impar, F/2 no raíz, y el motor exacto igual al índice.
4. **Qué parte usa la completitud:** se mide si Q neto impar aparece con F/2 no raíz cuando la hipercarga es anómala (k ≠ 0).
5. **Otras clases.** El par (3, 2, −5/6) y la condición «F/2 raíz» se miran en espectros publicados de Z6-I, Z3 × Z6 y a2cubed ANTES de
   afirmar un enunciado común. Si no hay enunciado común se dice cuál es el contraejemplo.
6. Si no hay ni prueba ni contraejemplo: qué dirección está demostrada, qué reducción queda y con cuántos datos.

## Enunciado corregido, escrito antes de la prueba con datos nuevos

La exploración (semillas 11, 21–24 en Z2 × Z6-II; 41–43 en Z2 × Z6-I; Z6-I con inicios 5 y 7) sugiere una regla mejor que R. Sin exóticos
netos el contenido es (Q, u, d, L, e) = N(1, 1, 1, 1, 1) + k(0, −1, 1, −2, 1). «X presente» = hay un campo quiral sin masa de carga ±F/2,
el par (3, 2, −5/6), en cualquier sector.

**Regla S** (fuera de SU(5), N = 1, giros Z6-I, Z6-II, Z2 × Z6-I y Z2 × Z6-II): k es par, y
(a) si X está presente, k ≡ 0 mod 4; (b) si N es impar y X está ausente, k ≡ 2 mod 4.
Consecuencia: **N impar con k = 0 exige X.**

Prueba con datos nuevos: semillas 51–56 en Z2 × Z6 y otros desplazamientos de Z6-I. Un solo caso en contra la tumba. En Z3 × Z6 y a2cubed
la consecuencia es falsa: hay modelos publicados con tres familias y sin X (A6; 76 de los 78 contenidos).
