# build-end8: cómo acaba la fuerza oculta de D20

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R18220 a R18229 y R18280 a R18289, solo propuestas. *La sección A se escribe y se sube antes de buscar el punto.*

## A. A mano, antes del punto

### A1. Lo que se sabe de SU(8) con un 28 y cuatro antiochos

Textos leídos, no solo los resúmenes.

| Trabajo | Qué dice para N par | Qué clase de argumento |
|---|---|---|
| Csáki, Murayama, Telem, arXiv:2104.10171 (2021) | SU(N−4) de los antifundamentales baja a Sp(N−4); *ningún fermión sin masa* | exacto con supercompañeras y ruptura pequeña; después, continuidad |
| Bolognesi, Konishi, Luzio, arXiv:2101.02601 (2021); con Orso, arXiv:2410.14598 (2024) | una anomalía de signo prohíbe el final con compuestos ligeros | simetrías generalizadas |
| Smith, Karasik, Lohitsiri, Tong, arXiv:2106.06402 (2021) | esa anomalía no existe; hay un camino que llega al final con compuestos | construcción explícita del camino |

*N = 8 no está decidido.* `literature`

El final con compuestos pasa todas las cuentas de anomalías. Sea la carga de A igual a −4 y la de los antiochos F igual a 6. El compuesto A F F es un 10 simétrico de SU(4), con carga −4 + 6 + 6 = 8.

| Cuenta | Arriba | Abajo |
|---|---:|---:|
| SU(4)³ | 8 | 4 + 4 = 8 |
| SU(4)² × U(1) | 8 · 6 ÷ 2 = 24 | 3 · 8 = 24 |
| U(1)³ | 28 · (−64) + 32 · 216 = 5120 | 10 · 512 = 5120 |
| U(1) | 28 · (−4) + 32 · 6 = 80 | 10 · 8 = 80 |

`symbolic`. En D20 los antiochos son (2_R, 2′; 8̄), con cargas eléctricas +1/2 y −1/2. Los diez compuestos tienen entonces cargas −1, 0 y 1. *Ese es el final que mata la cuerda.*

### A2. Lo que añade la cuerda: no hace falta esperar a la fuerza fuerte

1. El contenido de SU(8) en D20 es: fermiones 28, cuatro antiochos y **un 70 real**; escalares **un 28 complejo S** y dos (2_L; 8̄). El 70 no estaba contado en build-nolock. `numerical`
2. S no siente ninguna de nuestras fuerzas. Solo tiene una carga U(1) de las que ya hay que romper. `numerical`
3. Un 28 es una matriz antisimétrica de 8 × 8. Si vale S = v · J, con J cuatro bloques (0, 1; −1, 0), entonces S S⁺ = v² · 1. *Es proporcional a la unidad: SU(8) no pide espejo.* La carga U(1) de S sí hay que compensarla con los otros campos. `symbolic`
4. J deja viva la fuerza Sp(8), de 36 vectores. Los otros 63 − 36 = 27 pesan g · v. `symbolic`
5. **El candado aguanta.** El −1 de SU(8) está en Sp(8). Una carga de 1/2 lleva siempre un número impar de índices de SU(8), y S lleva dos. Encender S no cambia si el número es par o impar. *Con un número impar de índices no se forma nada neutro bajo Sp(8).* `symbolic`
6. Bajo Sp(8) el 8̄ y el 8 son lo mismo. *Por eso los antiochos ya pueden pesar*: 8̄ 8̄ contiene un neutro. En SU(8) no lo contenía.
7. El 28 pasa a 27 + 1 y el 70 a 42 + 27 + 1. El choque de primer orden 28 · 70 · S existe. `numerical`

Si todo eso pesa, abajo queda Sp(8) *sin materia*. Una fuerza pura confina y no tiene fermiones ligeros. **La duda de A1 desaparece: no se elige final, se sale de la pregunta.** El precio es que S esté encendido, y eso se impone.

### A3. Lo que puede salir mal

El punto vive de una regla de orden tres que deja ligeras algunas parejas de color. El producto S⁴ (el pfaffiano) es neutro bajo Sp(8). Si S⁴ no respeta la regla, esas parejas pesan y las fuerzas dejan de unirse. *Hay que elegir puntos donde S⁴ la respete.*
