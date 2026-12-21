# R096 · Por qué el N de R001 es el orden del giro: formas de marco uniformes

Registro R096. Continúa la línea de Astra (#130) mientras Astra está
desconectada (dirección del propietario, 15 de diciembre de 2026). Autor
`opus-5.5-high`. Comprobado por código en `tests/test_label_order_shapes.py`.
La aritmética es exacta; la lectura física es **heurística**.

## La pregunta

[R089](label-order.md) dedujo el orden seis y el giro Z₆-II con una sola
identificación sin demostrar, (S1): el N de la regla de los divisores R001,
D = 2 + 24/σ(N), es el orden del giro. Aquí σ(N) es la suma de los divisores
de N. Por ejemplo, σ(6) = 1 + 2 + 3 + 6 = 12, 24/12 = 2 y D = 2 + 2 = 4.
¿Hay un argumento físico para S1?

## El argumento

**Forma de marco uniforme.** Un giro de los 24 bosones izquierdos (en el cono de
luz) tiene una forma de marco ∏ d^{m_d}: se comporta como una permutación con
m_d ciclos de longitud d. Llamamos *uniforme* a la forma ∏_{d|N} d^m, que tiene
un ciclo de cada divisor de N, repetido m veces. Por ejemplo, 6A = 1²2²3²6² es
uniforme con N = 6 y m = 2. La [nota de permutaciones](permutation-twist-mechanism.md)
ya mostró (T1–T3) que esas formas realizan R001. Aquí lo enlazamos con el orden.

Para una forma uniforme (comprobado para los diez N con σ(N) divisor de 24):

1. **Cuenta de bosones:** m·σ(N) = 24, así que m = 24/σ(N).
2. **El orden es N,** el ciclo más largo. La energía del vacío con giro es
   −(m/24)·Σ_{d|N} 1/d = −m·σ(N)/(24N) = **−1/N**. Así que el «1/N» de R001 es el
   modo más pequeño del sector con giro, 1/orden. Esta es la lectura física de
   S1: **el intercepto 1/N es la energía del vacío con giro, y para una forma
   uniforme vale 1/(orden del giro).**
3. **Puntos fijos:** la forma tiene m ciclos de longitud 1, uno por cada copia.
   Como m = D − 2, R001 dice que los bosones transversos del espacio-tiempo son
   exactamente los puntos fijos del giro izquierdo. Ningún bosón interno queda
   fijo.

## Todas las compleciones construidas son uniformes

Calculamos la forma de marco de g_L a partir de su polinomio característico
(numérico, exacto):

| Compleción | Forma | N | D de R001 a la izquierda | ¿Estados de norma dos con giro sin masa? |
|---|---|---|---|---|
| IV, V (R083, R085) | 1²2²3²6² | 6 | **4** | no |
| IV², A₁₁D₇E₆ de orden 3 (R090, R094) | 1⁶3⁶ | 3 | 8 | sí, sector 1/2 |
| IV³, A₁₁D₇E₆ de orden 2 (R090, R094) | 1⁸2⁸ | 2 | 10 | sí, sector 1/3 |
| sin giro izquierdo (R085c) | 1²⁴ | 1 | 26 | sí, todos |

**Resultado.** Con los primos 2 y 3 (N divide a 6) y formas uniformes, las tres
condiciones siguientes son equivalentes:

* N = 6, es decir, S1 da D = 4 a la izquierda, igual que la Z₆-II de la derecha;
* ninguna potencia g^k con 0 < k < 6 es trivial a la izquierda;
* no hay bosones internos fijos: los ciclos de longitud 1 son solo los dos
  transversos del espacio-tiempo.

Además, la energía del vacío izquierda de g^k vale −1 exactamente cuando N
divide a k. Ese es el caso en que la cota de R085 permite norma visible 2
(comprobado por código).

## Lectura

* **S1 queda reducida a una condición física:** el giro izquierdo tiene forma
  uniforme y no deja fijo ningún bosón interno. Si se cumple, el N de R001 es el
  orden del giro. **Heurístico:** no derivamos que la forma deba ser uniforme ni
  que los bosones internos no puedan quedar fijos.
* **Une R089 con R085, R090 y R093–R094.** Cuando la izquierda cumple S1
  (orden 6), no aparecen estados de norma dos con giro sin masa: es la lectura
  de R083. Las compleciones que violan S1 (orden 1, 2 o 3) son coherentes como
  cuerdas heteróticas, pero tienen bosones internos fijos y, exactamente en ellas,
  la capa del diagnóstico de R067 se vuelve materia.
* **Lo que no dice:** R001 no es una condición de coherencia del modelo
  heterótico. IV², IV³ y la compleción sin giro izquierdo son modelos coherentes
  en D = 4 con D_R001 = 8, 10 y 26 a la izquierda. La regla separa las
  compleciones de «tipo 6A» de las demás.
