# build-noexo: tres familias y ninguna carga fraccionaria ligera

*Primera entrega: la parte a mano, antes de construir. IDs reservados R18100 a R18119, solo propuestas.*

## A. A mano

**1. Quién lleva carga fraccionaria.** Sea x la raíz de SU(5) que une color y fuerza débil (la del bosón X, norma 2). Con k_Y = 5/3 y una copia, un estado de momento izquierdo p tiene carga entera, contando el color, si y solo si p·x es entero. En el sector (a, b), de a giros V y b líneas W, p = l + aV + bW. Si x está en la red I que el giro deja quieta:

    p·x = a V·x + b W·x  (mod 1)

La fracción depende solo del sector: *un sector es entero fraccionario o entero sano*. `symbolic`.

**2. La condición a la izquierda.** El giro va solo a la derecha, así que un estado sin masa tiene p² = 2 en todos los sectores. Para una sola operación V:

| 6 V·x | Sectores fraccionarios | Tienen que quedar vacíos | De dónde pueden venir las familias |
|---|---|---|---|
| 3 | 1, 3, 5 | I* + V, I + 3V | sin girar y θ² |
| 2 o 4 | 1, 2, 4, 5 | I* + V, I* + 2V | sin girar (θ³ no distingue manos) |
| 1 o 5 | todos los girados | todos | sin girar |

«Vacío» quiere decir sin ningún vector de norma 2. Con una línea además, basta que no quede ninguno *después* de proyectar. En θ no hay proyección que ayude: con el giro (1,1,2)/6 hay un solo punto, y todo vector de norma 2 es una partícula. `symbolic`.

**3. ¿Hay siempre un punto fijo?** Sí en el caso geométrico: 1 − θ se puede invertir en los tres planos, y θ por la traslación s también deja un punto quieto. Eso *no* obliga a que haya una partícula sin masa: lo decide la norma izquierda. El giro solo derecho no escapa del punto; escapa si la clase izquierda no tiene norma 2.

**4. Lo que frena.** El vacío izquierdo, p = 0, es el que con una oscilación da el gravitón. Reaparece en el sector girado como una deuda fija. Sea n(h) el número de vectores de I* + V con peso h = p²/2:

    orden tres:  n(1) = 81 + 9 n(2/3) − 27 n(1/3)
    orden seis:  n(1) = 36 + n(5/6) + 5 n(2/3) + n(1/2) − 11 n(1/3) − 24 n(1/6)
                 (si 2V y 3V no tienen pesos menores que 1)

Sale de que la función theta de I con fases es una forma de peso 11: tres cúspides o cuatro, y una suma de residuos cero. `symbolic`; comprobado en 14 y 14 desplazamientos de N(E6⁴) − A2, sin fallo. *Un sector girado solo se vacía si tiene estados izquierdos muy ligeros, h ≤ 1/3, o si los tienen θ² o θ³.* Esos estados no son partículas: no casan con la derecha.

**5. Qué la mata, dicho antes de construir.** a. Ningún V, en la lista completa de la red, vacía los sectores fraccionarios. b. Los vacía, pero nuestras fuerzas quedan sin familias. c. Hay familias, pero no tres.
