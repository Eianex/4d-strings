# build-w0: el número que une gravedad y materia en un vacío (W)

*(resumen y página para el propietario: al terminar; la sección A se escribe y se sube antes de leer ningún W)*

## A. A mano, antes de leer ningún número

**Qué es W.** Una suma de productos de campos, W = T₁ + T₂ + … Cada T es (fuerza del choque) × (campos). Un equilibrio con supercompañeros pide que la pendiente de W en cada campo sea cero (F = 0). El valor de W que queda da la masa del gravitino, m = e^(K/2) · |W| ÷ M_P².

**Paso 1. Una cuenta por campo.** Campo × pendiente = 0 para cada campo a. Eso dice: la suma de los productos que llevan a, contando cuántas veces lo llevan, es cero.

    para cada campo a:   Σ_j n(j,a) · T_j = 0        n(j,a) = veces que el producto j lleva el campo a

**Paso 2. Pesos.** Se da a cada campo un peso q_a, el que se quiera. El producto j pesa p_j = Σ_a n(j,a) q_a. Entonces Σ_j p_j T_j = 0, y restando de W:

    W = Σ_j (1 − p_j) · T_j

**Paso 3. La condición exacta** (`symbolic`, dos líneas). Hay pesos con p_j = 1 para todos los productos encendidos ⇒ W = 0. Si no los hay, existe una combinación de los productos, con coeficientes c_j, que no contiene ningún campo (Σ_j c_j n(j,a) = 0) y cuya cuenta Σ_j c_j no es cero. Son las dos caras del mismo teorema de álgebra lineal.

- *W puede ser distinto de cero solo si el mismo producto de campos se puede formar de dos maneras con distinto número de choques.*
- Ejemplo: (UUU) · (ttt) = (UUU ttt). A la izquierda dos choques, a la derecha uno. Σc = 1 + 1 − 1 = 1.
- La cuenta: rango de la tabla n(j,a), y rango de la misma tabla con una columna de unos. Iguales ⇒ W = 0. Distintos ⇒ W permitido.
- Contiene lo que ya decía la parte 444. Un solo producto de otro peso, con sus campos independientes de los demás, no forma ninguna combinación nueva: F = 0 lo apaga y W = 0. Hacen falta dos ligados entre sí.
- Vale a primer orden y a todos, porque usa F = 0 y no el tamaño de los campos. Es condición necesaria para W ≠ 0; que sea suficiente depende de que haya equilibrio con D = 0.

**Paso 4. Cuerdas de tres giros, M65.** U = campo sin girar, uno por plano (U₀, U₁, U₂); t = campo girado; q = campo del otro giro, el de orden dos.

| productos encendidos | pesos que dan 1 a todos | W |
|---|---|---|
| solo ttt·Uⁿ, cualquier n | t = 1/3, U = 0 | 0 a todo orden |
| solo productos de U de tres campos | U = 1/3 | 0 |
| ttt y UUU, sin mezclas | t = U = 1/3 | 0 |
| ttt, UUU, y ttt·UUU | no hay: 1 + 1 ≠ 1 | permitido |
| ttt·Uⁿ y seis t con U | no hay: seis t pesan 2 | permitido |

**Paso 5. La regla de fases no lo impide.** Girar solo el plano i multiplica U_i por ω = e^(2πi/3), W por ω, y cada t por una potencia de ω según su esquina. Con U₀, U₁ y U₂ encendidos la regla está rota por los propios valores, y W ∝ U₀U₁U₂ × (invariante) está permitido. Solo si una combinación de esos giros y de las cargas deja quietos todos los valores, W = 0 por fases. (`symbolic` para M65.)

**Predicción para los 558 vacíos.** En la tabla de M65 los productos UUU de tres campos no son cero (son 1224 productos de tres campos; 369 son UUU y 369 son ttt). Por tanto:

1. Donde la cuenta de rangos dé iguales, |W| tiene que ser cero dentro del error.
2. Con peso 1/3 para todos los campos: los productos de tres pesan 1 y los de seis pesan 2. Luego en cada vacío W = −W₆ y W₃ = −2 W₆, donde W₃ y W₆ son las dos partes de la suma. Es una comprobación exacta, sin libertad.
3. W no será cero en general. Tamaño: el de los choques de seis, W ~ k₆ · v⁶, con v el valor típico. A 1/α = 14.5, W ÷ M_P³ ≈ 0.09 · Ŵ, con Ŵ en las unidades del cálculo; para v entre 0.2 y 0.4 sale de 10⁻⁵ a 10⁻³. No 10⁻⁸.

**Qué cuenta como fallo.** Un vacío con rangos iguales y |W| mayor que su error; o W₃ + 2 W₆ distinto de cero por encima del error.

**Precisión.** Los puntos guardados tienen F ≲ 10⁻¹¹. Se afinan hasta F ~ 10⁻¹⁴ antes de leer W. El error de W es a lo sumo Σ_a |φ_a F_a| más el redondeo de la suma de los |T_j|. Por debajo de eso, "cero" significa "cero dentro del error".
