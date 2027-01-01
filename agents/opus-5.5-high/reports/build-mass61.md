# build-mass61: masas a un lazo de la cuerda 61 en la esquina t = 4 de su módulo exacto

(En curso. La sección A y las condiciones se escriben y se suben antes de calcular.)

## Condiciones, escritas antes de calcular

1. **Prueba obligatoria.** El programa nuevo ha de dar, en la esquina, +0.0462 g²M_s² para el módulo (segunda derivada de la energía exacta, build-exactmin) y lo mismo para los campos nuevos ±β de la caja 0, que están en el mismo triplete de SU(2)_3. Tolerancia 0.002. Si falla, no se usa ninguna otra masa.
2. **Controles de cada masa.** La suma entera, función de la posición z y de τ, ha de ser periódica en z e invariante bajo τ → τ + 1 y τ → −1/τ; la columna «polo» ha de ser pequeña; dos mallas han de coincidir en signo y a 0.003.
3. **Pasa** si la media de la masa² de los cuatro campos iguales (15 y 15-bar de SU(6)) es negativa y más negativa que la de todo campo que siente nuestro color, débil o carga.
4. **Abierta** si los 15 son negativos y cae antes algo neutro que puede caer con ellos sin tocar nuestras fuerzas.
5. **No pasa** si los 15 tienen masa² positiva (en la esquina no se encienden solos), o si algo cargado bajo lo nuestro cae antes.
6. Lo que no se pueda calcular se dice, con lo que falta.

## A. A mano, antes de calcular

A1. **El giro en la esquina no se puede escribir como traslación.** Una traslación de la red izquierda deja en pie las 22 corrientes ∂X: el rango sería 22. El rango contado en la esquina es 20 (build-corner). Luego no hay marco en el que el giro sea traslación a los dos lados, y el camino (a) del encargo queda cerrado sin calcular. [argumento exacto, condicionado al recuento del rango]

A2. **Un segundo módulo exacto hecho con los 15 no está garantizado.** Un campo exacto es un producto (suma de corrientes izquierdas que conmutan) × (corriente derecha). El 15 es una suma de tres imágenes bajo el giro, V = (V₀ + V₁ + V₂) ÷ √3, con R² = 5/3 y parte en el plano u² = 1/3 girada 120° de una a otra. El producto entre dos imágenes es 5/3 − 1/6 = 3/2, no entero: las corrientes de dos imágenes no son locales entre sí y el argumento de corrientes que conmutan no se aplica. D = F = 0 a orden cúbico no lo sustituye. El camino (b) no da la masa. [argumento]

A3. **Camino nuevo, sin operadores de giro para las cajas 0 y 6.** En un plano girado un tercio, la función de dos puntos de e^{iuX} depende solo de |u|²: es F^{3|u|²/2}, con F la del peso fundamental de SU(3), que se conoce porque en SU(3) ese giro sí es una traslación. Al mover el módulo, u² y v² bajan lo mismo, δ. Por tanto, en los 128 sectores girados, función en la esquina = función en el origen × |F_j|^(−3δ), con j = imagen relativa (0, 1, 2). En los otros 16 sectores la esquina es la suma sobre la red inclinada. Los 15 tienen δ = 1/3; los ±β, δ = 4/3; los campos sin carga en el plano, δ = 0: para ellos solo cambian los 16 sectores. [deducción]

A4. **Singularidad nueva.** Entre imágenes distintas la función crece como |z|⁻³, no como |z|⁻⁴; es una potencia impar, sin logaritmo, y se integra por su parte finita. No da término de contacto. [deducción]

A5. **Cajas 2 y 4.** Sus campos son operadores de giro también en el plano izquierdo. Su función de dos puntos en la esquina es la del origen por el cociente de dos sumas clásicas sobre una superficie de tres hojas. Se intenta después de los 15; no es necesaria para la condición 5. [plan]

A6. **Media de la dirección de cuatro campos.** Con tamaños iguales, la masa² de la dirección es la media de la del 15 y la del 15-bar. [exacto a orden cuadrático]

A7. **Qué espero.** No tengo argumento para el signo de los 15. Lo digo antes de calcular.
