# build-exact73: ¿qué campo se enciende primero en la cuerda 73?

*Entrega en curso. La parte A está escrita a mano y subida antes de calcular.*

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18613 a R18619 y R18630 a R18639, solo propuestas. Un autor, sin lector.

## A. A mano, antes de calcular

**A1. La cuerda como madre más un signo.** La cuerda de t es la de t² (con supercompañeras) dividida otra vez por t, de orden dos sobre ella. La cuenta de un lazo tiene cuatro trozos:

- (1,1): la madre. Da cero a la masa, salvo la traza anómala;
- (1,t): los cajones pares, con el signo metido. Es lo que la regla llama parte ordinaria;
- (t,1) y (t,t): los cajones impares.

Los tres últimos son la misma función vista desde tres sitios: τ, −1/τ y 1 − 1/τ. Vale igual para h de orden seis, con h² de madre, y para t de orden doce.

**A2. De dónde sale el 8.** La regla mira solo los estados sin masa: el valor de esa función en los extremos. Si en una diferencia de masas los dos extremos dan el mismo valor c, los tres trozos suman

    c (pares) + 2c (impares) = 3c.

En las 75 cuerdas la parte ordinaria de m²(T) − m²(H) es 4. Entonces los impares deben dar 8, y el total 12. *Es lo que sale.* El 8 no es otro efecto: es el mismo 4 contado dos veces más. `heuristic`: que los dos extremos coincidan no lo he demostrado; solo lo que se sigue de ello.

**A3. Predicción para la 73.** La pareja que se puede comparar es la de un mismo cinco:

| cinco | triplete | Higgs | parte ordinaria de T − H |
|---|---|---|---:|
| B + D | T₂′ (u₁e₃, u₃e₁) | H₁ (Q₂u₃) | 6 − 2 = 4 |
| A + D | T₁′ (u₂e₃, u₃e₂) | H₂ (Q₁u₃) | 6 + 14 = 20 |

Si A2 vale, los impares darán 8 y 40, y los totales serán 12 y 60. Si no salen, A2 es una casualidad del orden seis. T₃ no tiene Higgs en su cinco (A + B): no hay predicción para él.

*Ya se ve que la diferencia no puede ser un número fijo en la 73:* la parte ordinaria es distinta en las dos parejas.

**A4. Comprobación prevista del programa.** La misma suma, solo con las potencias pares de t, es la madre: un escalar sin traza anómala debe dar masa cero.
