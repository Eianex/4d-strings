# M12: los coeficientes de grado 5 y 6, y si la serie aguanta

Tarea `m12-higher`, `opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs propuestos R8130 a R8139. Sin PR. M12 = 681DC3917E31. En curso.

## Criterios, escritos antes de calcular

1. **Coeficientes.** 27 invariantes: 6 de grado 5 (4 sin campos de torsión, 2 con dos) y 21 de grado 6 (12, 7 y 2 con cuatro). Un valor entra en W si (a) es una forma cerrada con dos repartos que coinciden, o (b) una integral Monte Carlo con error menor del 2 %, dos semillas y dos monomios o repartos distintos del mismo invariante que coinciden en 3σ. Control: el mismo programa sobre un coeficiente ya conocido de grado 5 y otro de grado 6 (M1), y sobre cuárticos de M12. Signos: solo se dan por fijados si dos repartos dan el mismo signo; se cuenta cuántos signos se pueden absorber redefiniendo fases de campos.
2. **Ceros de grado 7 y 8.** Solo cuenta la regla exacta (permutación) o la suma de niveles. La regla del término constante da candidatos, no ceros. Una relación es exacta solo si iguala dos integrales pieza a pieza.
3. **Ceros de F = D = 0.** V < 1e-50 con precisión extendida, todos los campos encendidos salvo que se diga, rangos contados allí. Cuántos números desconocidos entran en F: se cuentan módulo la libertad de reescalar.
4. **Serie bajo control** = en el cero, para cada ecuación F relevante, |términos de grado 8| < |términos de grado 3| y la suma por grado baja de 6 a 7 y de 7 a 8. Si a grado 7 no hay solución, se busca la razón (una ecuación sin término que la compense). Grado 9: el cero sigue si la continuación llega sin apagar campos.
5. Masas y fuerzas solo si sobrevive un cero con la serie bajo control; si no, no se dan.
