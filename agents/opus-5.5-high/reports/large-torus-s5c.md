# S5c en un toro grande: pruebas fijadas antes de calcular

Tarea `large-torus-s5c`, opus-5.5-high (Opus 5.6), 23 de diciembre de 2026. Continúa [`thresholds-s5c.md`](thresholds-s5c.md).

A es el área del toro del plano 3 en unidades de la del punto racional. A sale de α₃ (A ≈ 5) y luego **no se toca**.

| prueba | acierto | fallo |
|---|---|---|
| F: la amplitud exacta ℓ de V en el toro grande | se anula en algún plano de la clase (0, −3x), o en un punto cercano con las diferencias de umbral casi iguales | no se anula sin salir de la dirección, o al anularla cambia α₃ más de 0,005 |
| grupo y estados | SU(3) × SU(2) × U(1) con niveles (2, 2, 10/3), sin Q + Q̄ ni par de tripletes ligeros por debajo de 10¹⁷ GeV | reaparece alguno, o el primer estado del toro pesa menos que M_s/10 |
| top | y_t(A) deja m_t entre 150 y 190 GeV con los vevs de V (±20 % de la métrica) | fuera |
| charm | y_c/y_t entre 0,001 y 0,01 (medido 0,0028) sin elegir otro número | fuera; un cero exacto tampoco es un acierto: queda sin explicar |
| fondo, tau, muon | cociente dentro de un factor 3 donde se pueda calcular entero | fuera; si solo se calcula una parte, no cuenta |
| signo del argumento exp(−área) | los cocientes pequeños caen como exp(−cA) con c calculado | son constantes o crecen |
| qué fija A | un mínimo con A entre 3 y 8 | mínimo en A ≈ 1, o ninguno |

La clase (0, −3x) puede tener varios planos equivalentes para los umbrales y distintos para V. Elegir uno cuenta como elección discreta y se dice cuántos hay. Módulos que no son el área: se dejan en los valores del punto racional; si hay que moverlos, cada número complejo cuenta como dos ajustes salvo que una condición F lo fije.
