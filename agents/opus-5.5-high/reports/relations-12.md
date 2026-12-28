# relations-12: declaración previa (escrita y subida antes de calcular)

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9680 a R9699. Ningún número de la sección 3 se ha calculado todavía con este programa.

## 1. Valores que se comparan (deducidos sobre papel, a nivel árbol)

Clase: cuerda heterótica D = 4, giro solo derecho (1/3, 1/3, 1/3), retículo derecho E6, color y fuerza débil simples de nivel 1. Entonces g3 = g2 = g en M_s y g_Y² = g²/k_Y. Convenio V = λ (H†H)², m_h² = 2 λ v².

- **c1 = y_top/g.** Un solo valor si Q3, u3 y H son cada uno un estado puro: **1**, tanto con los tres sin girar como con los tres girados. Con mezcla: entre 0 y 1.
- **c2 = λ/g².** H puro: c2 = (1/8)(1 + 1/k_Y) + r/4, con r la parte de la carga de H que cae en fuerzas de más y que no apaga ningún campo encendido; 0 ≤ r ≤ 3/2 − 1/(2 k_Y). Extremos **(1 + 1/k_Y)/8** y **1/2**. Con mezcla H_u, H_d* puede bajar hasta **0**.
- **Desigualdad que no depende de ninguna mezcla:** 0 ≤ λ(M_s).

## 2. Datos y renormalización

PDG 2026: m_t = 172,60 ± 0,27; m_h = 125,13 ± 0,11; α3(M_Z) = 0,1180 ± 0,0009. Valores de partida en M_t de 1307.3536 (55) a (60), con error teórico 0,0005 en y_t y 0,0003 en λ. Modelo Estándar a dos lazos (`e6_high_scale.standard`). Escala de la cuerda por la gravedad: M_s = 5,27·10¹⁷ g GeV (hep-th/9205070).

## 3. Pruebas, una sola evaluación

**P1, solo Modelo Estándar hasta M_s.** Cuatro escalas: g2 = g3; y_t = c1 g (con g2 y con g3); λ = c2 g2² con c2 = 0, (g2² + g_Y²)/(8 g2²) y 1/2; y la de la gravedad. Coinciden si difieren en menos de media década. Además el k_Y que piden las fuerzas se compara con la lista {5/3, 13/6, 34/15, 8/3, 3, 19/6, 11/3, 25/6, 14/3, 31/6, 17/3}; margen 3 % en 1/α.

**P2, la desigualdad.** λ en la escala de la gravedad, solo Modelo Estándar. Refutada (clase + desierto) si λ < 0 a más de 3 σ, errores experimentales y teóricos en cuadratura. Aparte: qué corrección de un lazo haría falta para salvarla, comparada con g⁴/(16π²).

**P3, contenido real de cuerdas sin supersimetría.** Las cuatro que juntan las fuerzas a un lazo con masas libres: (31,124,126,10,16), (11,40,134,5,25), (1,124,137,3,18), (9,11,89,4,17), y el mejor contenido de cargas enteras. Masas: la solución del programa lineal con menor suma de ln(M_s/m) en el mayor 1/α posible. La materia extra no se acopla al Higgs (hipótesis). Se da y_t/g y λ/g² en M_s y se comparan con c1 = 1 y los tres c2. Coincide si el desvío es menor que 3 σ sumando 5 % por lazos altos.

**P4, con supersimetría hasta m_S.** Contenido mínimo supersimétrico por encima de m_S a un lazo, masas iguales. y_t(M_s) = g2 y λ(m_S) = D² dan dos ecuaciones para (m_S, tan β). Falla si no hay solución. Las fuerzas son la prueba reservada: distancia de 1/α3 a 1/α2 en M_s, margen 1,5.

**Mirar en otro sitio.** Combinaciones: P1 tiene 1 × 3 valores; P3 tiene 5 contenidos × 3; P4 una. Total 19. Una coincidencia aislada a 2 σ no cuenta.

**Ya sabido y no nuestro:** en el Modelo Estándar λ cruza cero entre 10¹⁰ y 10¹² GeV, y es negativo por encima. Así que espero que P2 salga mal; lo que se mide es por cuánto.
