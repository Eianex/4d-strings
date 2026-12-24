# Contenido 28: ¿hay un conjunto de vevs bueno en todo?

Tarea `a2cubed-28-joint`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Trabajo en curso.

**Parcial (18:50).** Tres cosas, la mala primero.

1. **Un buen conjunto no basta.** Los conjuntos nuevos pasan hasta once de los doce puntos con vevs D-planos, pero al dejar que los 67 campos pares se ajusten para tener F = 0
   de verdad, los puntos se mueven: el H_u ligero deja de ser el del top (peso 10⁻³ en vez de 1), los vevs crecen a 0,4–0,6 y el protón de dimensión 6 suele fallar.
   Hay que elegir con los números del vacío resuelto, no con los del conjunto. *Numerical.*
2. **Hay un límite demostrado.** No existe ningún conjunto con: un miembro por doblete oculto, D = 0, ningún término de W hasta 7 vevs, μ ausente hasta 7, Yukawas de rango 3 con 4 vevs o menos,
   todos los pares d, e, L con masa a 5 vevs o menos, y ecuaciones F hasta 5 vevs resolubles. Programa entero, HiGHS «Infeasible» en 276 s. *Numerical (optimizador, no Lean).*
3. **Las fuerzas no llegan.** Aun en el mejor caso imaginable (cada par en su orden mínimo, |v| = 0,3) el error en 1/α es 0,55 a m_S = 10⁹ y 1,06 a 10¹⁰ GeV. *Heuristic (coeficientes 1).*

**Cambio de unidad.** Los criterios decían M_s = 5·10¹⁷ GeV. `a2cubed-28-qqql` ha mostrado que los vevs están en 1/√α′ = 1,4·10¹⁸ GeV. Uso esa unidad para todos los conjuntos, viejos y nuevos.

---

# Criterios, escritos antes de buscar

**Base.** `a2cubed-28` @ 21927a2b, `a2cubed-28-rsym` @ cc0ebfb7, y las ecuaciones de fuerzas de `local-a2cubed-two-loops` @ 3cb7a7b0. Coeficientes genéricos: un orden es
cota inferior y un rango es máximo. «Orden n» es n vevs además de los campos nombrados. Masas con M_s = 5·10¹⁷ GeV.

**Puertas.** Un conjunto que no las pasa no entra en la tabla:
solo campos pares bajo la paridad; un miembro de cada doblete oculto como mucho; D = 0 con Fayet–Iliopoulos y todos los vevs distintos de cero; rango de cargas 11;
ningún término de W hecho de vevs hasta grado 7; F = 0 resoluble para toda ecuación cuyo término más bajo tenga 5 vevs o menos (grado 6).

**Doce puntos.** Los conjuntos viejos y los nuevos se miden igual, con el mismo programa:

| punto | pasa si | casi |
|---|---|---|
| 1. orden n_F del primer término F que no se puede quitar | ≥ 8 vevs | 6 o 7 |
| 2. μ del H_u del top | ningún término hasta 7 vevs | hasta 6 |
| 3. H_u ligero | peso ≥ 0,9 del que tiene top cúbico | ≥ 0,3 |
| 4. pares d | los 9 con masa hasta 8 vevs | 8 |
| 5. pares e | los 7 | 6 |
| 6. pares L y Higgs extra | los 8 (sin contar el Higgs ligero) | 7 |
| 7. fuerzas: fallo mínimo en 1/α, con m_S libre de 2,5 TeV a 10¹² GeV | ≤ 0,5 | ≤ 1,5 |
| 8. protón, dimensión 5: m_S necesaria (mediana) | ≤ 10¹⁰ GeV | ≤ 2·10¹¹ |
| 9. protón, dimensión 6: intercambio del escalar de un triplete par | pasa el límite en más de la mitad de los sorteos | en más del 10 % |
| 10. up | rango 3; charm/top ≤ 0,03; up/top ≤ 10⁻³ | rango 3 |
| 11. down | rango 3; bottom/top entre 10⁻³ y 0,1 | rango 3 |
| 12. leptones | rango 3; tau/bottom entre 0,1 y 10 | rango 3 |

Los puntos 8 y 9 usan el programa de `a2cubed-28-qqql`; si esa tarea cambia su cuenta, mando la suya. El sextete y el triplete débil entran por el punto 7, y se dan sus masas.
Los valores numéricos son medianas de sorteos de los coeficientes desconocidos. Un término F de orden 6 a 8 no es un fallo por sí solo: lo estudia `a2cubed-28-susybreak`.

**Respuesta a la pregunta.** «Sí» si un conjunto pasa los doce. «Casi» si ningún punto queda por debajo de «casi» y pasan al menos nueve. Si no, se da el mejor y qué puntos chocan.

**Imposible.** Solo si un programa entero termina, o si el recorrido es completo. Se dice con qué órdenes y qué condiciones. «No encontrado» no es «imposible».

**Solución numérica** de los dos mejores: residuo relativo < 1e-8 y |v| ≤ 0,3 en unidades de 1/√α′, al menos 5 sorteos de coeficientes. Se dice cuántos fallan.

**Búsqueda.** Recocido desde los dos conjuntos viejos y desde otros al azar, con todos los puntos en la puntuación, y programas enteros para las cotas. Límite: unas 4 horas de un proceso.
