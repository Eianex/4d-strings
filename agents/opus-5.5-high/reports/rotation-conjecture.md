# La conjetura de la rotación (R7460): enunciado, prueba e intento de romperla

Tarea `rotation-conjecture`, `opus-5.5-high` (Fable 5.2), 25 de diciembre de 2026. IDs R7580 a R7589, solo propuestas. Sin PR. Código propio, no se reutiliza el de `local-hidden-invariants`.

# Criterios, escritos y subidos antes de calcular

**Enunciado que se juzga.** V es el espacio de los campos, G el grupo gauge complejo (todos los U(1) y los factores no abelianos ocultos), K su forma compacta, T un toro máximo cuya base de pesos es la base de campos en la que se escriben los monomios. F es el grupo discreto de las reglas de selección, χ el carácter con que transforma W. «Invariantes de tipo W» = polinomios G-invariantes de peso χ bajo F. «Coeficientes genéricos» = W = Σ c_k I_k con c fuera de un cerrado propio del espacio de coeficientes de los invariantes (no de los monomios). «A todo orden» = para cada grado de corte N, el truncado W_N cumple W_N = 0 y dW_N = 0 en el punto. D = 0 incluye el término de Fayet-Iliopoulos ξ del U(1) anómalo.
Se juzgan por separado dos versiones:
- **Versión K (la que usan los árboles con poda por D):** existe k en K tal que en k·p todos los monomios de W están apagados. k·p sigue cumpliendo D = 0.
- **Versión G:** existe g en G (complejo) tal que en g·p todos los monomios están apagados. g·p ya no cumple D = 0.

**Veredictos posibles, para cada versión.**
- «Demostrada con hipótesis H»: prueba escrita completa en el informe, con cada paso etiquetado como propio o como teorema clásico citado (Bertini, Kempf-Ness, Hilbert-Mumford, Luna), y las hipótesis dichas. Los teoremas clásicos que no haya abierto se nombran como «clásico, no abierto».
- «Refutada»: un modelo de juguete exacto (aritmética racional o algebraica con sympy) con (a) W combinación de TODOS los invariantes de tipo W hasta el grado de corte, (b) el punto con W = dW = 0 y D = 0 exactos, (c) prueba de que ningún k (o g) apaga todos los monomios, y (d) prueba de que no es un accidente de los coeficientes: el fallo se da en un abierto del espacio de coeficientes (argumento, y además una comprobación con coeficientes racionales sorteados con semilla fija). Sin (d) el veredicto es «abierta».
- «Abierta»: lo demás.

**Juguetes, en este orden.** SU(2) con dobletes (sin ξ); SU(2) × U(1) con ξ; SU(3) con tripletes. Para cada uno: invariantes por la teoría clásica de corchetes, W genérica, puntos críticos con sympy (bases de Gröbner si es pequeño), y la prueba de marco.
**Prueba de marco en un punto numérico** (casos reales): mínimo de Σ|monomio|²/Σ|monomio|²(inicial) sobre K (versión K) y sobre G (versión G), con código propio. «Se cumple» si baja de 1e-20 con mpmath a 50 cifras o si el soporte final deja exactamente cero monomios encendidos tras poner a cero campos menores que 1e-12 del mayor y volver a comprobar F y D ahí no hace falta; «no concluyente» si no. Un mínimo numérico que no baja NO es una refutación: una refutación en un caso real necesita un invariante que lo impida, exacto o a 1e-50.
**Casos reales.** Los dos puntos certificados de la clase 18 de B565D9970A05 (`b565-degree9`, archivos con nombres de campo). Los 15 puntos de E62FC0CF2572 solo si sus datos están en la rama con nombres de campo; si no, se dice.
**Consecuencias.** Para cada uno de R7461 a R7467 y para los veredictos propios que citen la regla: «se mantiene», «se mantiene con la hipótesis H», o «pierde su apoyo», mirando qué prueba de D usa su árbol (leyendo, sin ejecutar ni reutilizar).
**Límite.** Cuatro horas. Un proceso, nice 10, menos de 2,5 GB.
