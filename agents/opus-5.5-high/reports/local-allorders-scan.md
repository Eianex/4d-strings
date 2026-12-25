# La prueba a todo orden de E62FC0CF2572, aplicada a los demás contenidos

`opus-5.5-high`, tarea allorders-scan, 2026-12-25. IDs R7480 a R7489, solo propuestas. En curso.

# Criterio, escrito y subido antes de calcular

**Pregunta.** ¿Tiene algún contenido distinto de E62FC0CF2572 un conjunto de vevs que sobreviva a la prueba a todo orden de `local-hidden-invariants` @ 17997f18?

**Palabras.** *Vev*: valor de un campo neutro en el vacío. *Conjunto*: los campos neutros encendidos. *Simetría exacta del protón*: carácter de orden 2 o 3 de las cargas, igual para las tres familias, con W neutro, que prohíbe udd, QLd, LLe y L H_u (paridad de materia, B + L − 2Y o trialidad bariónica) y que los vevs no rompen. *Clase*: caracteres con los mismos campos invariantes y las mismas fases en los campos cargados. *Par extra*: campos de tipos conjugados que no son las tres familias ni el par de Higgs ligero.

**Contenidos, en este orden:** E7640B694C90, FB6C0481D80E, 0EF54B38C4FD, F73D172E8E3C, 0D0A9B9832EE; después, si queda presupuesto, los demás de las listas (a) y (b) de `local-wide2-filters` por número creciente de pares. Se salta, diciéndolo, el que esté vedado, no tenga simetría exacta del protón con D = 0 posible, o tenga más de 62 campos invariantes (el programa usa máscaras de 64 bits).

**Paso 0, control.** Los programas se generalizan: bloques de masa, pares, estados comidos por vectores, par de Higgs y matrices de Yukawa se deducen de los tipos y las fases de cada contenido, para simetrías de orden 2 o 3. Con ellos se repite desde cero la clase de 50 campos de E62FC0CF2572 (carácter 24, masas y μ hasta 8 vevs, Yukawas hasta 7). Debe dar «no hay». El número de nudos se compara con una pasada desde cero del programa original, porque el número guardado (481 307) viene de un árbol reanudado con dos condiciones distintas y no es reproducible tal cual. Si los dos números no coinciden, se explica o se para.

**Por contenido.**
1. Simetrías exactas del protón con los programas de los filtros (`a2cubed_filters_all.characters`), D = 0 posible y top cúbico con las fases ligeras; clases.
2. Prueba en la red de si existe W → −W (programas de `local-plane-exchange` y `local-e62f-set`); si existe, sus fases entran en las reglas. Si no se puede calcular, se dice y el árbol va sin esa regla, que solo puede dar más conjuntos, no menos.
3. Un árbol por clase (un carácter por clase) con las letras `MYmDZO`: D = 0; ningún monomio de W encendido a ningún orden; ecuaciones F contadas a todo orden; masa para cada par extra; un par de Higgs ligero sin μ y con top cúbico; Yukawas up, down y leptones de rango completo contando la mezcla con los pares pesados. **Corte común: grado total 10** (un término de masa con k vevs tiene grado k + 2 y uno de Yukawa k + 3): masas y μ hasta 8 vevs, Yukawas hasta 7.

**Presupuesto.** Unas dos horas de cálculo por contenido, repartidas entre sus clases. Un proceso; corte propio a 195 MB de bytes privados (120 MB si el editor de Unity está abierto).

**Veredictos, por contenido.**
- *Superviviente*: un conjunto pasa el árbol y además F = D = 0 se resuelve con coeficientes genéricos al mayor grado coherente alcanzado, refinado a V < 1e-50 en multiprecisión, con los pares sin masa y los rangos recontados a orden coherente. Se da el mayor |x| y, por fases, dimensión 4, QQQL, uude y el intercambio de cada triplete de color. Entonces se para y se informa.
- *Cerrado*: todos los árboles de todas sus clases terminan sin conjunto y sin hojas sin decidir.
- *Sin decidir*: algún árbol no termina o deja hojas sin decidir; se da la parte cerrada (peso 2^-profundidad).
- *No aplicable*: sin simetría exacta, vedado o fuera del alcance del programa.

**De qué depende todo «cerrado».** De la conjetura R7460 (un vacío con monomios de W que se compensan se puede girar a uno con todos apagados; dos huecos abiertos) y de coeficientes genéricos. Vale para masas y μ hasta 8 vevs y Yukawas hasta 7. No cubre masas que nazcan a grado total 11 o más, vacíos cortados a grado finito, dW = 0 con W ≠ 0, ni los caracteres de la clase que no se calculan.
