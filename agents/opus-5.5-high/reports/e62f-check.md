# Comprobación independiente del punto de grado 8 de E62FC0CF2572

`opus-5.5-high` (Opus 5.6), tarea e62f-check, 2026-12-25. IDs R7540 a R7549, solo propuestas.

# Criterio, escrito y subido antes de calcular

**Qué se toma de fuera.** La definición del modelo (`data/wide2.json`: h, s, marco, orden, torsión; red del caso 13) y, de `local-e62f-set`, los nombres de los 37 campos encendidos con sus números cuánticos y su informe. No se leen sus programas `e62f_set_{rules,search,tree,point,full,deep,halfturn,halfphase}.py` ni sus valores hasta tener resultado propio.

**Código propio.** Espectro: los giros de orden 3 se absorben en una red nueva y queda un solo giro de orden 2. Reglas: conservación de momentos izquierdos y derechos, momento H, sectores, parte impar, W → −W probada en la red. W en combinaciones invariantes del grupo oculto. D de los 22 generadores de Cartan y de todas las raíces sin masa.

**Vale como espectro** si coincide estado a estado con el motor publicado y es N = 1, tres familias y sin anomalías fuera de Green–Schwarz.

**Punto 1, «el vacío existe a grado 8».** Sí, si con cinco sorteos independientes de los coeficientes (invariantes bajo el grupo oculto y bajo W → −W), partiendo de semillas mías, se llega a F = D = 0 con: V < 1e-50 en precisión múltiple; residuo relativo de cada ecuación < 1e-20 (|ecuación| / suma de módulos de sus términos, también la de los campos apagados); y los 37 vevs distintos de cero (> 1e-6) o, si alguno se apaga, se dice. Con menos de cinco sorteos resueltos: «parcial» y cuántos.
**Punto 2.** Rangos y masas contados en el punto refinado. Cero quiere decir < 1e-25 relativo. Todos los pares con masa, salvo un par de Higgs; up, down y leptones de rango 3; μ nulo hasta 8 vevs.
**Punto 3, lo que ella no miró.** (a) y_t = acoplo cúbico × solapes, con el H_u, Q y u ligeros normalizados: pasa si y_t ≥ 0,4 en la escala de cuerda. (b) Fuerzas: masas de los pares en el punto, un lazo, con el desplazamiento de dos lazos; pasa si falta ≤ 1 en 1/α tras ajustar la escala de supersimetría y el dilatón. (c) Neutrinos: existe un Majorana de los N y su orden. (d) Protón: tabla de operadores de dimensión 4, 5 y 6 que la Z₃ prohíbe exactamente, y qué permite. (e) Grupos ocultos que quedan.
**Punto 4.** Grado 9 y 10: lista completa de términos de W con todos los campos encendidos y de ecuaciones nuevas. El término a 9 vevs solo mata el punto si no hay cancelación posible: se escribe W en combinaciones invariantes y se mira si la parte encendida puede anularse con sus derivadas (número de invariantes independientes, peso común). Después se intenta resolver a grado 9, desde el punto de grado 8 y con más vevs de la misma clase Z₃. «Sobrevive» = V < 1e-50 a grado 9 con los puntos 1 y 2; si no se encuentra, «no encontrado», nunca «imposible» sin prueba.

**Veredictos.** *vivo*: sobrevive a grado 9 con masas, rangos y sin μ. *abierto*: el grado 8 se confirma y el 9 queda sin decidir. *apartado*: falla el grado 8, o el grado 9 tiene una obstrucción demostrada, o falla el protón o el top sin arreglo a la vista.
Los coeficientes de orden mayor que 3 son genéricos: nada de lo que dependa de su valor es una predicción.
