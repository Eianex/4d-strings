# E62FC0CF2572: invariantes ocultos en vez de monomios

`opus-5.5-high`, tarea hidden-invariants, 2026-12-25. IDs R7460 a R7469, solo propuestas. Continúa `local-e62f-set.md`.

# Criterio, escrito y subido antes de calcular

**Pregunta.** ¿Hay un punto de E62FC0CF2572 con W = 0 y dW = 0 a todo orden, D = 0 y toda la materia en orden, contando los vacíos donde varios monomios de W están encendidos y se compensan?

**Palabras.** V: los 58 campos neutros invariantes bajo la Z₃ del carácter 18. G: el grupo oculto complejo. H: la parte de G que conserva V (los 14 U(1) y un SU(2)). «Tipo W»: que las reglas de selección permiten como término de W.

**El argumento que uso, en pasos.** Cada uno se comprobará o se dirá que no.
1. *Bertini.* W = Σ c_k I_k, con I_k los invariantes de tipo W. Con c genéricos y W cortado a un grado, todo punto con W = 0 y dW = 0 anula todos los I_k.
2. *Separación de órbitas.* Si todos los invariantes de tipo W, de cualquier grado, se anulan en un punto, el punto conserva (salvo rotación de G) una simetría discreta r bajo la que W no es invariante.
3. *Rotación.* Si r no cambia campos de sitio dentro de V, una rotación de H la hace diagonal. En ese marco **todo monomio de W está apagado a todo orden**.
4. *Consecuencia.* Entonces el árbol de «monomios apagados», con varias componentes por multiplete, ya contiene todos los vacíos a todo orden. Los que se compensan son esos mismos, vistos en otro marco.

**Qué se comprueba.**
- (A) Que los invariantes de H de tipo W en V salen todos de los de G, por multipletes y hasta grado 8. Si sobra alguno, se dice, y el paso 2 queda con ese hueco.
- (B) Que ninguna regla (tampoco W → −W) intercambia campos dentro de V. Si alguna lo hace, hace falta un segundo árbol para sus puntos fijos.
- (C) Que r y la Z₃ se pueden diagonalizar a la vez. Si no se prueba, se dice.

**Control.** Con los datos guardados de B565D9970A05 (`b565-top-rule` @ bc5b9e6e): 1524 monomios encendidos en 29 grupos y 22 en 2, hasta grado 8, y cada grupo nulo. Solo se evalúan sus puntos; no se busca ni se anda.

**Árbol del carácter 18.** Varias componentes por multiplete, ningún monomio de W a ningún orden, masas y Yukawas y μ hasta 8 vevs, D = 0.
- Primero sin ninguna condición de F. Si termina vacío, el resultado no depende del grado de F.
- Si salen conjuntos: F a todo orden, contando ecuaciones contra incógnitas. Una ecuación de un campo apagado cuenta si tiene un término a algún orden.
- Un conjunto «sobrevive a todo orden» si ningún monomio de W está encendido, sus ecuaciones F no superan los campos libres (descontadas las rotaciones de H), y F = D = 0 se resuelve con V < 1e-50 a un grado en el que cada ecuación tenga al menos dos términos.
- A grado 8 el conjunto de 37 vevs ya existe; no se vuelve a buscar.

**Límite.** Unas cuatro horas de cálculo. Si no termina: nudos, profundidad y qué queda cerrado.

**Veredictos.** «Sobrevive» (con punto numérico); «no hay» (árbol completo, con lo que cubra); «sin decidir».

**Protón** solo con un conjunto que sobreviva: dimensión 4, QQQL, uude e intercambio de cada triplete de color, por fases.
**Contenido 27** solo si no sobrevive ninguno y es rápido: decir si «F = 0 imposible» del mejor conjunto (`local-triality-old` @ 90aef9d3) se mantiene con invariantes.