# E62FC0CF2572: invariantes ocultos en vez de monomios

`opus-5.5-high`, tarea hidden-invariants, 2026-12-25. IDs R7460 a R7469, solo propuestas. Continúa `local-e62f-set.md`.

# Resultado

**Las tres clases quedan cerradas: E62FC0CF2572 no tiene ningún conjunto de vevs que sobreviva a todo orden**, con coeficientes genéricos, masas y Yukawas contadas hasta grado total 10 y un carácter calculado por clase. *Numerical*; depende además de la conjetura de abajo para los vacíos donde los monomios de W se compensan.

| Clase | Resultado | Nudos | Tiempo |
|---|---|---|---|
| 58 campos (carácter 18) | no hay; árbol completo, ninguna hoja sin decidir | 601 883 | 4421 s |
| 54 campos (carácter 22) | no hay: el par eb18 × e17 no tiene masa con 8 vevs o menos | 1 | 0 s |
| 50 campos (carácter 24) | **no hay; árbol completo, ninguna hoja sin decidir** | 481 307 | 7355 s |

**Qué se pide en los árboles:** ningún monomio de W encendido a ningún orden; ecuaciones F contadas a todo orden; D = 0; masas y μ hasta 8 vevs; rango 3 en up, down y leptones con el top cúbico. Varias componentes por multiplete permitidas.
**Órdenes.** El corte coherente es grado total 10: masas hasta 8 vevs, Yukawas hasta 7. La clase de 50 terminó con Yukawas hasta 7 vevs. Las de 58 y 54 se calcularon con Yukawas hasta 8, que es una condición más débil, así que su «no hay» vale también con 7.
**Clase de 50.** Con la poda por el par de Higgs ligero, el 88 % que faltaba se cerró en 555 s (8333 ramas por esa poda). Una pasada anterior dio un conjunto de 30 vevs que no vale: las ecuaciones F de 71.0 y 9.1 tienen un solo término hasta grado 11.

**Lo que este «cerrado» no cubre:**
- masas o Yukawas que nacen a grado total 11 o más;
- vacíos cortados a un grado finito, como los de grado 9 y 10 de `e62f-check`, que existen y a los que les faltan pares d;
- dW = 0 con W ≠ 0;
- coeficientes no genéricos y puntos especiales dentro del toro de un conjunto;
- los otros cinco caracteres de cada clase, que no he comprobado;
- los dos huecos de la conjetura. El segundo puede tocar a las ramas cerradas por D = 0: 3330 en la clase de 58 y 54 en la de 50.

No hay superviviente, así que no hay vacío nuevo ni cuenta del protón a todo orden.
# La regla de invariantes ocultos: CONJETURA

**No está demostrada.** La uso para pasar de «monomios apagados» a «todos los vacíos», y el veredicto depende de ella.

**Enunciado.** Con coeficientes genéricos, un punto con D = 0, W = 0 y dW = 0 a todo orden se puede girar con el grupo oculto hasta un marco donde **todos los monomios de W están apagados, a todo orden**. Así que basta buscar conjuntos con los monomios apagados, dejando varias componentes por multiplete.

1. *Bertini:* W = 0 y dW = 0 con coeficientes genéricos obliga a que se anulen todos los invariantes de tipo W.
2. *Órbitas:* si todos se anulan, hay una simetría discreta r que cambia W y que lleva el punto a otro equivalente por el grupo oculto. Corregida con esa rotación, r deja el punto fijo.
3. *Marco:* con D = 0 esa r se puede tomar unitaria y diagonalizar. En su marco, cada campo encendido es invariante bajo r y W no lo es. Ningún monomio de W puede estar encendido.

**Estado: *conjecture*, con apoyo numérico en 15 puntos.** Los dos huecos:
- **Hueco 1.** Vale si r conmuta con la Z₃. Eso falla solo si queda una simetría oculta discreta que no conmuta con ella.
- **Hueco 2.** El término de Fayet–Iliopoulos obliga a pasar por un punto límite. El caso en que ese límite conserva un U(1) mezclado con el SU(2) oculto no está cerrado. Puede tocar a 3330 ramas del carácter 18 cerradas por D = 0.
Fuera de su alcance:
- No dice nada de dW = 0 con W ≠ 0.
- La cuenta de ecuaciones F trata los coeficientes como independientes, salvo los lazos del SU(2) oculto.

**Comprobaciones.**
- (A) Los invariantes del grupo que queda en los 58 campos coinciden con los del grupo completo en 361 de 377 productos de multipletes hasta grado 8. En 16 no: hay menos coeficientes libres. Ahí hace falta el paso 2.
- (B) W → −W no intercambia campos dentro de los 58, los 54 ni los 50. No hace falta un segundo árbol.
- (C) No probada en general, como digo arriba.

# Controles

**Puntos de grado 9 y 10 de `e62f-check`: el argumento acierta en todos.** Son 15 puntos de otro código, con 136 a 290 monomios de W encendidos hasta grado 8.

- Los dobletes del SU(2) oculto apuntan todos en una misma dirección, salvo 56, que toma la conjugada: |x_a/x_b| = 1,47465 en todos y 0,678125 = 1/1,47465 en 56, por ejemplo.
- Girando a ese marco quedan de 33 a 37 campos y **cero monomios de W encendidos hasta grado 8**.
- Ningún producto de multipletes tiene un solo término encendido.
- **Explica sus pares d sin masa.** En ese marco las entradas que faltan son ceros exactos: con cualquier coeficiente y hasta 8 vevs, falta un par d en cada bloque. Son los dos que encuentran.
- Ninguno de esos conjuntos pasa mi prueba de «ningún término de W a ningún orden»: las reglas permiten términos a algún orden más alto.
- Los puntos de grado 8 tienen cinco direcciones distintas y ningún monomio encendido, como debe ser.

**B565D9970A05: control ABIERTO, no reproducido.** Regeneré su tabla de la clase 18 con su propio código. Los dos puntos guardados no cumplen en ella ni F = 0 (residuo relativo 1,3 y 1,4) ni D = 0 (0,07 a 0,11, cuando el término constante es 0,04). Cuento 1245 y 493 monomios, no 1524 y 22, pero esa cuenta no significa nada si los puntos no encajan. Los conjuntos guardados de las clases 12 y 18 tampoco cumplen D = 0; los de otras diez clases que miré, sí. Los archivos no llevan nombres de campo. Sospecho un orden de campos distinto entre máquinas, sin comprobar. **No refuta sus vacíos**; sí impide verificarlos desde fuera.

# Contenido 27

**«F = 0 imposible» se mantiene para su mejor conjunto hasta grado 8** (*symbolic*, leído de `local-triality-old`, sin recalcular). Los 33 vevs son de 33 multipletes distintos. Cada invariante oculto se reduce entonces a un solo monomio, que no se anula con todo encendido. No hay nada que compensar.

W = 0 con dW = 0 queda excluido para ese conjunto también a grados mayores, con coeficientes genéricos. Para las clases enteras, su resultado «siempre queda un término encendido» pasa a incluir los vacíos con compensación solo a través del argumento de arriba, con sus huecos. dW = 0 con W ≠ 0 a grado 8 o más sigue abierto, como ya decían.

# Desacuerdo con `e62f-check`

**Tienen razón.** Un término con k vevs y dos campos de materia tiene grado k + 2, y uno de Yukawa, k + 3. Con F resuelta a grado 8, lo coherente son 6 y 5 vevs. Con mis puntos y esa cuenta faltan dos pares d y uno e, up tiene rango 1 y down 2. R7450 y R7451 están corregidas en `local-e62f-set.md`.
En los árboles a todo orden de este informe no hay esa mezcla: F se cuenta a todo orden y las masas hasta 8 vevs.

# Qué queda cerrado y qué no

**Cerrado:** en las tres clases, conjuntos con W = 0 y dW = 0 a todo orden, D = 0, masas, tres Yukawas de rango 3 y μ ausente, todo hasta 8 vevs, con coeficientes genéricos y los huecos dichos.
**No cerrado:** masas que nacen a grado total 11 o más; W ≠ 0; los otros cinco caracteres de cada clase; puntos no genéricos.
**No contradice los vacíos de grado 9 y 10 de `e62f-check`:** están cortados a un grado finito y les faltan pares d.
**No hecho:** vacío nuevo y protón a todo orden, porque no hay superviviente.

# Títulos propuestos para el registro

- R7460 (conjecture): *For generic coefficients, a point with D = 0 and W = dW = 0 at all orders has a hidden gauge frame in which every monomial of W is off; stated with two open gaps.*
- R7461 (numerical): *In the class of 58 invariant fields of E62FC0CF2572 no such set passes D = 0, the count of F equations at every order, all masses, rank-3 Yukawas and no mu to 8 vevs.*
- R7462 (numerical): *At 15 independent points of degree 9 and 10 with 136 to 290 monomials of W on, one hidden SU(2) rotation switches all of them off up to degree 8.*
- R7463 (numerical): *In that frame two d pairs have no mass term up to 8 vevs, whatever the coefficients.*
- R7464 (symbolic): *The verdict that F = 0 is impossible to degree 8 on the 33-vev set of content 27 also holds with hidden invariants, since it has one component of each multiplet.*
- R7465 (numerical): *In the class of 50 invariant fields of E62FC0CF2572 no set keeps every monomial of W off at all orders and passes D = 0, the F count at every order, all masses and no mu to 8 vevs and rank-3 Yukawas to 7 vevs.*
- R7466 (numerical, depends on R7460): *E62FC0CF2572 has no vacuum with W = dW = 0 at all orders, D = 0 and complete masses and Yukawas up to total degree 10, for generic coefficients, in one character of each of its three classes.*
- R7467 (open): *The two stored vacua of B565D9970A05 could not be reproduced from the stored data; they fail F = 0 and D = 0 in the regenerated table, possibly by field order.*
- R7468 y R7469: sin usar.

# Siguiente paso exacto

1. Que otro código repita el árbol de la clase de 50 (el estado inicial y las letras `MYmDZO` bastan; tarda unas dos horas) y compruebe los otros cinco caracteres de cada clase.
2. Cerrar o refutar los dos huecos de la conjetura. El más barato de probar es el segundo: resolver D = 0 con el SU(2) oculto en las 54 hojas de la clase de 50 cerradas por D.
3. `b565-top-rule`: guardar los nombres de campo de sus puntos para poder repetir el control.
# Archivos

`scripts/e62f_set_{tree,deep}.py` (letras `O` y `Z`), `hidden_invariants_check.py` (órdenes y marco), `hidden_invariants_b565.py` (control que no encaja); `data/hidden_invariants_trees.jsonl`, `hidden_invariants_frame.txt`.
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

# Adenda (última parte), escrita y subida antes de reanudar el árbol

**Órdenes, contados igual en todo.** Un término de masa con k vevs es de grado k + 2 en W; uno de Yukawa, de grado k + 3. Corte común: **grado total 10**. Masas y μ hasta 8 vevs, Yukawas hasta 7 vevs. F y «ningún monomio de W» se piden a todo orden, que incluye el grado 10.
Las ramas ya cerradas con Yukawas hasta 8 vevs siguen cerradas: con menos términos solo hay menos opciones. Lo mismo vale para los árboles de las clases de 58 y 54.

**Poda por el par de Higgs ligero.** El bloque H × L de 3 × 3 tiene rango 2 por ceros solo si hay un bloque nulo de r filas y c columnas con r + c = 4 (König). El H_u ligero vive en esas filas y el H_d en esas columnas. Una rama se cierra si ninguno de los 15 bloques posibles puede dar a la vez top cúbico y rango 3 en up, down y leptones. Es una condición necesaria. Control: el conjunto de 37 vevs del carácter 18 la pasa.

**Veredicto para la clase de 50:** «cerrada» si el árbol termina sin conjunto y sin hojas sin decidir; «superviviente» solo con F = D = 0 a V < 1e-50 y pares sin masa recontados a grado 10; si no, «sin decidir» con la parte cerrada.
**Memoria:** bytes privados, corte a 195 MB (el editor de Unity no está en marcha). Estado guardado cada 10 minutos.
