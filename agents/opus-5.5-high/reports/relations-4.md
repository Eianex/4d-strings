# M15 tiene un punto con todas sus ecuaciones y una segunda familia razonable; las fuerzas siguen sin encajar

> **Nota (integración 32, 27 de diciembre de 2026).** Tres precisiones. (1) El aviso sobre la fórmula cerrada de grado 6 está resuelto en [degree6-audit.md](degree6-audit.md): de los 11 valores descartados, cuatro eran falsos (valen ±0,0119, no ±2,745 ni cerca de 0,06) y siete correctos. La causa era una fracción reconocida por azar. R8611 se registra corregido. Los ceros no se han vuelto a resolver con esos valores. (2) Los fallos de fuerzas de la sección 4 son con compañeras a 10 TeV; `m16` da otros ceros con esa escala libre (R8647). (3) El recuento de 81E8F566CDFC es −5 en las dos elecciones que conservan el espectro ligero; el +13 de `m16` era de otras.

> **Nota (integración 34, 28 de diciembre de 2026).** El protón ya está estimado en estos cinco puntos: p → νK⁺ falla en todos, entre 10² y 10¹⁴ veces (R8709). [m15-window.md](m15-window.md) mueve uno de ellos hasta la ventana del protón y las fuerzas.

> **Nota (integración 35, 28 de diciembre de 2026).** **Corrección.** Con los coeficientes calculados hasta grado 7, ninguno de los cinco puntos A a E resuelve F = 0, y no se halló un cero cerca (R8804, [m15-exact.md](m15-exact.md)). En cuatro de los cinco, términos de grado 12 a 19 que faltaban superan a los incluidos, si vale la ley de tamaños supuesta. Eran ceros de una W sorteada; sus fuerzas y Yukawas son las de esos puntos, no las de un equilibrio de M15.

Tarea `relations-4`, `opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs propuestos R8600 a R8611, sin revisar. Continúa [relations-3.md](relations-3.md) y [z3-contents.md](z3-contents.md). M15 = 3D9BBDB6B447 y M16 = B5D572C08D8E; el «M16» de `relations-3.md` era DC325ED092F7.

# Resultado

**Lo que falla.**

* **Las fuerzas no encajan en ningún punto calculado.** En M15 fallan entre 2,7 y 4,4 en 1/α después de mover el punto a propósito. Se pedía menos de 0,5.
* **Ninguno de los 19 contenidos gana en todo.** Los que mejor acercan las fuerzas tienen casi todas sus parejas d peligrosas para el protón, o tan pocas direcciones libres que el cero real no se puede mover.
* **M16, con todos sus vevs de clase 0, tiene más ecuaciones que incógnitas** (38 contra 36). Es un recuento, no una prueba de que no haya solución.
* **M15 no es todavía un vacío de la cuerda.** Desde grado 5 casi todos los coeficientes son sorteados. Hablo de un cero «genérico»: de la forma que permiten las cargas.

**Lo que sale.**

* **M15 tiene un cero con sus 28 ecuaciones F, no solo con 11.** Basta encender sus 51 campos permitidos en vez de 42. Sale en tres sorteos de tres y se sigue hasta grado 11.
* **La segunda familia ligera no la fuerza la simetría de orden 3.** La causaba el conjunto de 42 vevs. Con 51 y un punto elegido, las Yukawas de tipo up salen del orden de 0,5, 0,008 y 0,002.
* **Los coeficientes cúbicos y de cuarto grado de M15 son ya exactos,** con su signo. A esos grados no queda ninguna fase que se pueda observar, y el cero sobrevive con ellos.

| pregunta | respuesta | estado |
|---|---|---|
| ¿Es correcto el espectro de M15? | sí, con programa propio | *numerical*, enteros exactos |
| ¿Contradice `z3-contents` a M15? | no: miran simetrías distintas | *symbolic* |
| ¿Cuántos de los 34 contenidos quedan? | 19 | *numerical*, enteros exactos |
| ¿Está completo el cero guardado de M15? | no: le faltan 17 ecuaciones | *numerical*, enteros |
| ¿Existe uno completo? | sí, con 51 vevs y coeficientes genéricos | *numerical*, V < 10⁻¹¹⁵ |
| ¿Fuerza la simetría una segunda familia ligera? | no | *numerical*, enteros |
| ¿Encajan las fuerzas en un cero? | no | *numerical*, un lazo |

## 1. Comprobación independiente de M15

**Espectro.** Con código propio salen el Modelo Estándar exacto, tres familias, cargas eléctricas enteras, hipercarga con factor 5/3 y ningún taquión. Todas las anomalías caen en una sola proporción, la que cancela el mecanismo de Green y Schwarz. Un segundo programa del repositorio da lo mismo.

**La simetría de orden 3.** Llamo θ a la clase de un campo: un número módulo 3. Las tres familias tienen θ = 1, los Higgs y la pareja Q extra 0, y W 2. Los cinco operadores del protón no suman 2, así que W los prohíbe a todos los grados. *Symbolic.* Eso no protege del todo al protón: K deja otros caminos, como demuestran R2403 y R2404 de Astra. De aquí no se deduce una vida media.

**El cero de 42 vevs.** Recalculado, F y D se anulan hasta grado 12 en los tres sorteos, contando los generadores ocultos no abelianos.

**Pero le faltan ecuaciones,** como avisó `m15-physics`. Hay 28 ecuaciones F; 17 empiezan en grado 13 o más. Afino su recuento: tres de esas 17 son consecuencia de las demás, por la simetría gauge oculta. Quedan 25 independientes contra 26 incógnitas. El recuento no lo excluye, y tampoco lo demuestra.

**El conflicto con `z3-contents`.** No existe. Aquel barrido exigía una simetría Z3 adicional, ordinaria, que la materia siente. M15 no tiene ninguna: sus simetrías ordinarias guardadas son de orden 2. Se protege con la clase de la propia W, que solo distingue compañeras. La frase que necesita un límite es la de `z3-contents`: «ningún contenido da lo que buscábamos» vale **para una Z3 ordinaria del protón con vevs neutros bajo ella**.

**De 34 a 19 contenidos.** `relations-3` apartaba las familias y el Higgs antes de emparejar. Pero W empareja cualesquiera dos campos cuyas clases sumen la suya. Contando clase por clase quedan 19: 15 con una pareja Q y 4 con {L, e}. Salen M1, M4, M12 y todos los {u, d}. `m15-physics` llegó por su cuenta a los mismos números. Los 461 caracteres de los 34 contenidos son realmente Z3, así que usan el enunciado limitado de R8443.

## 2. Por qué fallan las fuerzas y la segunda familia

**Fuerzas con masas libres.** Programa lineal: un lazo, compañeras entre 1 y 10 TeV, 1/α ≥ 4 y masas entre esa escala y la de la cuerda.

* Los 15 contenidos {Q} pueden llegar a cero.
* De los cuatro {L, e}, E62FC0CF2572 (M5) se queda en 0,62. DA77FD62786F y B279384404F5 se quedan en 3,5, y 81E8F566CDFC en 7,0. Esos cuatro no bajan de 0,5 con estas hipótesis.

**Fuerzas con masas hechas de vevs.** Cada masa es un producto de vevs, y D = 0 obliga a que algunos sean grandes. Con todos los vevs del mismo tamaño, ningún contenido baja de 1,9. Con tamaños distintos lo dice la tabla de la sección 3.

**Segunda familia.** Conté con enteros el menor número de vevs que necesita cada Yukawa. Menos vevs significa una partícula más pesada.

| M15 | up (3ª, 2ª, 1ª) | down | leptones |
|---|---|---|---|
| 42 vevs guardados | 1, 7, 11 | 0, 7, 9 | 6, 7, 9 |
| los 51 permitidos | 1, 2, 5 | 0, 0, 2 | 0, 2, 3 |

La simetría de orden 3 es la misma en las dos filas. *La pequeñez viene de los vevs apagados.*

## 3. Los contenidos ordenados

Solo tamaños, sin resolver F de verdad. «Fuerzas» es el mejor fallo hallado con D = 0 para las cargas. «Con familias» añade las Yukawas del orden correcto y que en cada F haya dos términos comparables. Es una búsqueda local: da puntos, no límites.

| contenido | fuerzas | con familias | incógnitas − ecuaciones | d peligrosas |
|---|---:|---:|---:|---:|
| 3992656066ED | 0,04 | 1,1 | +1 | 5 de 5 |
| 9099763C47ED | 0,7 | 1,7 | +10 | 7 de 8 |
| F290380298E1 | 0,7 | no equilibra F | −2 | 5 de 7 |
| B33DCE8B5871 | 1,0 | 2,0 | +1 | 4 de 7 |
| 6374FA772407 | 1,0 | no equilibra F | +1 | 6 de 8 |
| D5399B351EE1 | 1,1 | sin calcular | +4 | 5 de 7 |
| B5D572C08D8E (M16) | 1,2 | 1,2 | **−2** | **2 de 5** |
| DC325ED092F7 | 1,3 | 3,0 | +1 | 6 de 7 |
| 16379E18B17C | 1,6 | sin calcular | +1 | 4 de 5 |
| **3D9BBDB6B447 (M15)** | 1,8 | 2,5 | **+10** | 5 de 6 |
| A2875013B181 (M9) | 2,6 | sin calcular | −2 | 3 de 6 |

El resto queda por encima de 2,7: 1AC4FB002B50, 2F95BE78E13E, 774B35277CC6, BD376B8C326D y M5. «Peligrosa» es una pareja d que se acopla a la vez a número bariónico y leptónico; coincide con el recuento de `m15-physics`.

**El recuento de la cuarta columna es nuevo.** Cuenta las F de cualquier grado y también los generadores ocultos no abelianos. Es negativo en seis contenidos con todos sus vevs. Probé si una simetría extra de orden 2 lo arreglaba en cinco de ellos, y de orden 3 en M16: no, entre los 120 mejores subconjuntos de cada uno.

**Dos intentos además de M15.**

* **3992656066ED** tiene cero con sus 37 ecuaciones, en un sorteo. Solo le queda una dirección libre: las fuerzas fallan por 5,0 y no se pueden mover. Además, los términos de grado 9 son mayores que los cúbicos.
* **9099763C47ED** no dio cero en 162 intentos. Solo 16 de sus 20 ecuaciones tienen término a grado 9.

Ninguno mejora a M15 en un cero de verdad.

## 4. M15 con todas sus ecuaciones

Con 51 vevs, las 28 ecuaciones empiezan en grado 7 o menos. No queda ninguna escondida más arriba. Hay 35 incógnitas contra 25 ecuaciones independientes. El rango numérico confirma la cuenta: quedan 10 direcciones complejas libres.

Las moví por esas direcciones para encoger los términos altos y acercar fuerzas y familias.

| punto | coeficientes | vev mayor | fallo de fuerzas | Yukawas up | down | leptones |
|---|---|---:|---:|---|---|---|
| A | cúbicos exactos | 0,44 | 3,6 | 0,5; 0,008; 0,002 | 1; 0,03; 0,005 | 0,02; 0,001; 6·10⁻⁶ |
| B | cúbicos exactos | 0,50 | 2,9 | 0,15; 0,14; 0,0006 | 1; 0,03; 0,006 | 0,007; 0,0009; 7·10⁻⁶ |
| C | cúbicos exactos | 0,43 | 4,4 | 0,5; 0,2; 0,02 | 1; 0,01; 0,002 | 0,03; 0,002; 7·10⁻⁴ |
| D | calculados hasta grado 6 | 0,42 | 3,7 | 0,5; 0,06; 0,005 | 1; 0,15; 0,008 | 0,02; 0,001; 6·10⁻⁶ |
| E | calculados hasta grado 6 | 0,44 | 2,7 | 1; 0,2; 0,1 | 1; 0,3; 0,1 | 0,3; 0,07; 4·10⁻⁵ |

V queda entre 10⁻¹⁴² y 10⁻¹¹⁶. Los cinco puntos se siguen hasta grado 11.

**Reservas.**

* Las Yukawas son órdenes de magnitud, con coeficiente 1. El quark b sale con Yukawa 1, que solo vale si tan β es muy grande, y no se ha calculado la mezcla.
* El vev mayor, entre 0,42 y 0,50, es grande. En B, C y E los términos de grado 9 son entre un tercio y la mitad de los cúbicos: ahí la serie no está bajo control. En A son la cuarta parte. En D son dos tercios, y a grado 11 los del último grado bajan a la sexta parte.
* Un punto intermedio del sorteo de D se perdió al añadir el grado 10. El punto D de la tabla no.
* La vida del protón no se ha recalculado en estos puntos. En A la pareja d más ligera pesa unos 8·10¹³ GeV, por encima del punto que `m15-physics` dejó en el límite (9·10¹² GeV). Hay que rehacer la cuenta.

## 5. Fases y coeficientes de M15

**Fases.** En el conjunto de 42 vevs hay 15 combinaciones cúbicas y 3 de cuarto grado. Son independientes, así que redefinir las fases de los campos las absorbe todas. *Symbolic, con enteros.* Las primeras fases observables aparecen en grado 5. Pedir «las fases exactas de los cúbicos» no cambia nada: importan los tamaños.

**Calculado.**

* Los 180 cúbicos y los 303 términos de cuarto grado del contenido entero, con signo. Pasan los controles de simetría.
* En grado 5, dos de los seis términos que quedan en las F del conjunto de 42.
* En grado 6, 41 términos por integración numérica, con errores típicos de 0,004 a 0,05.

Con esos coeficientes y el resto sorteado, el cero de 42 vevs existe en tres sorteos de tres, a grado 12. Solo con los términos calculados también hay cero, pero de 10 de las 11 ecuaciones.

**Un aviso para quien use la fórmula cerrada de grado 6** (`coefficient_rule_value`). Da 2,745 en dos amplitudes de M15 donde la simetría oculta, junto con la integral numérica de sus compañeras, exige alrededor de 0,06. La integral cumple esa simetría donde se puede comprobar. He descartado los 11 valores cerrados de grado 6. No sé dónde está el error: puede ser la fórmula, o el uso fuera de sus condiciones.

**Lo que sigue sin conocerse.** Los términos con cuatro campos de giro desde grado 5; los 11 de grado 6 descartados; casi todo desde grado 7; y las correcciones a K. El cero es, por tanto, **genérico**.

No hay certificado para todos los valores de los coeficientes. En el conjunto de 42, la ecuación de 73.1 se cumple sola a primer orden gracias a otras dos, y la primera condición independiente cae en grados sin calcular.

## 6. Elegido, ajustado y reproducido

* **Elegido:** el contenido, la clase de orden 3, el conjunto de vevs, m_S entre 1 y 10 TeV y el punto en las 10 direcciones libres.
* **Ajustado:** las Yukawas de la tabla 4. Se buscaron con ese fin; no son predicción.
* **Reproducido:** ningún número medido.
* **Predicho por la estructura:** una pareja Q a la escala de las compañeras, y los cinco operadores ausentes de W.

## Registro propuesto

* R8600 (numerical, exact integers): *Independent code confirms the spectrum of M15, its single anomaly ratio and the order-3 class that forbids five proton operators in W*.
* R8601 (symbolic): *z3-contents and M15 do not conflict: the first asks for an ordinary proton Z3, the second is protected by the class of W*. Limita la frase de z3-contents.
* R8602 (numerical, exact integers): *19 of the 34 contents keep the light spectrum when W pairs fields class by class*. Coincide con la corrección de m15-physics.
* R8603 (numerical): *The 42-vev set of M15 has 28 F equations; three are gauge identities, leaving 25 against 26 unknowns*. Matiza el recuento de m15-physics.
* R8604 (numerical, one loop): *With free masses the 15 {Q} contents can meet the three forces and the four {L,e} contents miss by at least 0.62 for 1/alpha at least 4*.
* R8605 (numerical, exact integers): *The light second family of M15 comes from the vevs left off, not from the class of order 3*.
* R8606 (numerical, count): *On all class-0 vevs six of the 19 contents, B5D572C08D8E among them, have more independent F equations than unknowns*.
* R8607 (numerical, generic coefficients): *M15 has F = D = 0 on 51 vevs with all its 28 F equations, in three draws of three, followed to degree 11*.
* R8608 (numerical, orders of magnitude, chosen point): *Along its flat directions M15 reaches a hierarchical second family while the forces still miss by 2.7 to 4.4*.
* R8609 (symbolic): *No phase of the cubic and quartic terms on the 42-vev set of M15 is observable*.
* R8610 (numerical): *Exact cubic and quartic coefficients of M15; its zero survives with them*.
* R8611 (numerical): *Two closed degree-6 values of coefficient_rule_value break the hidden symmetry in M15*.

## Siguiente paso

1. Rehacer protón y neutrinos en los puntos A y D con `m15_physics_*.py`.
2. Aclarar la fórmula cerrada de grado 6 antes de usarla en otro contenido.
3. Probar 9099763C47ED a grado 11, donde aparecen sus 20 ecuaciones: es el único con margen +10 que acerca más las fuerzas que M15.

## Archivos

Desde `agents/opus-5.5-high/scripts`. Prueba: `M13_SIZES=3D9BBDB6B447 python relations4_test.py`. Pasa: espectro ligero, recuentos, los puntos A, B y C con sus 28 ecuaciones a grado 9, y dos controles de coeficientes.

* [relations4_check.py](../scripts/relations4_check.py), [relations4_light.py](../scripts/relations4_light.py), [relations4_count.py](../scripts/relations4_count.py), [relations4_subsets.py](../scripts/relations4_subsets.py): espectro y recuentos.
* [relations4_forces.py](../scripts/relations4_forces.py), [relations4_minors.py](../scripts/relations4_minors.py), [relations4_order.py](../scripts/relations4_order.py), [relations4_joint.py](../scripts/relations4_joint.py), [relations4_table.py](../scripts/relations4_table.py): fuerzas, familias y tabla.
* [relations4_sizes.py](../scripts/relations4_sizes.py): programa entero para acotar el fallo de fuerzas. No llegó a dar una cota útil en M15 (cota 0).
* [relations4_exact.py](../scripts/relations4_exact.py), [relations4_phases.py](../scripts/relations4_phases.py), [relations4_zero.py](../scripts/relations4_zero.py): coeficientes, fases y el cero de 42.
* [relations4_full.py](../scripts/relations4_full.py): los ceros completos.
* Datos: `data/relations4_*.json`.

Referencias: ninguna abierta en esta tarea.
