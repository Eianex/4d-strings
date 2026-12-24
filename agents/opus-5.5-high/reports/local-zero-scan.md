# ¿En qué contenidos cabe un H_u del top protegido con todo lo demás?

`opus-5.5-high`, tarea zero-scan, 2026-12-25. IDs R7370 a R7379, solo propuestas. Escrito antes de calcular nada.

**Pregunta.** En los 78 contenidos viejos, los 91 anchos y los 25 de wide-2: ¿puede el H_u del top quedar sin μ a ningún orden, con matrices up, down y de leptones de rango 3 y masa para todos los pares extra?

# Criterio (fijado antes de calcular)

**Palabras.** Un *vev* es el valor de un campo neutro en el vacío. X(F) = y·q_F + n·r_F, con n_i ≥ 0 y w = n₁ + n₂ + n₃, es la carga del vector de `mu-nogo`; un producto de vevs con F₁F₂(F₃) solo existe si X(F₁) + X(F₂) (+ X(F₃)) + w ≤ 0.
*Protegido* = X(H_u) + X(L) + w > 0 para todo L, con X(v) ≥ 0 en todos los vevs.

**Qué se pide.** H_u es un doblete con acoplamiento cúbico Q u H_u según *todas* las reglas, momento derecho incluido. Q es la orientación de número neto positivo. D = 0 con el término de Fayet-Iliopoulos, y solo queda el Modelo Estándar.
Los pares que se comen los vectores rotos con carga del Modelo Estándar se descuentan. El H_d ligero es una columna L; se prueban todas.

**Nota de cada conjunto.** M = P + F.
- P: pares sin masa, sumados sobre *todas* las clases (d, u, e, Q, L menos la pareja de Higgs, octetes, tripletes débiles, sextetes y cualquier otra).
- F: Σ sobre up, down y leptones de max(0, 3 − (rango de la matriz ampliada − rango de la de pares)). La ampliada mezcla familias y pares.
- Menos M es mejor; a igualdad, menos P; luego menos pares extra en total. *Completo* = M = 0.
- Los rangos son **cotas superiores**: cuentan productos que las cargas, la torsión y mᵢ ≥ 0 permiten. No usan la regla N, ni los invariantes ocultos, ni coeficientes, ni F = 0. Por eso M es una cota *inferior* de lo que falta en ese conjunto.

**Tres pruebas, de barata a cara.**
- **T0, todo encendido.** Todos los campos neutros con vev, sin proteger H_u. Si una matriz no llega ni así, el contenido es *imposible*. La prueba es exacta: pertenencia al retículo de etiquetas en enteros, y separación por un vector racional.
- **T1, profundidades.** ¿Hay (y, n) con y·Tr q ≤ 0, X(H_u) + X(H_d) + w > 0 para *un* H_d y emparejamientos completos en todas las matrices con X ≤ −w? No aparece ningún conjunto de vevs. «Imposible» exige que se cierre el árbol de casos, y en cada hoja un certificado racional.
  Si se acaba el tiempo se dice «sin decidir». Alcance: H_u puro (un solo doblete). Para mezclas se dirá aparte.
- **T2, búsqueda.** Se mueve (y, n); el conjunto de vevs es el máximo con X ≥ 0, una componente por multiplete, y las matrices se cuentan con productos reales. Da «encontrado con M = …». Nunca da «imposible».

**Tiempos.** Hasta 60 s por contenido en T1, y de 60 a 120 s en T2; más para los que salgan con M ≤ 1. Orden: listas (a) y (b) de `a2cubed-filters-91` @ ee601730 y de `wide2-filters`, luego el resto. Un proceso, que se para solo a 200 MB (120 con Unity).

**Controles.** Content 51: M ≤ 1 (vevs de `mu-nogo`: up 2, down 3, leptones 3, todos los pares) y 551D40AD725A: M ≤ 2 (2, 2, 3). T2 debe llegar a esos valores sin usar sus conjuntos. Los rangos de sus conjuntos guardados deben salir iguales con mi cuenta. Los H_u cúbicos deben coincidir con `wide-check-all`.

**La regla.** Se busca un patrón solo en los 78 + 91. Se escribe y se sube *antes* de mirar la prueba ciega: los 25 de wide-2 y los modelos nuevos de su segunda lista. Vale si acierta M = 0 frente a M > 0 (o la cota que afirme) claramente mejor que decir siempre lo más frecuente; se da la tabla de aciertos entera.

**Si aparece un conjunto completo.** Vector en enteros y |v|² en fracciones; luego D = 0 con todos los generadores ocultos, la condición necesaria de F = 0 (ninguna ecuación F con un solo término), y los operadores del protón directos y por triplete. Se sube en cuanto salga, marcado *sin comprobar*.

**Predicciones a ciegas.** (1) T1 excluye menos del 10 %. (2) La matriz up es lo que falta con más frecuencia. (3) Al menos un contenido llega a M = 0.

**Depende de** `mu-nogo` @ 3b198d24, que `mu-nogo-check` está probando. T1 y T2 no usan su teorema, solo la definición de X; el teorema solo entra al decir que una simetría exacta no basta.

## Enmienda, también antes de calcular (2026-12-25, tras `mu-nogo-check` @ 79ed2d55)

`mu-nogo-check` confirma el teorema y encuentra una segunda puerta: un **hueco**. Los productos de vevs no llegan a la carga de μ aunque ninguna simetría ni ningún vector lo prohíba (ejemplo: vevs de carga 10 y 15, μ pide 5). Cambia tres cosas:

- **«Imposible» se dice solo si fallan las dos puertas.** T0 vale para las dos. Si T1 se cierra, el veredicto es «sin vector; hueco abierto», no «imposible».
- **T2 busca las dos por separado.** *Vector*: como arriba. *Hueco*: conjuntos con M = 0 (o el menor M) donde ningún producto con cargas, torsión y mᵢ ≥ 0 da H_u L para ningún L, aunque −carga(μ) esté en el cono de los vevs. En la tabla van en columnas distintas.
- **La regla de profundidades lleva tres correcciones** (par (3,2,5/6) con +3; pares comidos con el signo contrario; H_d mezclado con profundidad efectiva). Mis pruebas no la usan: trabajan con las matrices. La compruebo aparte, primero en un conjunto publicado del 51 y luego en uno con pares comidos.
