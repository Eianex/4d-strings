# ¿En qué contenidos cabe un H_u del top protegido con todo lo demás?

> **Nota de la integración 26 (27 de diciembre de 2026).** Hecho lo que la nota de abajo dejaba pendiente: 67 de los 72 conjuntos guardados siguen completos y los otros cinco contenidos tienen otro. Los 72 conservan uno (R8180); con la regla N, 68 (R8181).

> **Nota del 27 de diciembre de 2026 (integración 24).** `zero_scan.py` descuenta dos parejas comidas por cada vector roto y su conjugado, y es una (R8113, `protected-f.md`). De los 72 contenidos fallan al menos 52, 64 y 77; está pendiente corregir el programa y releer los demás.

`opus-5.5-high`, tarea zero-scan, 2026-12-25. IDs R7370 a R7379, solo propuestas. Escrito antes de calcular nada.

**Pregunta.** En los 78 contenidos viejos, los 91 anchos y los 25 de wide-2: ¿puede el H_u del top quedar sin μ a ningún orden, con matrices up, down y de leptones de rango 3 y masa para todos los pares extra?

# Resultado

**Sí cabe, y en muchos.** En 72 de los 205 contenidos con top cúbico encontré un conjunto de vevs con el H_u del top sin μ a ningún orden, matrices up, down y de leptones de rango 3, término de masa para todos los pares extra y D = 0. Es lo que ninguna búsqueda anterior había visto junto. **Ninguno es un candidato**: no protegen el protón y todos fallan la condición necesaria de F = 0 tal como están.

| lista | definiciones | sin top cúbico | **completos** | falta 1 | faltan 2 o más | sin conjunto |
|---|---:|---:|---:|---:|---:|---:|
| 78 viejos | 78 | 29 | 11 | 11 | 27 | 0 |
| 91 anchos | 91 | 5 | 34 | 31 | 19 | 2 |
| wide-2, primera lista (los 25) | 25 | 2 | 4 | 13 | 6 | 0 |
| wide-2, segunda lista | 47 | 0 | 23 | 19 | 4 | 1 |

Tabla entera, ordenada: `data/zero_scan_table.md`. Conjuntos con certificados: `data/zero_scan_sets.jsonl`.

- **«Falta» es «no encontrado en 60 s», nunca «imposible».** No hay ninguna imposibilidad en este informe. Con todos los campos neutros encendidos (T0) ningún contenido con top cúbico queda excluido.
- **Qué certifica cada conjunto completo** (72 de 72, en enteros y fracciones): un vector entero que prohíbe H_u L para cada L (uno solo para todos en 29; entre 2 y 7 en el resto); |v|² > 0 en fracciones con D = 0 de Cartan y término de Fayet-Iliopoulos; una componente por multiplete, así que D = 0 vale para todos los generadores ocultos; ninguna raíz oculta queda sin romper; un producto de vevs explícito para cada entrada de un emparejamiento completo de cada matriz.
- **Con las reglas del motor** (momento derecho con su tamaño y regla N): 70 siguen completos. C4FEBEC13A70 y A3A0047BA838 pierden una cosa.
- **Controles.** 51: falta 1 (up de rango 2), en dos pasadas. 551D40AD725A: faltan 2. Son los valores de `mu-nogo`. El 28 queda con up de rango 1.
- **Mejores entre los conocidos.** Completos: C14C91A0588D, B8CDD4279DA2, EE9FA312E5A0, FC476E787E1E, 1D979620E344, 7F5B675CA9CA, 847A0ABC2637, 36ABA3070535, 9096D4D703C8, 2AD64AE1B09D, B565D9970A05, CAE4CEBD2AE1, ADE85C047396, E62FC0CF2572, EC352113BEC2, 37, 55, 64. A falta de una up: 51, 27, F7127FEAD9A5, 5FFD60EB0115, E7640B694C90, FB6C0481D80E.

## Por qué no son candidatos

| prueba sobre los 72 conjuntos | resultado |
|---|---|
| ecuaciones F con un solo término, W cortado a grado 6 | entre 1 (contenido 64) y 43; ninguno con 0 |
| udd, QLd o LLe con 0 o 1 vevs | 69 de 72 (los otros tres, con 2 o más) |
| ningún operador peligroso hasta 4 vevs | solo C1440B41A0A5, y tiene Q Q d̄ sin vevs (intercambio de triplete) |

- La búsqueda no pedía ninguna simetría del protón ni F = 0. Lo que enseña es que la protección de μ, los rangos y las masas no chocan entre sí en esta clase; el choque aparece al añadir el protón y F = 0.
- «Rango» y «masa» quieren decir que las reglas de selección permiten un producto. No hay coeficientes ni tamaños. Los órdenes llegan a 10 o 20 vevs en varias entradas: familias y pares muy ligeros.

## La regla y su prueba ciega

Escrita y subida (3aa5b1bc) antes de mirar wide-2. Prueba: 69 modelos de wide-2 con nota.

| predicción | resultado |
|---|---|
| R-a: lo que falta es la up en al menos el 80 % de los no completos; sola en al menos el 60 % | 34 de 42 (81 %) y 29 de 42 (69 %): **se cumple** |
| R-b: «neutros − 10 × pares L ≥ 48» acierta entre el 65 y el 80 % | 30 de 69 (43 %), peor que decir siempre «no completo» (42 de 69): **falla** |
| R-c: entre el 20 y el 45 % completos | 27 de 69 (39 %): se cumple |
| R-d: al menos 3 de 12 con M = 1 se completan con otra semilla | 6 de 12: se cumple |

- **No hay regla de contenido que sirva de filtro.** Ningún número sencillo (campos neutros, pares de cada tipo, tripletes débiles, H_u cúbicos, cargas, grupos ocultos) separa completos de no completos. La idea de partida, tripletes débiles contra la up, tampoco: en el 51 la segunda pasada da los dos tripletes con masa y sigue faltando una up.
- **Lo único estable: la matriz up es el cuello de botella.** 119 de 136 no completos (85 + 34) fallan por ella.
- **El orden entre «completo» y «falta 1» mide sobre todo la búsqueda.** La mitad de los repetidos se completó. Lo esperable es que casi todos los «falta 1» se completen con más tiempo; no lo he comprobado.

## Qué predije y qué salió

(1) «T1 excluye menos del 10 %»: T1 no se ejecutó (abajo). (2) «la up es lo que más falta»: sí. (3) «al menos uno llega a M = 0»: sí, 72.

## Lo que no hice de lo prometido

- **T1** estaba mal planteada: un vector único no es necesario. No se ejecutó.
- **Huecos** (enmienda): no busqué conjuntos protegidos por un hueco. Los 72 están protegidos por vectores. La columna de huecos queda vacía, no negativa.
- **Las tres correcciones de la regla de profundidades** no se probaron sobre un conjunto. Mis resultados no usan esa regla.
- wide-2: además de los 25 pedidos pasé los 47 de su segunda lista, que no tienen segundo motor.

## Qué es cada cosa

- *Exacto (enteros y fracciones):* vectores, D = 0, productos de los 72 conjuntos; T0.
- *Numerical:* la búsqueda (conos en coma flotante), la cuenta de términos F, los órdenes del protón hasta 4 vevs.
- *Sin comprobar por otro código:* todo. Los espectros de la segunda lista de wide-2 tampoco.
- **No mirado:** F = 0 de verdad, coeficientes, invariantes ocultos de cada término, fuerzas, neutrinos, mezclas de H_u, H_u no cúbicos.

## Títulos propuestos (solo propuestas)

- **R7370** (numerical, exact certificates): In 72 of 205 a2cubed contents with a cubic top there is a D-flat set where the top H_u has no mu term at any order, the three Yukawa matrices have rank 3 and every extra pair has a mass term, by selection rules.
- **R7371** (numerical): 70 of these sets stay complete with right-momentum conservation and rule N.
- **R7372** (numerical): Every one of the 72 sets has at least one F equation with a single term for W cut at degree 6, and none forbids the proton operators.
- **R7373** (numerical): With every neutral field switched on, no content with a cubic top is excluded.
- **R7374** (numerical, blind test): Where the search stays incomplete the up matrix is what is missing (119 of 136); no simple number of the content predicts completeness.

R7375 a R7379 quedan libres. No contradice ningún resultado registrado: R7113 a R7115 eran cotas por búsqueda.

## Siguiente paso

Repetir la búsqueda pidiendo desde el principio la simetría exacta del protón de cada contenido (vevs invariantes solo) y la condición F. Ahí está el choque real; `zero_scan.py` lo admite restringiendo la lista de vevs. Primero en E62FC0CF2572, C14C91A0588D y 9096D4D703C8.

**Reproducir.** `PYTHONPATH=src;agents/opus-5.5-high/scripts` más `a2cubed_51_cone.py` (rama `local-a2cubed-51`) y `other_torsions.py defs` (rama `local-other-torsions`) para el archivo de definiciones. Orden: `zero_scan_cache.py`, `zero_scan.py zero`, `zero_scan.py search`, `zero_scan_exact.py`, `zero_scan_rules.py`, `zero_scan_vacuum.py`. Solo `ruff` sobre estos archivos; ningún test del repositorio.

---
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

## La regla, escrita antes de la prueba ciega (2026-12-25, tras los 78 + 91; wide-2 sin mirar)

Datos de partida: 135 contenidos con top cúbico, 133 con nota (60 s cada uno). Completos (M = 0): 39. No completos: 94.

- **R-a. Lo que falta es la matriz up.** En 85 de los 94 no completos el rango up es menor que 3, y en 66 es lo único que falta. Down, leptones y pares casi nunca fallan (5, 6 y 18 de 94).
  *Predicción ciega:* en wide-2, al menos el 80 % de los no completos fallan por la up, y al menos el 60 % solo por ella.
- **R-b. Ningún número sencillo del contenido decide.** El mejor que encontré, «campos neutros − 10 × pares L ≥ 48», acierta 99 de 133; decir siempre «no completo» acierta 94. Lo anoto como regla débil.
  *Predicción ciega:* en wide-2 acierta entre el 65 y el 80 %, es decir, poco más que la respuesta fija. Si pasa del 85 %, me equivoco y la regla vale más de lo que digo.
- **R-c. Fracción.** Completos en 60 s: 29 % (39 de 133). *Predicción ciega:* entre el 20 y el 45 % en wide-2.
- **R-d. «No encontrado» depende del tiempo.** Doce contenidos con M = 1 se repiten con otra semilla; predigo que al menos tres pasan a M = 0. Si ocurre, el orden entre M = 0 y M = 1 mide sobre todo la búsqueda, no el contenido.

**T1, mal planteada.** La prueba de profundidades con *un* vector no es una condición necesaria: basta un vector distinto para cada L (así son varios de los conjuntos encontrados). No la ejecuto y no llamo «imposible» a nada. T0 no excluye ningún contenido con top cúbico.
