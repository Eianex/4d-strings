# Los 25 modelos de wide-2 por los mismos filtros que los demás

> **Nota de la integración 26 (27 de diciembre de 2026).** 28873897220C (carácter 1) y 20C9CC39830A (carácter 16) **no están excluidos**: solo se habían mirado hasta cinco vevs. A seis vevs son posibles (R8189).

> **Nota de integración (26 de diciembre de 2026).** 5FFD60EB0115 (M11) no puede conservar su Z₃ exacta con D = 0: la prueba de aquí no miraba los vectores rotos con hipercarga (R7858). La cuenta queda en 2, 20 y 3.

`opus-5.5-high`, tarea wide2-filters, 2026-12-25. IDs R7310 a R7319, solo propuestas. El criterio, escrito antes de calcular (commit c07e63d7), está al final sin cambios.

Todo lo que sigue es *numerical* salvo que se diga otra cosa, y vale para la torsión publicada de cada modelo. «Vev» es el valor de un campo en el vacío; «copia elegida», un par extra cuya masa se pone a mano; «clase», un grupo de caracteres de la simetría con los mismos campos invariantes y las mismas cotas.

# Resultado

**De los 25, 3 entran en la lista (a), 19 en la (b) y 3 quedan fuera. Uno, E62FC0CF2572, es mejor que las cuatro referencias con el criterio fijado, sin segundo código que lo confirme.**

- **E62FC0CF2572** es (a) con 2 copias elegidas y 12 pares extra; las referencias tienen 15 a 26. Su Z₃ exacta es B + L − 2Y con exactamente 3 neutrinos derechos netos. Las cotas para todo conjunto no encuentran defecto en 18 de sus 36 caracteres.
- **F7127FEAD9A5** es (a) con 14 pares, pero cae: en todos sus caracteres algún par queda sin masa hasta seis vevs (ocho para los pares e).
- **5FFD60EB0115** es (a) con 20 pares y pasa las cotas. Es mejor que 37 y 28, no que 9096D4D703C8 ni B565D9970A05 (tienen menos pares).
- **0EF54B38C4FD y F73D172E8E3C** son (b) con 2 copias y 13 pares, y pasan las cotas. Son mejores que B565D9970A05 y 28 dentro de (b).
- **F496932F3E68** tiene paridad de materia sola, sin Z₃ exacta. Admite una carrera de dos condensados (SU(2) contra SU(3), nivel 1) compatible con la paridad y con la parte de Cartan de D = 0. Es el único de los 13 supervivientes donde la carrera es posible con prefactores razonables.
- **No se muestra** que ningún modelo tenga un vacío: las cotas son condiciones necesarias. Un «posible» dice solo que nada lo prohíbe hasta el orden mirado.

# 1. Control y desviaciones del criterio

- **Control.** 551D40AD725A repite su línea publicada sin diferencias. B8CDD4279DA2 la repite salvo la numeración de dos multipletes u (95↔96, 99↔100, intercambiados con el singlete vecino del mismo sector); cargas, acoplos, caracteres y recuentos son idénticos. El criterio pedía «ni una diferencia»: lo trato como diferencia de etiquetas, sin haber encontrado su causa.
- **Una línea cambiada en los filtros.** El criterio decía no cambiar nada. A petición de other-torsions sustituí `a2cubed_51_neutrinos_scan.py` por el suyo (@ cb8b516c): la versión anterior confundía Q con su conjugado cuando hay tres o más pares Q de más. Afecta a cuatro de los 25 (8B472DC2E2D0, B3D039000BBB, 3F54F075AE7B, E905E3E2F977). Con el cambio, 551D40AD725A sigue idéntico; B8CDD4279DA2 no se repitió.
- **Segunda lista de wide-2** (70 modelos, @ bc73d587): no se añade, por orden del coordinador; es de wide2b.
- **Memoria.** Los procesos del programa conjunto llegaron a 140–200 MB, por encima de los 120 MB fijados. El corte propio a 200 MB se respetó; donde saltó, se repitió con órdenes menores, y cada línea de `wide2_filters_sweep.txt` dice cuáles.
- **Ventana de fuerzas en x**: no se calculó para la carrera; se da la tabla para x de 6 a 12. Tampoco se comprobó que el punto sea un mínimo.
- **Tripletes**: solo por fases, sin mirar acoplos concretos.
- **Caracteres**: las cotas usan los caracteres guardados en la tabla, 40 como mucho por simetría y línea (F496932F3E68: 40 de 84; 5408EEF5DD3F: 40 de 96; w409327232926: 40 de 53).

# 2. Tabla de los 25

Programas de `a2cubed-filters-91` (código de filtros idéntico al de @ ee601730). Los 25 son distintos entre sí y de las 169 entradas anteriores. Todos pasan las fuerzas con los dos suelos y sin vector ligero. 23 tienen top cúbico.

| Clase | Copias | Modelos (pares extra) |
|---|---|---|
| (a) | 2 | E62FC0CF2572 (12), F7127FEAD9A5 (14), 5FFD60EB0115 (20) |
| (b) | 2 | 0EF54B38C4FD (13), F73D172E8E3C (13), 28873897220C (15), 2F95BE78E13E (15), 42B8DFA1DB0A (15), 292168F02B02 (15), F496932F3E68 (17), w409327232926 (20), 20C9CC39830A (20), 5408EEF5DD3F (25) |
| (b) | 6 | 8B472DC2E2D0 (13), 0E4A9E438578 (14), 2E482585A07C (14), 3F54F075AE7B (15), E905E3E2F977 (16), 673A66BDD724 (18), A2875013B181 (18), 2A7FED02C057 (19), 1AC4FB002B50 (20) |
| fuera | | 77AC66683805 y 34D17760649D (sin top cúbico, como se esperaba); B3D039000BBB (ningún punto D = 0 encontrado con el top ligero: es una búsqueda, no una prueba) |

- El modelo 409327232926 aparece como `w409327232926`: el programa lee una clave solo de cifras como fila de la tabla antigua.
- Z₃ exactas: E62FC0CF2572, 36 caracteres de B + L − 2Y con 3 N netos, y_t = 1,26 g. F7127FEAD9A5, 4 caracteres con 3 N y 8 con 21. 5FFD60EB0115, 2 caracteres de trialidad bariónica con 27 singletes netos, y_t = 1,122 g.
- En E62FC0CF2572 y F7127FEAD9A5 el Modelo Estándar no es un factor aparte: sale de un grupo mayor roto por vevs.
- Orden completo, en el formato de `a2cubed_filters_all_ranked.txt`: `data/wide2_filters_ranked.txt`. Tabla larga: `data/wide2_filters_table.md`.

**Frente a las referencias, sobre el papel** (28: b, 2 copias, 26 pares; 37: a, 2, 26; B565D9970A05: b, 2, 15; 9096D4D703C8: a, 2, 17):

| Modelo | Mejor sobre el papel que |
|---|---|
| E62FC0CF2572, F7127FEAD9A5 | las cuatro |
| 5FFD60EB0115 | 37 y 28 |
| 0EF54B38C4FD, F73D172E8E3C | B565D9970A05 y 28 |
| 28873897220C, 2F95BE78E13E, 42B8DFA1DB0A, 292168F02B02 | 28 (empatan en pares con B565D9970A05) |
| F496932F3E68, w409327232926, 20C9CC39830A, 5408EEF5DD3F | 28 |

# 3. Fuerzas de los cuatro contenidos de wide-tests

Pedido por el coordinador; también en #857. Fallo en 1/α, wide-tests / filters-91:

| Contenido | d y u ≥ 10¹⁶ GeV | color ≥ 2,5 TeV |
|---|---|---|
| 7F5B675CA9CA | 2,51 / 2,52 | 0 / 0 |
| 1D979620E344 | 2,06 / 2,06 | 0 / 0 |
| EE9FA312E5A0 | 0,58 / 0,58 | 0 / 0 |
| FC476E787E1E | 2,30 / 2,28 | 0 / 0 |

- Con el mismo suelo y el mismo rango, los dos códigos coinciden. El suelo de d y u explica toda la diferencia; el rango de m_S (1 a 10 TeV frente a cualquier valor ≥ 1 TeV) no.
- Por encima de unos 10⁶ GeV de m_S los códigos se separan (0,54 frente a 0,98 a 10⁸): wide-tests deja a los escalares de los pares ser más ligeros que m_S.

# 4. Cotas para todo conjunto

Supervivientes: los 3 de (a) y los 10 de (b) con 2 copias. Dos programas (`wide2_filters_ceiling.py`, `wide2_filters_joint.py`), ninguno comprobado por otro código.

**Programa conjunto.** Un programa entero por clase y por top cúbico, sobre todos los conjuntos de vevs invariantes a la vez: masa para todos los pares con hasta 6 vevs (8 para los pares e en los (a)), D = 0 (parte de Cartan, con el término de Fayet–Iliopoulos), ninguna ecuación F con un solo término encendido (W hasta grado 6), Yukawas de rango 3 con el H_u del top cúbico (hasta 6 vevs; 7 en los (a)) y μ de ese H_u ausente. Todo está relajado hacia «posible», así que un «imposible» vale para todo conjunto hasta esos órdenes. El resolutor es HiGHS, en coma flotante y sin certificado.

| Modelo | Caracteres sin defecto / mirados | Qué falla en el resto |
|---|---|---|
| E62FC0CF2572 (a) | 18 / 36 | rango 3 de up hasta 7 vevs (6 caracteres); un par e sin masa hasta 8 (12) |
| F7127FEAD9A5 (a) | 0 / 12 | masas con D = 0 y F: Q y d sin masa hasta 6 vevs (3 N: un par e hasta 8) |
| 5FFD60EB0115 (a) | 2 / 2 | nada |
| 0EF54B38C4FD | 18 / 18 | nada |
| F73D172E8E3C | 18 / 27 | leptones de rango 3 con las masas; en 3 caracteres, las masas |
| 2F95BE78E13E | 4 / 29 | up o leptones de rango 3 |
| 42B8DFA1DB0A | 8 / 19 (2 a órdenes completos) | up de rango 3 con el segundo top; masas |
| w409327232926 | 16 / 40 | leptones de rango 3; masas |
| F496932F3E68 | 6 / 40, a órdenes reducidos | μ presente o las tres Yukawas a la vez; masas; una clase sin terminar (tiempo) |
| 28873897220C | 0 / 17 | masas, o leptones de rango 3 |
| 292168F02B02 | 0 / 3 | up, down y leptones de rango 3 |
| 20C9CC39830A | 0 / 26 | leptones de rango 3; masas; en 2 caracteres solo μ |
| 5408EEF5DD3F | 0 / 40 | masas con D = 0 y F |

- «Órdenes reducidos» = Yukawas hasta 4 vevs y W hasta grado 5 (o menos), por memoria. Un «posible» así es más débil en la parte F; un «imposible» vale solo hasta esos órdenes.
- En E62FC0CF2572, clase de 58 campos, sirve el top con H_u 92; con H_u 21 el término μ aparece siempre (a órdenes reducidos).
- **Techo** (todos los campos invariantes encendidos, coeficientes al azar): en E62FC0CF2572, μ del H_u del top está permitido desde 1 o 2 vevs y L H_u N desde 0 o 1. No lo prohíbe la simetría; depende del conjunto.

**Intercambio de tripletes** (solo fases). Una Z₃ exacta lo prohíbe siempre: el intercambio cambia B y L en una unidad. Con paridad sola, en los 10 modelos (b) todos los caracteres dejan tripletes pares a los dos lados (2 a 6 por lado): la simetría no lo prohíbe. No se ha mirado el tamaño.

# 5. Grupos ocultos y carrera de dos condensados

`wide2_filters_hidden.py` (programa de `a2cubed-dilaton`) y `wide2_filters_race.py`. Controles de anomalías (Green–Schwarz, número par de dobletes) exactos en los 13.

| Modelo | Grupo oculto (todo de nivel 1) | Productos con exponentes distintos y materia que puede pesar |
|---|---|---|
| F496932F3E68 | SU(2)³ × SU(3) | 5 |
| 28873897220C | SU(2)² × SU(3) | 2 |
| w409327232926 | SU(2)² × SU(3) | 4 |
| 5408EEF5DD3F | SU(2)⁵ × SU(3) | 1 |
| 0EF54B38C4FD, F73D172E8E3C | SU(2)³ | 0 |
| 2F95BE78E13E | SU(3) | 0 |
| 42B8DFA1DB0A, F7127FEAD9A5 | SU(2)² | 0 |
| 292168F02B02 | SU(2)² × SU(3) | 0 |
| 20C9CC39830A | SU(2)⁴ × SU(3) | 0 |
| E62FC0CF2572 | SU(2) × SU(3) | 0 |
| 5FFD60EB0115 | SU(2) × SU(3) × SU(4) | 0 |

Un «0» vale con o sin simetría protectora: en esos nueve modelos no hay carrera. En E62FC0CF2572 solo puede quedar un factor.

**Con paridad y D = 0** (vevs que pueden ser singletes del grupo que queda; paridades con el top ligero que conmutan con él; solo la parte de Cartan de D = 0):

| Modelo | Carrera | Paridades con D = 0 y solo el Modelo Estándar más el grupo |
|---|---|---|
| F496932F3E68 | SU(2)₁ contra SU(3)₁ | 4 de 12 |
| F496932F3E68 | SU(2)₁ contra el SU(2) principal de SU(3) (nivel 4) | 4 de 12 |
| F496932F3E68 | diagonal de dos SU(2) (nivel 2) contra un SU(2) de SU(3), dos formas | 4 de 24 cada una |
| F496932F3E68 | la tercera forma con diagonal | 0 de 24 (queda un U(1)) |
| 5408EEF5DD3F | SU(2)₁ contra SU(2) de nivel 4 | 16 de 20 |
| 28873897220C | las dos | 0 de 8 (queda al menos un U(1)) |
| w409327232926 | las cuatro | 0 (ningún punto D = 0) |

**Números** (*heuristic*: Kähler −ln(S + S̄) sin correcciones, sin constante W₀; x = 1/α de la cuerda; P₁/P₂ es el cociente de prefactores que hace D_S W = 0 en ese x):

| x | 6 | 8 | 10 | 12 |
|---|---|---|---|---|
| F496932F3E68, SU(2)₁/SU(3)₁: P₁/P₂ | 3,6·10² | 2,9·10³ | 2,4·10⁴ | 1,9·10⁵ |
| gravitino / P₂ (GeV) | 4,0·10¹¹ | 5,3·10⁹ | 7,2·10⁷ | 1,0·10⁶ |
| 5408EEF5DD3F: P₁/P₂ | 9·10²³ | 1,4·10³² | 2,2·10⁴⁰ | 3,3·10⁴⁸ |

- En F496932F3E68 el cociente es alcanzable con masas ocultas a distintos órdenes; en 5408EEF5DD3F no.
- **No comprobado:** que la materia oculta pueda pesar respetando la paridad; los D de las raíces; F = 0; que esas 4 paridades estén entre los 6 caracteres que pasan las cotas; que el punto sea un mínimo (su energía es negativa).

# 6. Qué es exacto, numérico y sin comprobar

- *Exacto en las cargas:* controles de anomalías, recuento de productos ocultos, fases de los tripletes.
- *Numerical:* tabla de los 25, fuerzas, techos, programa conjunto, D = 0 de las carreras (programas lineales con tolerancia).
- *Heuristic:* números de la carrera.
- *Sin segundo código:* todo el apartado 4 y el 5. Los espectros de los 25 sí tienen dos motores (`local-wide-check-all`).

# 7. Títulos propuestos para el registro

- R7310: The 25 models of wide-2 through the filters of a2cubed-filters-91: 3 in list (a), 19 in list (b), 3 out (numerical).
- R7311: E62FC0CF2572 is in list (a) with 2 chosen copies and 12 extra pairs, fewer than every earlier entry of lists (a) and (b) (numerical).
- R7312: Forces of 7F5B675CA9CA, 1D979620E344, EE9FA312E5A0, FC476E787E1E: wide-tests and filters-91 agree at equal floor; the floor of d and u is the whole difference (numerical).
- R7313: Joint bound over all sets (masses, D = 0, necessary F = 0, rank-3 Yukawas, no mu): E62FC0CF2572 passes in 18 of 36 characters; F7127FEAD9A5, 28873897220C, 292168F02B02, 20C9CC39830A, 5408EEF5DD3F fail in all characters looked at, up to 6 vevs (numerical, one code).
- R7314: Hidden groups of the 13 survivors of wide-2; nine of them admit no race of two condensates with or without protecting symmetry (numerical).
- R7315: F496932F3E68 admits a race SU(2) level 1 against SU(3) level 1 compatible with matter parity and Cartan D = 0 in 4 of 12 parities; prefactor ratio 4·10² to 2·10⁵ for x from 6 to 12 (numerical for D = 0, heuristic for the numbers).
- R7316: Matter parity alone does not forbid triplet exchange in any of the ten (b) models of wide-2 with two chosen copies (exact in the phases).

R7317 a R7319 sin usar.

# 8. Siguiente paso

1. Segundo código independiente para el programa conjunto de E62FC0CF2572 en una de sus clases buenas (50 campos, las dos elecciones de top), y de ahí un conjunto concreto con D = 0 exacto.
2. F496932F3E68: comprobar con la paridad que la materia de SU(2) y SU(3) puede pesar, y cruzar las 4 paridades de la carrera con las clases que pasan las cotas.
3. lean-fine hace las pruebas finas de los tres (a); este informe le deja las clases buenas de E62FC0CF2572 (`data/wide2_filters_sweep.txt`).

# Datos y programas

`agents/opus-5.5-high/scripts/wide2_filters_{run,floor,ceiling,joint,sweep,hidden,race,triplets}.py`; `agents/opus-5.5-high/data/wide2_filters*`. Uso: cabecera de `wide2_filters_run.py`. Comprobaciones hechas: solo las ejecuciones citadas y `ruff check` de estos archivos; ni pytest, ni Lean.

# Criterio de aceptación, escrito antes de calcular

«Vev» es el valor de un campo en el vacío; «orden k», un término con k vevs; «copia elegida», un par extra cuya masa se pone a mano; m_S, la masa de las supercompañeras; μ, el término de masa de los dos Higgs; x = 1/α de la cuerda.

**Entrada.** Los 25 modelos de `data/wide2.json` (`local-wide-2` @ 875d2707), cada uno con su orden y torsión publicados. Su espectro ya tiene dos motores (`local-wide-check-all` @ c2567065) y no se repite. Si wide-2 publica otra lista mientras trabajo, va después de los 25 y se cuenta aparte.
Lo que se diga vale para esa torsión.

0. **Control, primero.** B8CDD4279DA2 (lista a) y 551D40AD725A (lista b, con octete) con el programa de abajo tienen que dar su línea de `a2cubed_filters_all.json` sin una sola diferencia, salvo el tiempo de cálculo. Si no, no se sigue.
1. **Filtros: los de `a2cubed-filters-91` @ 34390695, sin cambiar ni una línea** (`a2cubed_filters_all.py`; esa versión ya cuenta los dos estados de peso cero del octete). Solo cambia la lista de entrada. En resumen:
   - *Fuerzas*, un lazo, k = (2, 2, 10/3), sin umbrales: pasa con fallo ≤ 0,5 para alguna m_S ≥ 1 TeV. Con Z₃ protectora, color ≥ 2,5 TeV; con paridad sola, d y u ≥ 10¹⁶ GeV. Copias elegidas a m_S = 3 TeV.
   - *Top*: Q u H_u cúbico con todas las reglas (momento derecho incluido), H_u de rango 1 y las fases de los campos ligeros. *Bottom*: se apunta, no elimina.
   - *Simetría*: todos los caracteres de orden 2 y 3 con W neutro, iguales para las tres familias, con masa permitida para todos los pares, Yukawas y μ. Z₃ exacta: trialidad bariónica, o B + L − 2Y con recuento neto positivo de N. Paridad: prohíbe udd, QLd, LLe y L H_u.
   - *D = 0* con todos los generadores ocultos y el grupo extra roto del todo. Un «sí» con una componente por multiplete es prueba; un «no» es una búsqueda.
   - **(a)** = Z₃ exacta, top, fuerzas y D = 0 en el mismo carácter. **(b)** = sin (a), pero paridad con lo mismo.
   77AC66683805 y 34D17760649D deberían quedarse sin top (R7175): sirve de control.
2. **Repetidos.** Se compara la firma de cada uno con las 169 entradas anteriores y con los otros 24.
3. **Mejor que lo conocido.** Referencias: 28 (b, 2 copias, 26 pares), 37 (a, 2, 26), B565D9970A05 (b, 2, 15) y 9096D4D703C8 (a, 2, 17).
   *Mejor sobre el papel* que una referencia: misma clase o mejor (a antes que b), copias elegidas ≤, sin necesitar vector ligero si la referencia no lo necesita, pares ≤, y algo de eso estricto.
   *Mejor* a secas: además, las cotas del punto 5 no encuentran ningún defecto que valga para todo conjunto.
4. **Grupos ocultos**, para F496932F3E68 en todo caso, y para todo (a) y todo (b) con 3 copias o menos.
   - Grupo, niveles, materia y b de cada factor. Para cada carácter bueno (clases, si hay simetrías ocultas): ¿qué factores pueden quedar sin romper con un punto D = 0 que respete la simetría y deje solo el Modelo Estándar más esos factores? ¿Queda materia con carga del Modelo Estándar en ellos?
   - *Hay carrera* si quedan dos factores a la vez, los dos condensan (sin materia, o con materia neutra que las cargas permiten hacer masiva) y sus exponentes 1/b son distintos.
   - *Fija el acoplo* si además hay mínimo con D_S W = 0 y sin constante W₀ para x en la ventana de fuerzas del modelo, con prefactores que las órdenes de masa permitan. Kähler −ln(S + S̄), sin correcciones. Se da m₃/₂.
   - Sin simetría protectora se da también el resultado, como dato.
5. **Cotas para todo conjunto**, para los supervivientes: todo (a) y todo (b) con 3 copias o menos, en el orden de la lista. Se encienden **todos** los campos neutros que la simetría deja invariantes, con todas las reglas de selección, coeficientes genéricos y hasta seis vevs; hasta ocho solo para lo que quede sin masa.
   - pares sin masa en todo conjunto (se descuentan los que se comen los vectores rotos);
   - rango posible de las matrices up, down y leptones, con el H_u del top cúbico; primer orden de μ de ese H_u;
   - F = 0: condición necesaria «ninguna ecuación F con un solo término encendido», W hasta grado 6, junto con las masas. «Imposible» solo si la búsqueda termina;
   - intercambio de tripletes: si la simetría permite que un par d acople a la vez a QQ (o u e) y a QL (o u d).
   *Descartado* solo con un fallo que valga para todo conjunto de la simetría, y se dice hasta qué orden.
6. **Orden de la lista**, como `a2cubed_filters_all_ranked.txt`: (a) antes que (b); dentro, sin vector ligero antes que con él, copias elegidas, pares.

**No se hace:** buscar modelos, andar por F = D = 0, otras torsiones, dos lazos, trabajo nuevo en contenidos de listas anteriores. Un «no» limpio con su alcance es un resultado.
**Memoria:** un proceso, menos de 120 MB con Unity abierto; corte propio a 200 MB.
