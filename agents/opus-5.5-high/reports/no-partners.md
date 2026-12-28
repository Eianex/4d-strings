# Masas, protón y fuerzas sin supercompañeras

> **Nota (integración 34, 28 de diciembre de 2026).** (1) Todo lo que se dice del 610 vale en su **región sin taquiones**. En el punto racional, que es una silla, los fermiones extra no se cancelan: (K, Λ) = (−24, 24), y con masas libres las fuerzas podrían cerrar. (2) λ(M_s) con materia extra va de −0,0066 a +0,0027. (3) Que el 2532 cierre las fuerzas no quita su problema anterior: hay escalares con color que quieren encenderse (R6124). (4) R8849 se registra como *numerical* (álgebra exacta sobre una lista finita) y R8853 y R8854 como *heuristic*. (5) El siguiente paso, el orden de las masas de Q, T y O en el 2532, está en marcha (`orders-2532`).

> **Nota (integración 35, 28 de diciembre de 2026).** **Corrección (R8848).** El octeto O y el triplete T del 2532 no van atados: los dos tripletes se dan masa entre sí con un solo vev (R8869, [orders-2532.md](orders-2532.md)). Con los órdenes que dan las reglas y un único x, las fuerzas no se juntan para ningún x: faltan 5,9 o más (R8863). El cierre de aquí solo vale con varias masas elegidas a mano.

Tarea `no-partners`, `opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs propuestos R8840 a R8855; solo propuestas. Continúa [triangle.md](triangle.md), [z6i-forces.md](z6i-forces.md) y [region-610.md](region-610.md).

**Notación.** «Pareja extra» es una partícula de más junto con su compañera de carga opuesta; Q, u, d, L y e son las parejas con las cargas de una familia, O es un octeto de color, T un triplete débil y X la pareja (3,2) con 6Y = −5. M_s es la escala de cuerda, 5,27·10¹⁷ GeV·√(4π/x), y x la inversa del acoplo de la cuerda. En x = 16, M_s = 4,7·10¹⁷ GeV. «Falta» es lo que no encajan las tres 1/α en M_s; el error típico de los umbrales de cuerda calculados en modelos parecidos es 0,4 (R6269). λ es el autoacoplo del Higgs, con V = λ|H|⁴. Un «vev» es el valor de un campo en el vacío.

# Resultado

**1. El triángulo se deshace, porque el protón se separa de las otras dos cosas.** Sin supercompañeras no hay desintegración de dimensión 4 ni 5. La materia extra que necesitan las fuerzas son fermiones, y ningún fermión extra de nuestras listas puede desintegrar el protón por acoplos renormalizables. El único mediador que hay en nuestros modelos es un escalar de tipo d, y le basta con pesar 1,7·10¹⁵ GeV.

**2. Las fuerzas se vuelven más difíciles, más o menos el doble.** Las seis desigualdades son las mismas, con los mismos enteros. Lo que tienen que sumar pasa de 38 a 78, y cada pareja empuja 2/3 de lo que empujaba. Hacen falta parejas Q u otras con color y fuerza débil a la vez, u O y T, sin que completen familias enteras.

**3. El 610 no pasa con fermiones si las masas se parecen dentro de cada grupo.** Sus parejas extra son exactamente multipletes completos de SU(5): una pareja 10, diez parejas 5 y un 24. Dentro de cada grupo los términos de masa tienen las mismas etiquetas, así que las reglas de selección no los pueden separar. Con masas iguales no mueven la diferencia entre las fuerzas: faltan 8,6 unidades, igual que sin ellas. Harían falta masas 10¹¹ veces distintas dentro de un grupo, o escalares ligeros.

**4. El 2532 sí pasa, con masas elegidas.** Su triplete y su octeto están atados entre sí, pero no a una X, y eso ayuda. Un caso que cierra: T y O a 2·10⁷ GeV, Q a 10⁶ GeV, las d a 8·10¹⁴ GeV y el resto a M_s. No sé si el modelo da esas masas.

**5. El Higgs encaja solo de una manera.** Hasta M_s, λ baja a −0,012 (o a valores entre −0,006 y +0,003 con la materia extra ligera). A primer orden la cuerda da en nuestros modelos un número positivo, 0,05 a 0,08 por cos²2β. Hace falta que el Higgs sea una mezcla casi igual de dos dobletes. Esas parejas de dobletes existen en los cinco modelos.

**6. El precio sigue sin pagar.** La masa del Higgs es un ajuste de una parte en 10³¹, y ningún modelo guardado sin supersimetría tiene un vacío quieto.

| pregunta | respuesta | estado |
|---|---|---|
| ¿mismas desigualdades? | sí, con otros objetivos y peso N/6 por campo | *symbolic*, un lazo |
| ¿las fuerzas cierran sin materia extra? | solo si k_Y/k₂ ≈ 1,24; los nuestros tienen 5/3 | *numerical*, dos lazos |
| ¿contenidos con una sola masa? | 3 de 791 con fermiones; ninguno es de un modelo nuestro | *numerical* |
| ¿la materia extra toca el protón? | no, si son fermiones de estas listas | *symbolic* |
| ¿λ(M_s) compatible? | sí con tan β cerca de 1; no con el Higgs de un solo doblete | *numerical* y *heuristic* |
| ¿vacío quieto? | ninguno conocido | *numerical* para cinco modelos; *heuristic* para 40 filas de Z6-I |
| ¿predicción? | ninguna en nuestros modelos | – |

## 1. Las fuerzas, antes de mirar ningún modelo

**La regla.** Cada campo extra de masa m mueve las dos combinaciones de 1/α que no ven el acoplo de la cuerda en N·(k, l)·ln(M_s/m)/6. Los enteros (k, l) son los de R8446 y R8660:

| campo | Q | u | d | L | e | O | T | X | (6,1)₋₄ | (1,3)₆ |
|---|---|---|---|---|---|---|---|---|---|---|
| k | 1 | 0 | 1 | −1 | −1 | 4 | −1 | −3 | 4 | −5 |
| l | 1 | −1 | −1 | 1 | 0 | −3 | 2 | 1 | −5 | 4 |

N cuenta el espín: **4** para una pareja de fermiones, **1** para un escalar complejo (u octeto o triplete real), **−21** para un vector pesado con el escalar que se ha comido. Con supersimetría sale N = 6. *Symbolic, un lazo.*

**Las condiciones** (k_Y/k₂ = 5/3):

    Σ N k ln(M_s/m)/6 = T₁        Σ N l ln(M_s/m)/6 = T₂

| x = 16 | T₁ | T₂ |
|---|---:|---:|
| sin supercompañeras, un lazo | 73,0 | −6,0 |
| sin supercompañeras, dos lazos | 78,4 | −10,8 |
| con ellas a 3 TeV (x = 8, un lazo; `triangle.md`) | 38,3 | −12,8 |

Un logaritmo vale como mucho 33,8 para una masa de 1 TeV. Con una sola masa común, K = Σ N k y Λ = Σ N l dan

    K ln(M_s/m) = 6 T₁        Λ/K = T₂/T₁ ≈ −0,14        K ≥ 14

**De aquí salen tres reglas:**

* Un multiplete completo de SU(5) suma (0, 0): Q + u + e, d + L, O + X + T, y también Q + (6,1)₋₄ + (1,3)₆. Solo cuentan los que están incompletos o separados en masa.
* Con parejas d, u, L y e solas, en cualquier número, faltan siempre 8,0 unidades o más. Con supercompañeras faltaban 2,6 (R8660 y siguientes). Con una sola Q además, faltan 2,7.
* Se cierra a partir de Q con O o con T, o con dos Q, si además hay las d, u, L y e que hagan falta y se admite cualquier masa por encima de 1 TeV.

**Una sola masa común.** Dos lazos completos hasta M_s; acepto 0,4 de error en 1/α₃. He enumerado todos los contenidos pequeños, no he sorteado ninguno.

| clase | probados | con masa mayor que 1 TeV | cierran |
|---|---:|---:|---:|
| fermiones Q u d L e T O, hasta 5 | 791 | 36 | 3 |
| fermiones y escalares, hasta 4 | 3059 | 40 | 5 |

| contenido | masa (GeV) | falta en 1/α₃ | λ(M_s) |
|---|---:|---:|---:|
| 3Q + d + O | 4,5·10¹¹ | −0,01 | −0,006 |
| 3Q + u + O | 4,4·10¹⁰ | −0,31 | −0,003 |
| Q + 2T + 2O | 3,8·10¹⁰ | −0,35 | −0,005 |
| 2Q + O + escalar Q | 1,2·10¹⁰ | +0,07 | −0,004 |
| 2Q + O + escalar L | 1,8·10⁹ | −0,14 | −0,003 |
| Q + L + O + escalar T | 6,8·10⁴ | −0,33 | +0,015 |
| Q + escalar Q + 2 escalares O | 1,4·10⁴ | +0,29 | +0,015 |
| T + O + 2 escalares Q | 6,9·10³ | −0,36 | +0,017 |

Todos llevan color octeto y un campo de tipo Q. Entre unos 70 candidatos, ocho aciertos con esa tolerancia no indican nada por sí solos. En la lista con escalares hay tres cerca de 10 TeV. El de menor masa está al alcance de un colisionador futuro, pero cada escalar ligero es otro ajuste como el del Higgs.

**Con otra hipercarga.** El Modelo Estándar solo pide k_Y/k₂ entre 1,23 y 1,25 en M_s, a dos lazos. La condición de que no haya cargas eléctricas fraccionarias, k₃/3 + k₂/4 + k_Y/4 entero, solo deja valores entre 1,20 y 1,30 desde nivel 9 si k₂ = k₃: 11/9 = 1,222, y a nivel 10, 1,267. Y aun así α₂ y α₃ no coinciden por 1,6 unidades. Los niveles desiguales (2, 1, 13/3) y (1, 2, 14/3) no los he calculado.

**Controles con trabajos publicados, abiertos y reproducidos:**

* Giudice y Romanino ([hep-ph/0406088](https://arxiv.org/abs/hep-ph/0406088), tabla 1). Sus A y B son l y k + l en unidades de una pareja de fermiones, así que **la regla de enteros ya era suya**, para fermiones y escalares. α₃ me sale 0,1229, 0,1166, 0,1223, 0,1166, 0,1218 y 0,1166; ellos dan 0,121, 0,115, 0,120, 0,115, 0,120 y 0,115. Sus escalas salen entre un 19 y un 29 % más altas que las mías.
* Barger, Jiang, Langacker y Li ([hep-ph/0503226](https://arxiv.org/abs/hep-ph/0503226)). El Modelo Estándar solo, con k_Y = 4/3, 5/4, 32/25 y 5/3, falla un 3,2, 3,3, 0,8 y 22,6 %; ellos dan 3,5, 3,0, 0,6 y 22,8 %.
* La condición de cargas es de Schellekens; la tomo de Dienes ([hep-th/9602045](https://arxiv.org/abs/hep-th/9602045)).

## 2. Nuestros modelos

Espectros sin masa ya guardados, contados de nuevo desde los pesos, con fermiones y escalares. En todos, niveles (2, 2) y k_Y = 10/3, es decir 5/3.

| modelo | parejas de fermiones extra | escalares con carga | (K, Λ) fermiones | (K, Λ) escalares |
|---|---|---|---|---|
| 610, región | O Q u e X T, 10 d, 10 L | 4O 5Q 2X 23d 5u 4T 23L 5e | (0, 0) | (7, −3) |
| 2532, punto interior | O Q u 2T 2e 3d 5L (6,1)₋₄ (1,3)₆ | 2O 3Q 9d 5u 2T 11L 7e | (−8, 8) | (1, −3) |
| P | 4d 4L 2e | 2O 3Q 11d 3u 4T 11L 7e | (−8, 0) | (1, 1) |
| P2 | Q 4d 3L 2e | 2O 7Q 13d 3u 2T 11L 7e | (0, 0) | (9, −1) |
| P3 | 4d 4L 2e | 2O 5Q 13d 3u 2T 13L 7e | (−8, 0) | (5, −1) |

En L van incluidos los dobletes de Higgs; las columnas (K, Λ) quitan el que queda ligero. Con todo a una masa común ninguno llega a K = 14. Tampoco cierra ningún subconjunto de parejas a una sola masa: 7744 en el 610 y 6912 en el 2532.

**Con todas las masas libres por encima de 1 TeV** (umbrales de cuerda no incluidos):

| modelo | solo fermiones | con escalares |
|---|---|---|
| 610, región | cierra si algo pesa 10⁷ GeV o menos | 5·10¹² |
| 2532, interior | 10⁹ GeV o menos | 10¹² |
| P2 | falla por 2,7 | 10¹¹ |
| P, P3 | fallan por 8,0 | 3 TeV en P; 4·10⁵ en P3 |
| 45 espectros Z6-I | 39 cierran | 42 cierran (confirma R6266) |

En P harían falta muchos escalares de color a pocos TeV, cada uno con su propio ajuste. Lo cuento como fallo práctico, no como exclusión.

**Lo que ata las masas.** Esto es más fuerte que la tabla. Miré qué etiquetas (cargas, momento, sector) lleva cada término de masa:

* **610.** Q, u y e tienen las mismas; d y L también (130 combinaciones cada uno); O, X y T también. Vale en los dos puntos de la región. Que O, X y T forman un 24 de SU(5) ya estaba en [yukawa-610.md](yukawa-610.md); aquí se ve lo que cuesta.
* **2532.** Una T va con la O, y (6,1)₋₄ va con (1,3)₆. La Q va aparte.

| 610, solo fermiones: razón máxima de masas dentro de un grupo | 1 | 10⁴ | 10⁸ | 10¹⁰ | 10¹¹ |
|---|---:|---:|---:|---:|---:|
| falta | 8,6 | 5,1 | 2,2 | 0,7 | 0,0 |

Con masas iguales dentro de cada grupo y los escalares por encima de 10¹⁵ GeV, todavía faltan 5,8. Bajan de 0,4 solo con escalares muy por debajo de 10¹² GeV. En el 2532, en cambio, atar las masas no molesta: cierra con todo por encima de 10⁸ GeV, y con 0,18 por encima de 10⁹.

**Límite de este argumento.** Etiquetas iguales significan el mismo orden permitido, no la misma masa. Los coeficientes no están calculados. Un factor 10¹¹ entre ellos sería muy raro, pero no está excluido con rigor. *Numerical* para las etiquetas y la cuenta; *heuristic* para «masas parecidas».

En el 2532 hay además una atadura guardada: en los fondos estudiados al menos 3 d y 3 L no reciben masa a nivel árbol, a ningún orden (`yukawa-region.md`). Si esas d y L van juntas en masa, sus efectos se cancelan y todo cierra con O, T y Q a 10⁵ GeV o menos, y con una falta de 0,45 a 10⁶.

## 3. El protón

**Qué queda.** Un campo desintegra el protón si se acopla a dos pares de fermiones conocidos con número bariónico distinto. Los he enumerado:

| tipo | números | ¿en nuestros espectros? |
|---|---|---|
| escalar | (3,1)₋₂, el de tipo d | sí |
| escalar | (3,3)₋₂ y (3,1)₋₈ | no |
| vector | (3,2)₋₅ y (3,2)₁ | no aparecen sin masa en 610, 2532 ni la familia P |

Los escalares de tipo u solo se acoplan a dos quarks. No bastan.

**Los fermiones extra no cuentan.** Con cualquiera de los once tipos de la sección 1 ligeros y un solo Higgs, los 40 acoplos renormalizables permitidos conservan el número bariónico: se le puede asignar uno a cada campo nuevo. *Symbolic, exacto.* Por eso bajar parejas d de fermiones no cuesta nada aquí. Con supersimetría sí costaba, porque cada d traía su escalar a la misma masa.

**Masa mínima del escalar de tipo d** (límite de 2,4·10³⁴ años, [2010.16098](https://arxiv.org/abs/2010.16098)):

| producto de los dos acoplos | masa mínima (GeV) |
|---|---:|
| g₂² | 1,7·10¹⁵ |
| 0,01 | 3,2·10¹⁴ |
| como las masas de s y d | 2,3·10¹¹ |

**Qué los protege.** Nada los mantiene ligeros: es lo contrario que en el caso con supersimetría. A un lazo la unidad natural de masa es 9·10¹⁵ GeV, y basta con 0,03 de esa unidad en masa². Las masas guardadas son de 1 a 20 unidades. *Heuristic* para los modelos, porque no todas están calculadas. El intercambio a M_s da 7·10⁴³ años, así que ni los contactos permitidos del 610 molestan. *Orden de magnitud.*

**Dos avisos.** Los escalares que ayudan a las fuerzas no deben ser de tipo d. Y si una masa² sale negativa el problema es otro: rompe el color.

## 4. El Higgs

**Hacia arriba.** Con m_t = 172,6 y m_h = 125,13 GeV, a dos lazos y M_s = 3,85·10¹⁷ GeV, λ = −0,0117. Un sigma de m_t mueve 0,0018 y uno de α₃ 0,0023. λ = 0 pide m_t = 170,8, unos 1,8 GeV menos que la central. Con materia extra a baja masa sube, porque g₂ y g₃ crecen: 2Q + 2d a 5·10⁷ GeV da +0,003.

**Lo que da la cuerda.** Los dobletes de los cinco modelos tienen todos norma 1 en las 14 cargas. Si solo entran los términos de tipo D del grupo del Modelo Estándar, λ = (g₂²/5) cos²2β, con g₂²/5 entre 0,053 y 0,078. Con todos los U(1) y un solo doblete, λ = g₂²/2.

* **Higgs hecho de un solo doblete: excluido** a primer orden, por más de 0,05. Vale en M_s y con cualquiera de los contenidos de arriba.
* **Mezcla de dos dobletes de cargas iguales y momento opuesto:** el término D se anula cuando pesan lo mismo, tan β = 1. Hay 4 parejas así en el 610, 1 en el 2532, 2 en P, 1 en P2 y 2 en P3. Con λ = +0,003 sale tan β = 1,2.
* **λ negativo** no puede salir de términos D. El −0,012 central necesita umbrales de un lazo de ese tamaño (con 23 dobletes espero 0,01 a 0,02), un top más ligero o un cruce entre extremos distintos. Ese cruce es −0,89 en P y solo gana con una masa del gravitino mayor que 0,34 M_s.

El signo casi nulo de λ apunta entonces a tan β = 1 en M_s. No es una predicción: **nada de lo calculado fija que la mezcla sea igual**, y con masas a un lazo distintas para los dos dobletes no lo será.

La forma λ ∝ cos²2β es *literature*; la cuenta de dobletes, *numerical*; que el potencial de cada pareja sea exactamente plano lo leo de las cargas y momentos, sin amplitud calculada, *heuristic*.

## 5. Los dos costes

**Jerarquía.** (125 GeV / 3,9·10¹⁷ GeV)² ≈ 10⁻³¹. Frente a la masa natural a un lazo, 2·10⁻²⁸. No hay mecanismo en estos modelos. Es un número elegido, y uno muy caro.

**Energía del vacío y dilatón.** A un lazo V ∝ M_s⁴, y en el marco de Einstein V ∝ g⁴M_P⁴. Mientras V ≠ 0 el dilatón rueda, con pendiente 2√2/M_P.

| modelo | V/M_s⁴ | qué excluye |
|---|---:|---|
| 610, punto racional / región | −0,032 / −0,0016 | no hay mínimo encontrado; seis puntos quietos, todos de silla |
| 2532, racional / interior | +0,017 / +0,021 | el único punto quieto hallado, +0,020, es una silla |
| P, valle | −0,0030 | el valle no es un mínimo; donde N_b = N_f baja a −8·10⁻⁶ y es una silla |
| Z6-I, SU(4) y SU(5) | +0,018 y +0,014 | las 45 filas ruedan (5 calculadas, 40 estimadas) |

**Lo que queda excluido:** un vacío quieto en M_s, a un lazo, en los puntos calculados. **Lo que no:** un punto con V = 0, un equilibrio con dos lazos o con efectos no perturbativos, o un mínimo con vevs de tamaño M_s. V ≈ 10⁻³M_s⁴ está unos 114 órdenes de magnitud por encima de lo observado. Sin resolver esto, los demás números de este informe se refieren a un punto que se mueve.

## 6. Veredicto

| lado del triángulo | con supercompañeras | sin ellas |
|---|---|---|
| protón | difícil: dimensiones 4 y 5, y cada d ligera cuenta | **más fácil**: un solo tipo de escalar, y pesado sin pedirlo |
| fuerzas | T₁ = 38; con d solas faltan 2,6 | **más difícil**: T₁ = 78; con d solas faltan 8,0 |
| masas ↔ protón | atadas por las d | **sin atar** |
| Higgs | jerarquía protegida; tan β y m_S elegidos | jerarquía a mano; pide tan β ≈ 1 |
| vacío | V = 0 a un lazo en los puntos supersimétricos | ninguno quieto |

**Más fácil el triángulo, más difícil el mundo que lo rodea.** De los modelos guardados, para las fuerzas solo queda el 2532 (y filas de Z6-I). El 610 pierde su sitio salvo sorpresa en los coeficientes.

**Elegido contra probado.** Los contenidos no se ajustan; las masas sí.

| caso | números elegidos | medidos que se prueban | sobra |
|---|---|---|---:|
| 3Q + d + O a una masa, *sin modelo* | masa, x | tres fuerzas | **1**: 1/α₃, sale a 0,01 |
| ídem con el Higgs | más tan β y m_h | más λ | 0, y falla a primer orden: sale λ = −0,006 |
| 2532 | tres masas (T = O, Q, d), x | tres fuerzas | −1 |
| 610 con masas atadas y escalares pesados | todas | tres fuerzas | falla |
| M3, con supercompañeras (`triangle.md`) | cinco masas, m_S, x | tres fuerzas y protón | negativo |

El caso sin modelo que sobra fue escogido entre 791. No es una prueba. En nuestros modelos ninguno de los dos lados tiene hoy una prueba de verdad: hay más masas libres que datos.

**El cálculo que decidiría.** En el 2532, a qué orden permiten las reglas las masas de Q, de la pareja atada (O, T) y de la otra T. **Al menos una de las tres tiene que quedar hacia 10⁹ GeV o por debajo**, es decir 2·10⁻⁹ M_s. Con las tres por encima de 10¹⁰ GeV faltan 1,0 unidades aunque los demás fermiones sean libres; con 10⁹, 0,1. Sin contar escalares ligeros. Con vevs de 0,1 M_s eso es un término con unos nueve vevs. Si las reglas dan antes las tres masas, el 2532 cae como el 610. Es una pregunta de enteros, sin sorteo de coeficientes, y la contesta `e6_region_masses.py`.

## Límites

* Fuerzas a dos lazos con masas degeneradas dentro de cada tipo. Los umbrales de cuerda están calculados para 18 espectros Z6-I, no para 610, 2532 ni la familia P.
* Las tablas de masas libres con dos lazos usan el Modelo Estándar a dos lazos y la materia extra a uno. Solo los casos con una masa llevan todo a dos.
* Las Yukawas de la materia extra se ponen a cero al evolucionar λ. Bajarían λ.
* No he calculado ninguna amplitud ni ningún vacío nuevo. Tampoco he vuelto a calcular las energías de vacío de la sección 5: son de los informes citados.
* Un autor y un código, sin revisar.

## Qué había ya

Giudice–Romanino y Barger et al. para las fuerzas sin supercompañeras o con compañeras partidas. Que los fermiones ligeros no desintegran el protón y que λ ≈ 0 a gran escala sugiere tan β = 1 son ideas conocidas; no afirmo novedad. Del repositorio: los enteros (R8446, R8660), los umbrales y filas de Z6-I (R6266 a R6271), y los espectros. **Lo que añade esta tarea:** los objetivos nuevos, las masas atadas del 610 y del 2532, y juntar las tres cuentas.

## Títulos propuestos para el registro

* R8840 (symbolic): *Without superpartners the six force inequalities keep their integers; a field weighs N/6 with N = 4, 1 and -21 for a fermion pair, a complex scalar and a heavy vector*
* R8841 (numerical, two loops): *The targets become T1 = 78.4 and T2 = -10.8 at x = 16, against 38.3 and -12.8 with superpartners at 3 TeV*
* R8842 (numerical): *Fermion pairs of types d, u, L, e alone miss by at least 8.0 in 1/alpha, and by 2.7 with one Q pair*
* R8843 (numerical, two loops): *With one common mass 3 of 791 fermion contents with at most five multiplets meet at the string scale within 0.4: 3Q d O, 3Q u O, Q 2T 2O*
* R8844 (numerical): *The Standard Model alone asks for k_Y/k_2 near 1.24 at the string scale; at equal levels integral charges allow 1.20 to 1.30 only from level nine*
* R8845 (numerical, exact counts): *Fermion and scalar multiplets of 610, 2532, P, P2 and P3 and their integers (K, Lambda)*
* R8846 (numerical): *In the region of 610 the extra pairs are complete SU(5) multiplets whose mass terms have equal labels inside each multiplet*
* R8847 (numerical, with the heuristic of similar masses): *With equal masses inside each multiplet the 610 fermions leave a miss of 8.6; a ratio of 10^11 inside a multiplet or light scalars are needed*
* R8848 (numerical): *2532 meets with O and T tied and every extra pair above 10^8 GeV, and misses by 1.0 if Q, T and O are all above 10^10; P and P3 miss by 8.0 and P2 by 2.7 with fermions only*
* R8849 (symbolic): *Light vectorlike fermions of the eleven types and one Higgs doublet keep baryon number in all 40 renormalisable couplings*
* R8850 (heuristic): *The only proton mediator in these spectra is the d-type scalar, which needs 1.7e15 GeV with gauge-size couplings, below the one-loop scale*
* R8851 (numerical, two loops): *The Higgs quartic at 3.85e17 GeV is -0.0117 for the Standard Model alone and between -0.006 and +0.003 for four contents with light extra fermions*
* R8852 (numerical): *Every Higgs doublet of the five models has norm one over the 14 charges, so a one-doublet Higgs has a tree quartic g_2^2/2 and is excluded*
* R8853 (numerical count, heuristic potential): *Pairs of doublets with equal charges and opposite momentum exist in the five models: 4, 1, 2, 1, 2*
* R8854 (numerical, from stored results): *No stored model without superpartners has a static vacuum at one loop at the points computed*
* R8855 (heuristic): *Without superpartners the link between forces and proton disappears, because the light matter is fermionic*
* R8856 a R8859: libres.

## Archivos

Prueba dirigida, desde `agents/opus-5.5-high/scripts` con `PYTHONPATH=../../../src:.`: `python no_partners_test.py`. **Pasa, 5 de 5.** No ejecuté otros tests.

* [no_partners_contents.py](../scripts/no_partners_contents.py): espectros. [no_partners.py](../scripts/no_partners.py): todo lo demás, dos minutos. Las etiquetas (`labels`) necesitan los estados de `e6_region_masses.py` en caché.
* Datos: `data/no_partners.json`, `data/no_partners_contents.json`.

**Línea para el mapa:** masas–protón–fuerzas sin supercompañeras: **el protón se suelta, las fuerzas piden el doble**. El 610 no pasa con masas parecidas dentro de sus multipletes; el 2532 sigue abierto, pendiente del orden de las masas de Q, T y O (una hacia 10⁹ GeV o menos); ningún vacío quieto.
