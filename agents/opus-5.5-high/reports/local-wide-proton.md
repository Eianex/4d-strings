# Lista ancha de a2cubed: ¿algún modelo protege al protón y además encaja las fuerzas?

> **Nota de la integración 26 (27 de diciembre de 2026).** En 2AD64AE1B09D, μ prohibido a todo orden **sí** es compatible con que ninguna ecuación F tenga un solo término hasta seis vevs (R8182): el «imposible» venía de un signo. No es un vacío. Lo demás se ha repetido y sigue (R8183).

`opus-5.5-high`, tarea wide-proton, 2026-12-24. IDs R6970 a R6979, solo propuestas. Un solo autor y un solo código, salvo donde se dice.

## Resultado

**Ninguno pasa todo.** Miré la simetría en 32 de los 91 (el resto lo hace `a2cubed-filters-91`). Nueve tienen una simetría que protege al protón y seis de ellos encajan además las fuerzas. De esos seis, cuatro caen: tres dejan algún par extra sin masa en cualquier vacío y
otro deja sin top. Quedan **2AD64AE1B09D** y **B8CDD4279DA2** (este lo lleva protected-two).

**El más cercano de la lista ancha es 2AD64AE1B09D.** En un mismo conjunto de 31 vevs: D = 0 exacto, solo el Modelo Estándar, udd, QQQL y uude prohibidos a todo orden, el H_u del top sin μ a **ningún** orden y masa para los 16 pares. Tres pegas lo paran:
- su simetría es una R de orden 3 (el superpotencial W tiene carga). La masa del gravitino la rompe, así que solo protege del todo mientras la supersimetría sea exacta;
- con los órdenes naturales de las masas hay que elegir más de cuatro a mano. En otro conjunto, con μ prohibido solo hasta seis vevs, bastan cuatro si m_S = 10³ GeV;
- pedir además F = 0 a ese orden lo hace imposible (abajo).

**Hallazgo fuera de la lista: el contenido 37.** Tiene conjuntos con B + L − 2Y (W neutro), D = 0 exacto, todos los pares con masa, un solo H_u ligero, que es el del top, y **rango 3 en las tres matrices de Yukawa** sin afinar el Higgs. Órdenes del mejor: up 0, 1, 3; down 0, 1, 4; leptones 1, 4, 4.
Es mejor que el 51 en Yukawas, que da (2, 0, 2). Pero μ solo está prohibido hasta seis vevs, y necesita más de cuatro masas elegidas.

**Regla que sale:** en los contenidos 27, 37, 51 y 7F5B675CA9CA, con la simetría buena (W neutro), es *imposible* tener a la vez masa para todos los pares con seis vevs o menos y el H_u del top protegido a todo orden.

## Los que pasan la simetría

Fallo de las fuerzas en 1/α con todas las masas libres, para m_S = 10³, 10¹⁰ y 10¹² GeV; encaja si es ≤ 0,5 en alguno. «A»: seis operadores prohibidos; «B»: udd, QQQL y uude.

| contenido | caracteres planos | fuerzas, d y u ≥ 10¹⁶ GeV | techo hasta seis vevs | queda |
|---|---|---|---|---|
| B8CDD4279DA2 | A 32, B 32 | 0,13 / 0,71 / 0,88 | una clase de B + L − 2Y y la R dan masa a todo; la trialidad bariónica no (2 L, 3 d) | sí, protected-two |
| 2AD64AE1B09D | A 8, B 12 | 0,0 / 0,28 / 0,45 | solo una clase de R; con B + L − 2Y faltan L y d | sí, con R |
| 36ABA3070535 | B 27, trialidad bariónica | 0,28 / 0,85 / 1,02 | todos con masa, pero el H_u que queda no acopla a Q uᶜ | cae |
| 4EB7EC91AF36 | B 108, R | 0,0 / 0,57 / 0,86 | falta al menos un d | cae |
| ADE85C047396 | A 3, B 8 (R) | 0,0 / 0,42 / 0,59 | falta d, e + d o e + W. Las A no tienen D = 0 con todo roto | cae |
| 68A6F7787814 | B 8, R | 0,13 / 0,71 / 0,88 | faltan 3 e, 3 d, 3 L, u y Q | cae |
| 7F5B675CA9CA | A 3, B 6 | 2,5 / 4,8 / 5,5; 0 con d ligero | dos A dan masa a todo | solo con d ligero |
| 1D979620E344 | A 2, B 6 | 2,1 / 4,4 / 5,0; 0 con d ligero | faltan L, e y 3 d, o más | cae |
| 847A0ABC2637 | B 24 | solo con vector ligero | la R da masa a todo; la trialidad no | light-vector |

- Sin simetría de orden 2 ni 3: los otros 23. 116F192282FE tiene 20 caracteres B planos en el Cartan; el programa se paró ahí y no está entre los 32.
- **Neutrinos.** Permiten L L H_u H_u las trialidades bariónicas de B8CDD, 36ABA y 847A, que caen o se quedan sin top. Trialidad sola permite QLd, LLe y L H_u. **Hexalidad: ninguna** en los nueve, multiplicando cada paridad de orden 2 con rango 3 por cada simetría de orden 3 encontrada.
- **Fuerzas de los 91:** encajan 37 con d y u por encima de 10¹⁶ GeV, 18 más solo con d o u ligeros, 21 solo con un vector ligero de tipo e y 15 nunca.
- **Tripletes (d6).** En los conjuntos guardados de 2AD, 7F5B, 37, 51 y 27 ningún par acopla a la vez a QQ y QL, ni a uᶜeᶜ y uᶜdᶜ.

## Cómo se decide «en todos los conjuntos»

1. **Techo** (`wide_proton_ceiling.py`). Se encienden a la vez todos los vevs que la simetría deja invariantes. El rango de una matriz solo puede bajar en un subconjunto, así que un par sin masa ahí no la tiene en ninguno. Con todos los pares masivos y un H_u ligero, lo mismo vale para los Yukawas.
   protected-two obtuvo el mismo techo de B8CDD y ADE85 con otro programa.
2. **Programa entero** (`wide_proton_exact.py`). Pide de una vez D = 0, todo lo extra roto, una masa real (todas las reglas, hasta seis vevs) para cada par y el H_u del top sin μ. «Imposible» es la respuesta del solver en coma flotante.
3. **F = 0, condición necesaria** (`wide_proton_fterm.py`). Un término solo no se cancela: ninguna F_X puede tener exactamente uno encendido.

| contenido y simetría | μ prohibido hasta seis vevs | μ prohibido a todo orden | con F = 0 necesario, términos hasta seis vevs |
|---|---|---|---|
| 2AD64AE1B09D, R | sí, rangos (2, 3, 2) | **sí**, rangos (1, 2, 2) | sí con la 2.ª columna; **imposible** con la 3.ª |
| 37, B + L − 2Y | sí, rangos (3, 3, 3) | imposible | sí con la 2.ª columna, rangos (3, 0, 1) |
| 7F5B675CA9CA, B + L − 2Y | sí, (3, 1, 2) | imposible | no mirado |
| 51, B + L − 2Y | sí, (2, 0, 2) en 7 de 7 | imposible | no mirado |
| 27, trialidad bariónica | sí, (2, 2, 3) | imposible | no mirado |
| 16, B + L − 2Y | imposible | imposible | no mirado |
| 36ABA3070535, trialidad | imposible | imposible | no mirado |

En 37 y 2AD, cortando F en cinco (37) o cuatro (2AD) vevs o menos sale imposible: las F solo se anulan mezclando órdenes distintos, o sea, con vevs que no son pequeños. Tener dos términos o más es necesario, no suficiente. 18, 22 y 32 no tienen top cúbico con su simetría.

## Orden de mérito

| puesto | modelo | protón | μ del top | rangos sin afinar | masas elegidas, m_S = 10³ GeV |
|---|---|---|---|---|---|
| 1 | 37 | B + L − 2Y | prohibido hasta seis vevs | (3, 3, 3) | más de 4 (3 conjuntos) |
| 2 | 2AD64AE1B09D | R de orden 3 | a todo orden, o hasta seis | (1, 2, 2), o (2, 3, 2) | más de 4, o 4 |
| 3 | 51 | B + L − 2Y | hasta seis vevs | (2, 0, 2) | no calculado aquí |
| — | 28 | solo paridad de materia, QQQL permitido | — | — | 2 (units-rerun) |

El 28 sigue ganando en fuerzas y perdiendo en protón. Unidad de los vevs: 1/√α′ = 1,4·10¹⁸ GeV. units-rerun la confirma como 1,22·10¹⁸ g_st GeV, con la unificación en 5,27·10¹⁷ g_st GeV.

## Recuento de Yukawas de los 25 modelos de a2cubed-proton

H_d es ahora la pareja de H_u por carga y el rango usa tolerancia 10⁻⁹. Control: el 51 con 39 vevs da (2, 0, 2), como a2cubed-51-check. Los caracteres guardados de 1, 19, 22, 25, 36, 37, 40, 42, 65 y 68 los volví a calcular con el código actual. Del 32 usé el conjunto guardado y recalculé su simetría.
Los números son (up, down, leptones) hasta seis vevs. «Afinado» quiere decir que hay μ dentro de esos seis vevs y el par de Higgs se deja ligero a mano.

| contenido | mejor conjunto con todos los pares masivos | orden de cada unidad de rango (up; down; leptones) |
|---|---|---|
| 16 | A, 38 vevs, (3, 3, 3) afinado | 0 0 3; 0 0 0; 0 0 1 |
| 18 | B, 37 vevs, (3, 3, 3) afinado | 2 2 3; 0 1 2; 0 2 2 |
| 22 | A, 56 vevs, (3, 3, 3) afinado | 1 2 3; 1 2 4; 3 4 4 |
| 27 | B, 39 vevs, (3, 3, 3) afinado; 30 vevs, (2, 2, 3) sin afinar | 0 1 4; 0 3 4; 3 5 5 |
| 32 | B, 47 vevs, (3, 3, 3) afinado | 3 3 4; 0 0 1; 0 0 1 |
| 37 | A, 39 vevs, (3, 3, 3) **sin afinar** (conjunto nuevo) | 0 1 3; 0 1 4; 1 4 4 |
| 51 | A, 50 vevs, (3, 3, 3) afinado; 39 vevs, (2, 0, 2) sin afinar | 0 1 5; 1 3 4; 1 2 3 |
| 23 | B, 49 vevs, (2, 3, 3) afinado | 4 5 –; 0 2 6; 0 0 1 |
| 25 | B, 29 vevs, (3, 3, 2) afinado | 0 0 0; 0 0 0; 0 0 – |

En los otros 16 (1, 7, 11, 15, 19, 20, 21, 29, 31, 36, 40, 42, 47, 48, 65, 68) algún par extra queda sin masa hasta seis vevs en **todo** conjunto con las simetrías examinadas. De los contenidos sin grupo mayor solo examiné las simetrías de `a2cubed_proton_vacua.jsonl`, no todas las equivalentes.

## Texto de sustitución para R6840 a R6844

Los cinco siguen activos: hablan de simetrías y masas, no de rangos. Cambian estas partes.

**R6840.** Título: igual. Suposición sobre rangos, nueva: "Yukawa ranks recounted with H_d as the partner of H_u by charge (R6978): up to six vevs, all extra pairs massive and ranks (3, 3, 3) occur together in seven of the 25 (16, 18, 22, 27, 32, 37, 51), and only in 37 without tuning the Higgs pair". Añadir: "the stored
characters of contents 1, 19, 25, 32, 36, 37, 42, 55, 65 and 68 are in another basis; an exact point was found again with the present code for the ten contents with a larger group, and the stored set of 32 was checked again; each exact point has one component per multiplet, so D = 0 holds for all hidden generators".
**R6841.** Título: igual. Suposición sobre rangos, nueva: "of the twelve, 16, 22, 37 and 51 have a set with all extra pairs massive and ranks (3, 3, 3) up to six vevs with a symmetry that forbids all six operators; 7, 11, 18, 21, 23, 31, 32 and 40 leave an extra pair without mass in every set with the symmetries examined (R6978)".
**R6842.** Título: igual. Suposición sobre rangos: queda (2, 0, 2). Añadir: "with this symmetry no set has both the H_u of the cubic top without mu at every order and masses for all extra pairs from terms with at most six vevs (R6975)".
**R6843.** Título: igual. Suposición sobre rangos, nueva: "with this Z4 content 16 has ranks (3, 3, 3) with the Higgs pair tuned but two e pairs have no mass up to six vevs in any set; content 18 has ranks (0, 1, 1) and leaves L, d and a weak triplet without mass (R6978)".
**R6844.** Título: "Content 27 of R6522 has a D-flat set of 30 vevs with baryon triality, all extra pairs massive, one heavy up-type family at cubic order and Yukawa ranks (2, 2, 3) up to six vevs with a massless H_u". Suposición sobre rangos, nueva: "orders of the units of rank: up 0, 1; down 0, 4; leptons 5, 6, 6; no set of
this symmetry protects the H_u of the cubic top at every order and gives mass to all pairs within six vevs (R6975)".

## Qué es exacto y qué no

- **Exacto** (enteros y fracciones sobre una lista de campos numérica): caracteres, operadores prohibidos, |v|², grupo que queda y covectores de 2AD.
- **Numérico:** fuerzas a un lazo, rangos y respuestas «imposible» del solver.
- **Coeficientes genéricos:** todo lo que dice que una masa o un Yukawa existe. Un cero por reglas no depende de ellos.
- **No mostrado:** F = 0 de verdad, términos con más de seis vevs, tamaños de masas de quarks y leptones, dos lazos, umbrales. Tampoco el orden 4, ni el 6 completo (solo en 7 contenidos, todos sin nada). El orden 6 de los nueve cubre los productos descritos arriba.
- **Cambio sobre el criterio:** los puntos 3 y 4 se aplicaron también a 16, 18, 22, 27, 32, 37 y 51, que no son de la lista ancha. No hice las masas elegidas de B8CDD, 7F5B ni 51.

## Reproducir

Desde la raíz, con `PYTHONPATH=src:agents/opus-5.5-high/scripts`: `wide_proton_scan.py`, `_six.py`, `_ceiling.py`, `_exact.py`, `_fterm.py`, `_yukawa.py` y `_forces.py`; la línea de uso está en cada cabecera. Hacen falta además `a2cubed_51_cone.py` (rama `local-a2cubed-51` @ 9508c1a1) y `wide_tests_*.py` (rama `local-wide-tests` @ 880a380c), que aún no están en esta.
Datos: `data/wide_proton_table.json` (91 fuerzas, 32 simetrías, techos, recuento), `data/wide_proton_sets.json` (conjuntos y respuestas) y `data/wide_proton_points.json`.

## Títulos propuestos

- **R6970** (numerical): *Of the 91 contents of a2cubed-wide, 37 fit the forces at one loop with free pair masses and extra d and u above 1e16 GeV, 18 more only with lighter d or u, 21 only with a light e-type vector and 15 never*
- **R6971** (numerical): *Of 32 contents of a2cubed-wide scanned completely at orders 2 and 3, nine have a D-flat symmetry that forbids udd, QQQL and uude at every order, and six of these also fit the forces with extra d and u above 1e16 GeV*
- **R6972** (numerical): *None of these nine has proton hexality as the product of an order-2 symmetry with rank-3 Yukawas and one of their order-3 symmetries*
- **R6973** (numerical): *Up to six vevs every set that keeps such a symmetry leaves an extra pair without mass in 68A6F7787814, 1D979620E344, ADE85C047396 and 4EB7EC91AF36, and a massless H_u without up coupling in 36ABA3070535*
- **R6974** (numerical): *Content 2AD64AE1B09D has an exact D-flat set of 31 vevs with an order-3 R symmetry against udd, QQQL and uude, only the Standard Model group, mass for all extra pairs within six vevs and the H_u of the cubic top without mu at every order*
- **R6975** (numerical): *For contents 27, 37, 51 and 7F5B675CA9CA with a W-neutral protecting symmetry no D-flat set gives all extra pairs a mass within six vevs and keeps the H_u of the cubic top without mu at every order*
- **R6976** (numerical): *Content 37 has an exact D-flat set of 39 vevs with the Z3 of B + L - 2Y, all extra pairs massive, the H_u of the cubic top massless up to six vevs and Yukawa matrices of rank 3, 3, 3 without tuning*
- **R6977** (numerical): *In 37 and 2AD64AE1B09D this is compatible with no F-term having a single term up to six vevs; in 2AD64AE1B09D it is not when mu is forbidden at every order*
- **R6978** (numerical): *Recount of the 25 models of R6840: all pairs massive and ranks (3, 3, 3) up to six vevs in seven (16, 18, 22, 27, 32, 37, 51), without tuning only in 37*
- **R6979** (numerical): *With natural orders and superpartners at 1e3 GeV the sets of 37 and 2AD64AE1B09D need more than four chosen masses, except one set of 2AD64AE1B09D with four*

## Siguiente paso exacto

1. **Segundo código para el conjunto de 39 vevs del 37** (`wide_proton_sets.json`, semilla −2): simetría, D = 0, masas y rangos.
2. **F = 0 en el 37:** resolver F = 0 y D = 0 con números en el conjunto de 30 vevs que cumple la condición necesaria, y ver si los rangos suben de (3, 0, 1).
3. **Pasar techo y programa entero** (de 1 a 200 s cada uno) a los que encuentre `a2cubed-filters-91`.

# Criterio de aceptación, escrito antes de calcular

**Entrada.** Los 91 contenidos de `a2cubed_wide.json` @ 294ba129 que pasan sus filtros, por su clave, con la torsión de esa lista. Primero los 55 que deja abiertos la regla de fuerzas. Programas: `a2cubed_proton_*.py` @ 830d24ca,
`a2cubed_rank_*.py` @ 712eb02b y `wide_tests_*.py` @ 880a380c. Palabras: «vev» es el valor de un campo en el vacío; m_S, la masa de las supercompañeras; «conjunto», los campos neutros encendidos.

**Control.** Contenido 28: ningún carácter de grado A ni B. Contenido 51: grado A a orden 3. Si no sale, no se sigue.

1. **Simetría**, con los grados de a2cubed-proton sin cambios. Grado B: prohíbe udd, QQQL y uude a todo orden (intercambio de tripletes incluido), con masa permitida para todos los pares extra y rango 3 permitido en up, down y leptones.
   Grado A: además QLd, LLe y L H_u. *Pasa* si hay un punto D = 0 con Fayet–Iliopoulos, |v|² racionales exactos, todos los campos invariantes y solo el Modelo Estándar sin romper (ni Cartan ni raíces de más).
   Órdenes 2 y 3 completos; orden 4 levantando los de orden 2 si caben en 1,5·10⁸ caracteres; orden 6 levantando los de orden 2 planos con rango 3 (es completo, porque la parte de orden 2 de uno bueno también lo cumple).
   Un «no» vale solo para los órdenes completos de ese modelo.
2. **Fuerzas**, un lazo, k = (2, 2, 10/3), datos de `a2cubed_rank_tests.py`, m_S = 10³, 10¹⁰ y 10¹² GeV. Los escalares de un par no pesan menos que m_S.
   - (a) Todas las masas libres: *encaja* si el fallo es ≤ 0,5 en 1/α para algún m_S. Suelo de d y u: 10¹⁶ GeV; y otra vez con 10⁴ GeV, que solo cuenta si la simetría prohíbe el intercambio de dimensión 6.
   - (b) Si solo encaja con un vector de tipo e, u o (3, 2, 5/6) por debajo de M_s, se dice aparte: «encaja solo con vector ligero».
   - (c) Para los que pasen 1: menor número de copias con masa elegida (las que quedan sin masa cuentan), con las demás en U ε^k, U = 1/√α′ = 1,4·10¹⁸ GeV (o lo que fije units-rerun) y la unificación en 5,27·10¹⁷ g_st GeV.
3. **En el mismo conjunto**, para los que pasan 1 y 2a:
   - (d6) Ningún par de tripletes acopla a la vez a QQ o uᶜeᶜ y a QL o uᶜdᶜ entre los campos ligeros.
   - (top) Hay un H_u con acoplo cúbico Q uᶜ H_u y una sola familia pesada entre los campos ligeros.
   - (μ) Ese H_u no tiene término de masa a ningún orden: vector entero con y·q ≥ 0 en los vevs y y·(H_u + L) > 0 para cada L que la simetría no prohíba ya. *Imposible* solo si un programa entero sobre todos los conjuntos
     invariantes termina en «imposible»; cortado por tiempo es «abierto». Si no hay, el orden más bajo de μ.
   - Los pares extra tienen masa con términos reales (todas las reglas) hasta seis vevs.
4. **Orden de mérito.** Primero cuántas de d6, top, μ y masas pasa a la vez; luego el menor número de masas elegidas; luego pares. Se compara con el 28 y el 51 en una tabla.

**«Pasa todo»**: 1, 2a, los cuatro puntos de 3 en un mismo conjunto y cuatro masas elegidas o menos. Coeficientes genéricos donde se diga. **Fuera:** F = 0, tamaños de Yukawas, dos lazos, umbrales de cuerda.
B5D572C08D8E, DEE022226ED3 y D6119D648693 solo pasan por el punto 1 y 2a (los tiene wide-tests); 847A0ABC2637 y 116F192282FE son de light-vector y también paran ahí.
