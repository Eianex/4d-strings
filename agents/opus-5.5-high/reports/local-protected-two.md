# B8CDD4279DA2 con el protón protegido: todo cabe junto salvo F = 0

`opus-5.5-high`, tarea protected-two, 2026-12-24. IDs R6990 a R6999, solo propuestas. El criterio, escrito antes de calcular, está al final sin cambios.

«Vev» es el valor de un campo en el vacío; «conjunto», los campos neutros encendidos; m_S, la masa de las supercompañeras; μ, el término de masa de los dos Higgs. «Orden k» es un término con k vevs.
F = 0 y D = 0 son las dos condiciones para que el vacío no tenga energía.

# Resultado

**No pasa el criterio.** Solo una clase de simetría de B8CDD4279DA2 llega lejos, y en ella F = 0 choca con las masas y los Yukawas juntos hasta el orden que alcanzo.

1. **Sin pedir F = 0, sí hay conjuntos con todo lo demás**: B + L − 2Y exacta, todos los pares extra con masa, matrices up, down y leptones de rango 3, D = 0 con todos los generadores ocultos, y μ ausente hasta orden 10. Ninguno cumple F = 0.
2. **Con F = 0 (condición necesaria, W hasta grado 8) es imposible**, con masas hasta orden 7 (8 para los pares Q), Yukawas hasta orden 7 y cada Higgs ligero apoyado en una sola componente. Hasta orden 6 es imposible también con mezclas cualesquiera.
3. **El segundo par Q no tiene masa a orden 7.** Con F = 0 aparece a orden 8. Con él, las fuerzas encajan eligiendo un solo par d, con m_S de 10³ a 10⁹ GeV (fallo ≤ 0,42). A ese conjunto le faltan los Yukawas: down y leptones se quedan en rango 2 hasta orden 8.
4. **μ prohibido a todo orden no es compatible** con masas y rango 3, hasta los órdenes de la sección 4. Solo se puede retrasar.
5. **Neutrinos:** en los cuatro conjuntos hay un acoplo L H_u N con un solo vev. Hacen falta unos 14.

**ADE85C047396, retirado.** Sus 8 puntos exactos son simetrías R de orden 3 que tratan aparte a una familia de leptones. a2cubed-filters no encuentra ninguna para tres familias iguales: las dos cosas concuerdan.

# 1. Los cuatro conjuntos

Datos en `data/protected_two_sets.json`: sector, 6 r_B, P_R, 22 cargas, vev complejo y |v|² de cada campo, y el carácter que queda. Las masas son **las que permite el conjunto**, no finales.

| | mu8 | mu10 | mu11 | F_masses |
|---|---|---|---|---|
| Campos encendidos | 27 | 28 | 27 | 34 |
| H_u ; H_d pedidos | 29 ; 97 | 29 ; 97 | 29 ; 101 | 29 ; libre |
| Primer orden posible de μ | 8 | ≥ 10 | ≥ 11 | 7 |
| Masas d | 2, 2, 3, 4, 6 | 2, 2, 3, 4, 6 | 2, 2, 3, 4, 6 | 2, 2, 2, 5, 6 |
| Masas L | 1, 1, 3, 3, 4, 5 | 1, 1, 3, 3, 4, 5 | 1, 1, 2, 3, 3, 5 | 1, 1, 2, 3, 3, 4 |
| Masas e ; u | 1, 1, 2 ; 2 | igual | igual | igual |
| **Masas Q** | 1, **3** | 1, **3** | 1, **3** | 1, **8** |
| Up: rango 1, 2, 3 desde orden | 0, 2, 5 | 0, 5, 6 | 0, 5, 7 | 0, 2, 8 |
| Down | 0, 2, 5 | 0, 2, 5 | 0, 2, 5 | 0, 2, no hasta 8 |
| Leptones | 2, 6, 7 | 2, 7, 7 | 2, 6, 7 | 2, 8, no hasta 8 |
| Ecuaciones F con un solo término (violan F = 0) | 11 de 18 | 11 de 11 | 13 de 16 | 0 de 28 (W hasta grado 8) |
| Simetría que queda | Z3 de B + L − 2Y | igual | igual | igual |

- D = 0: residuo por debajo de 10⁻¹³ con todos los generadores, ninguno sin romper (*numerical*). Además hay un punto racional exacto para los generadores diagonales.
- mu8, mu10 y mu11 usan W hasta grado 6 en la fila de F. Un μ más allá de orden 11 no está decidido: el programa llegó al tope de memoria.
- Top y bottom salen los dos sin vevs; el tau, con dos. El bottom ligero pediría tan β grande. b8-hidden saca tan β entre 0,57 y 0,99 para m_S de 10⁸ a 10¹⁰: con eso el bottom pesaría como el top. **Es otro problema abierto.**
- Dimensión 6: ningún triplete acopla a los dos lados (0 parejas), porque la simetría lo prohíbe.

# 2. Las clases de simetría de B8CDD4279DA2

60 puntos exactos, 5 clases salvo reflexiones ocultas (*numerical*, caracteres enteros exactos). Las cotas encienden **todos** los campos invariantes, así que valen para todo conjunto.

| Clase | Qué falla en todo conjunto | Veredicto |
|---|---|---|
| B + L − 2Y, dos clases de 48 campos | un par d sin masa hasta orden 8 | cae |
| Trialidad bariónica, 44 campos | solo 2 de 5 pares d con masa hasta orden 7; down sin rango 3 hasta orden 8 | cae |
| Simetría R de orden 3, 58 campos | con Higgs de una sola componente y F, imposible hasta orden 6; con mezclas, abierto | W₀ la rompería |
| **B + L − 2Y, 54 campos (16 caracteres)** | nada por separado | la que se estudia |

Las de B + L − 2Y dejan tres N y neutrinos de Dirac. La trialidad permite Majorana, pero fuerza 9 singletes sin masa.

# 3. Por qué falla F = 0

Condición usada: **ninguna ecuación F puede tener un único término encendido**, porque nada lo cancelaría. Es necesaria, no suficiente. Los coeficientes se suponen genéricos (no nulos).

| Qué se pide | W hasta grado | Resultado | Método |
|---|---|---|---|
| Segundo par Q hasta orden 6 | 6 | imposible | a mano, programa entero y árbol |
| **Segundo par Q hasta orden 7** | 6 y 8 | **imposible** | árbol de búsqueda exacto |
| Segundo par Q a orden 8 | 8 | posible | los dos |
| Down, cualquier mezcla, hasta orden 6 | 6 y 8 | imposible | árbol; el programa, a grado 6 |
| Leptones, cualquier mezcla, hasta orden 6 | 6 | imposible | los dos |
| Todas las masas (≤ 7, Q ≤ 8) | 8 | posible: F_masses | programa |
| **Masas y Yukawas ≤ 7, Higgs de una componente** | 8 | **imposible** para los tres H_u con top cúbico y todo H_d | programa |

A mano: la masa del segundo par Q usa 58, 113.1 y 113.2, y W contiene 113.2 · 58 · 6.3, el único término de la ecuación de 6.3 hasta grado 6.

Un término de W de grado 9 o más podría cancelar uno suelto; eso queda fuera. El programa entero trabaja con tolerancias; el árbol es aritmética entera y no usa D = 0.

# 4. μ

- **Prohibido a todo orden** (un vector de cargas, sin pedir F). Con H_u 29 o 33, no caben todas las masas hasta orden 6. Con H_u 15 caben, pero leptones no llega a rango 3 hasta orden 6, ni up hasta orden 8 (*numerical*). Encaja con mu-nogo (R7110 a R7119).
- **Retrasado:** ≥ 11 vevs. Con ε = 0,1 daría como mucho unos 10⁷ GeV·g_st. El término de Kähler H_u H_d sigue permitido, del orden de la masa del gravitino (*heuristic*).

# 5. Fuerzas

Un lazo, k = (2, 2, 10/3), sin umbrales de cuerda, cada masa 1,22·10¹⁸ GeV·g_st·ε^k (*numerical*; la fórmula es *heuristic*). Fallo en 1/α; ε se ajusta. Tripletes ligeros permitidos porque la simetría protege el protón.

| Conjunto | Copias con masa elegida | m_S = 10³ | 10⁶ | 10⁹ | 10¹² GeV |
|---|---|---|---|---|---|
| mu8 y mu10 | 0 | 3,25 | 4,18 | 5,15 | 6,14 |
| | 1 | 1,71 | 1,94 | 2,17 | 2,39 |
| | 2 (un d y un Q) | 0,00 | 0,00 | 0,21 | 0,60 |
| mu11 | 0 | 2,88 | 3,74 | 4,68 | 5,69 |
| | 2 (un d y un Q) | 0,00 | 0,00 | 0,09 | 0,48 |
| **F_masses** | 0 | 1,48 | 1,67 | 1,79 | 3,17 |
| | **1 (un d)** | **0,01** | **0,17** | **0,42** | 2,04 |
| | 2 (un d y un Q) | – | – | – | 0,41 |

Pasa el corte de cuatro copias, pero con ε, m_S y una copia libres no predice nada.

# 6. Respuestas para b8-hidden

**(a) Orden del segundo par Q:** 3 en mu8, mu10 y mu11, que violan F = 0; **8** en F_masses. Con F = 0 el orden 7 es imposible y el 8 está permitido. La salida de b8-hidden no necesita justo 7: con 8 también basta una copia elegida, a un lazo y en este conjunto.

**(b) Orden de L H_u N:** el primer acoplo aparece con **1 vev** en los cuatro.

| | mu8 | mu10 | mu11 | F_masses |
|---|---|---|---|---|
| Rango 1, 2, 3 desde orden | 1, 5, 7 | 1, 5, 6 | 1, 9, no hasta 10 | 1, 2, 6 |
| Mayor acoplo de los N sin masa, ε = 0,13 | 1·10⁻³ | 4·10⁻⁵ | 2·10⁻⁸ | 3·10⁻³ |

Hacen falta unos 3·10⁻¹³. La segunda fila incluye que el N ligero solo contiene un poco del que acopla. mu11 es el mejor y aún sobra un factor de unos 10⁵.
Aviso: los N sin masa son el núcleo de la matriz de masas. Con F ≠ 0 ese núcleo no respeta los 4 pares N que se comen los vectores ocultos, así que la segunda fila es orientativa (*heuristic*); los órdenes sin proyectar son exactos.

# 7. Comprobaciones

- **Reglas, con el código de a2cubed-filters** (*numerical*): los 54 campos coinciden. W hasta grado 6: 51 términos míos, 50 suyos. Él nunca tiene uno que me falte. Las diferencias llevan 113.1 · 113.2, que es doblete de dos SU(2): su regla de espín es ahí demasiado estricta. Los cúbicos coinciden.
- **Fuerzas:** el contenido 5 repite los fallos conocidos, 0,28 a 0,46 hasta m_S = 10⁹.
- **Punto 1(a) del criterio, sin hacer por mí:** no reconstruí el espectro con `a2cubed_engine.py`. Me apoyo en las dos extracciones de a2cubed-filters.

# 8. Qué no se demuestra

- No hay vacío: F_masses cumple una condición necesaria de F = 0, no F = 0.
- Quedan abiertos: Higgs que sean mezclas a orden 7, todo lo que use órdenes 8 o más salvo Q, y términos de W de grado 9 o más.
- No miro coeficientes, tamaños reales, dos lazos, umbrales, dilatón ni rotura de supersimetría.
- Algún cálculo pasó de 120 MB con Unity abierto (hasta 192 MB); uno temprano tocó 231 MB antes de arreglar el guardián.

# 9. Contra el criterio

| Punto | Resultado |
|---|---|
| 1. Simetría | pasa para B + L − 2Y; 1(a) sin rehacer |
| 2. Un solo conjunto | **no pasa**: μ prohibido es incompatible; retrasado, sí, sin F = 0 |
| 3. Fuerzas | pasa (1 o 2 copias elegidas) |
| 4. Dimensión 6 | pasa; el bottom sale tan pesado como el top salvo tan β |
| 5. F = 0 | **no pasa** hasta los órdenes dichos |

# Propuestas de registro

| ID | Título | Estado |
|---|---|---|
| R6990 | The 60 exact D-flat points of B8CDD4279DA2 fall in five symmetry classes: three B + L - 2Y, one baryon triality, one order-three R symmetry | numerical |
| R6991 | The exact D-flat points of ADE85C047396 keep only order-three R symmetries that single out one lepton family | numerical |
| R6992 | Two B + L - 2Y classes and the baryon-triality class of B8CDD4279DA2 leave an extra d pair massless in every set, up to 8 and 7 vevs | numerical |
| R6993 | With no lone F term, the second Q pair of B8CDD4279DA2 has no mass up to seven vevs; eight are allowed | numerical |
| R6994 | No set of B8CDD4279DA2 with B + L - 2Y has all masses, rank-three Yukawas up to seven vevs with single-component Higgses, and no lone F term up to degree 8 of W | numerical |
| R6995 | Forbidding mu at every order is incompatible with all masses and rank-three Yukawas in B8CDD4279DA2, to the stated orders | numerical |
| R6996 | Without F = 0, one D-flat set of B8CDD4279DA2 has all masses, rank-three Yukawas and no mu term below eleven vevs | numerical |
| R6997 | The set with all masses and no lone F term fits the three forces with one chosen d mass for superpartners from 1e3 to 1e9 GeV | numerical |
| R6998 | The best sets of B8CDD4279DA2 have a Dirac neutrino coupling with one vev | numerical |
| R6999 | Two codes agree on the superpotential terms of B8CDD4279DA2 except those with a bidoublet, where one spin rule is too strict | numerical |

# Siguiente paso exacto

Resolver F = 0 y D = 0 con coeficientes genéricos partiendo de `F_masses`, con W hasta grado 8, y ver si las masas sobreviven. Es trabajo de a2cubed-b8-walk; el conjunto ya está publicado.
Si aguanta, buscar solo desde ahí los rangos de down y leptones a orden 8 o más. Si no, B8CDD4279DA2 queda sin vacío conocido.

Programas: `scripts/protected_two_{symmetry,all_on,real,fzero,tree,mu,export,neutrino,forces,second}.py`.

# Criterio de aceptación, escrito antes de calcular

**Entrada.** ADE85C047396 y B8CDD4279DA2 de `data/a2cubed_wide.json` @ 294ba129, con la torsión de esa lista. «Vev» es el valor de un campo en el vacío; «conjunto», los campos neutros encendidos; m_S, la masa de las
supercompañeras; H_u y H_d, los dos Higgs; μ, su término de masa. «Exacto» quiere decir aritmética entera o racional.

El orden es el de la tarea. Un modelo cae en el primer punto que falle con claridad, y se dice sobre qué conjuntos vale el fallo.

1. **Espectro y simetría.**
   - (a) Las cargas de todos los fermiones zurdos coinciden entre el motor de a2cubed-check (el que usan los filtros) y `a2cubed_engine.py` (otra álgebra para las parejas de giros y la torsión). Comparten retículo, desplazamientos y programa de comparación.
     Las etiquetas que usan las reglas (sector, 6 r_B, P_R) se comparan entre `a2cubed_rank_fields.py` y `a2cubed_rules.py`. Si no coinciden, se para.
   - (b) Para cada carácter de orden 3 de grado A o B con punto plano exacto: grupo entero que dejan los vevs, carga de W, cargas de los campos ligeros y a qué fila de la tabla de #857 (17:47 UTC) corresponde.
     *Pasa* si prohíbe udd, QQQL y uude, W es neutro (si W lleva carga es una simetría R, que rompe la masa del gravitino: se anota y no cuenta como exacta), las sumas de anomalía de color y débil son iguales módulo 3, y solo queda el Modelo Estándar.
   - (c) **Neutrinos y mezclas.** Si obliga a que los tres neutrinos ligeros tengan masa exactamente cero, o separa a una familia de quarks o de leptones de las otras a todo orden, ese carácter cae: contradice medidas.
     Que obligue a tener singletes N con masa Dirac se anota, con el orden más bajo de L H_u N, pero no elimina.
2. **Un solo conjunto** que conserve la simetría y sea D = 0 exacto con Fayet–Iliopoulos, con todo a la vez:
   - un H_u con acoplo cúbico Q uᶜ H_u y una sola familia pesada con él;
   - μ de ese H_u prohibido a todo orden (vector entero con y·q ≥ 0 en los vevs y > 0 en H_u L para todo L que la simetría no prohíba ya);
   - todos los pares extra con masa (términos reales, todas las reglas, hasta seis vevs);
   - matrices up, down y leptones de rango 3, con H_d separado de los leptones por su carga conservada.
   Primero la obstrucción del contenido 5: H_u protegido junto con up de rango 3. *Imposible* solo si un programa entero termina en «imposible» sobre todos los conjuntos invariantes, y se dice qué supone (un vector, H_u y H_d componentes puras o mezclas).
   Cortado por tiempo es «abierto».
3. **Fuerzas**, un lazo, k = (2, 2, 10/3), sin umbrales de cuerda, en un conjunto del punto 2. Masas naturales: 1/√α′ = 1,22·10¹⁸ GeV·g_st por producto de vevs, unificación en 5,27·10¹⁷ GeV·g_st, escalares de un par nunca por debajo de m_S.
   *Encaja* con un fallo ≤ 0,5 en 1/α. Se da el fallo natural y el menor número de copias con masa elegida, para m_S = 10³, 10⁶, 10⁹ y 10¹² GeV. *Pasa* con cuatro o menos.
4. **Dimensión 6**: ningún triplete de color ligero acopla a la vez a los dos lados, o lo prohíbe la simetría. Bottom y tau por el orden más bajo: se ordena, no elimina, salvo que el top no sea el más pesado.
5. **F = 0**: se minimiza V con todos los campos que la simetría permite, coeficientes genéricos, como en a2cubed-28-susybreak. *Pasa* si V baja a cero con el Modelo Estándar solo y los puntos 2 a 4 siguen valiendo.

**Veredicto.** «Aguanta» si pasa 1 a 3 en el mismo conjunto; «rival serio» si además pasa 4 y 5. Un «no» vale solo para los caracteres y conjuntos que cubra el cálculo.
**Fuera:** dos lazos, umbrales de cuerda, tamaños exactos de los acoplos, dilatón. La rama a2cubed-filters mira estos dos modelos con otro código; no repito su tabla.
