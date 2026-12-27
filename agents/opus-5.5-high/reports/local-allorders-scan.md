# La prueba a todo orden de E62FC0CF2572, aplicada a los demás contenidos

> **Nota de la integración 26 (27 de diciembre de 2026).** E7640B694C90 sí tiene un uᶜdᶜdᶜ y cuatro Q dᶜ L cúbicos (R8184); lo que se dice aquí usaba la regla vieja de los estados invariantes.

`opus-5.5-high`, tarea allorders-scan, 2026-12-25. IDs R7480 a R7489, solo propuestas. Un solo código; nadie más lo ha comprobado. El criterio, subido antes de calcular (392f7fbc), está al final sin cambios.

# Resultado

**Corrección tras la adenda (al final): el conjunto de 30 vevs de F73D172E8E3C no es un vacío a ningún grado.** Donde la tabla dice «0 contra 33, solo hasta grado 9» léase: pasa la cuenta combinatoria a grado 8, pero no se encontró ningún cero de F = D = 0 en él, y a grado 9 la cuenta lo excluye por una ecuación. El «siguiente paso 1» queda hecho, con resultado negativo.

**Ningún otro contenido tiene un conjunto de vevs que sobreviva a la prueba a todo orden. Uno queda cerrado (0D0A9B9832EE), dos sin decidir (0EF54B38C4FD, F73D172E8E3C) y a dos la prueba no se les puede aplicar (E7640B694C90, FB6C0481D80E).** Por el camino apareció un defecto en las reglas heredadas; corregido, E62FC0CF2572 sigue sin conjunto en sus tres clases.

«Elegidos contra reproducidos»: de las condiciones de materia que se piden (una masa por par extra, los rangos de las tres matrices, un par de Higgs ligero sin μ, su top cúbico, los vectores extra rotos), cuántas habría que poner a mano en el mejor conjunto encontrado con D = 0 y las condiciones F en orden. Ese conjunto sale de una búsqueda con W cortado a grado 8 y masas hasta 8 vevs: es una cota superior, mezcla órdenes y no es un vacío.

| Contenido | Simetría exacta del protón | Grupo que actúa sobre los vevs | Prueba estricta a todo orden | Mejor conjunto por rango | Elegidos contra reproducidos |
|---|---|---|---|---|---|
| E62FC0CF2572 (control) | B + L − 2Y, 36 caracteres | 14 U(1) y un SU(2), singletes y dobletes: teorema C | **cerrado**: sin conjunto en las tres clases, árboles completos | no recalculado aquí (el de 37 vevs de `local-e62f-set`, que falla a grado 9) | no recalculado |
| 0D0A9B9832EE | paridad de materia, 64 caracteres | toro × SU(2)³ con dobletes (12 caracteres con top) o con tripletes (4) | **cerrado**: ningún grupo de caracteres tiene conjunto | ninguno encontrado en 240 s por grupo | sin cifra; se piden 38 o 39 |
| 0EF54B38C4FD | paridad de materia, 84 caracteres | toro × SU(2)ⁿ con dobletes (34 caracteres con top) o con multipletes de 4 (19) | **sin decidir**: 15 árboles sin terminar (0,03 % a 6 % cerrado), 11 grupos sin empezar | 31 vevs (carácter 58): nada elegido con W a grado 8; un término de W con 9 vevs lo apaga | 0 contra 33, solo hasta grado 8 |
| F73D172E8E3C | paridad de materia, 88 caracteres | igual que el anterior (38 y 12 caracteres) | **sin decidir**: 20 árboles cortados a 40 s (0,01 % a 20 %) | 30 vevs (carácter 58): nada elegido con W a grado 8; el primer término de W encendido tiene 10 vevs | 0 contra 33, solo hasta grado 9 |
| FB6C0481D80E | paridad de materia, 16 caracteres | multipletes de 8 y 16: ningún teorema | **la prueba no llega**: 70 o 74 campos invariantes, el programa admite 62 | no buscado | abierto |
| E7640B694C90 | ninguna de orden 2 o 3 | no mirado | **la prueba no se aplica; abierto** | no buscado (141 campos neutros) | abierto |

Qué significa cada fila:

- **Cerrado** vale para masas y μ hasta 8 vevs y Yukawas hasta 7 (grado total 10), coeficientes genéricos y un carácter por grupo de caracteres. No cubre masas que nazcan a grado total 11 o más, vacíos cortados a grado finito, ni dW = 0 con W ≠ 0.
- **De qué depende.** R7460 está refutada como regla general (`rotation-conjecture` @ a380cdd1). Un árbol de «monomios apagados» contiene todos los vacíos solo en el caso de su teorema C: el grupo que actúa sobre los campos con vev es un toro por factores SU(2), cada campo es singlete o doblete de un solo factor, y la poda por D es la del cono. Donde hay multipletes de 3, 4 o más, el árbol **cierra solo los conjuntos con todos los monomios apagados**, no «no hay vacío».
- **Ninguno de los conjuntos por rango es un superviviente.** Pasan la cuenta de F con W cortado; a un grado mayor tienen un término de W entero encendido. Es el mismo patrón que el conjunto de 37 vevs de E62FC0CF2572.
- **Sin decidir no es imposible.** Los árboles de 0EF54B38C4FD y F73D172E8E3C son mucho mayores que los de E62FC0CF2572 y no terminan en dos horas.

# 1. Control y un defecto en las reglas heredadas

**Control: exacto.** Los programas generalizados y los originales dan el mismo árbol para la clase de 50 campos de E62FC0CF2572 desde cero: 190 027 nudos, «no hay», ninguna hoja sin decidir (*numerical*). El número guardado, 481 307, viene de un árbol reanudado con dos cortes de Yukawa distintos y no se puede reproducir tal cual.

**Defecto (regla N de `e62f_set_rules.py`).** La regla de las partes que invierte la involución de la red usaba el peso más alto de cada multiplete cargado. Esas etiquetas dependen de la componente; las correctas son las de las componentes cuyas cargas suman cero.
- En E62FC0CF2572 la regla vieja acertaba en los 169 acoplos cúbicos exactos no nulos; por eso no se vio.
- En 0D0A9B9832EE prohibía 36 acoplos cúbicos exactos no nulos, entre ellos los seis tops. En 0EF54B38C4FD, 3.
- Corregida: 0 desacuerdos con los acoplos cúbicos exactos en E62FC0CF2572, 0D0A9B9832EE y 0EF54B38C4FD, en los dos sentidos, para todos los tipos de campo. En F73D172E8E3C solo se comparó la parte neutra (18 de 18). *Numerical, solo a orden cúbico.*

**Qué cambia en E62FC0CF2572.** Los términos neutros de W hasta grado 8 no cambian en ninguna clase. Cambian entradas de matrices:
- clase de 58: tres entradas de masa ganan términos (db 80 × d 87, db 80 × d 90, H 83 × L 93) y la Yukawa (L 88.0, e 85, L 93) empieza con 5 vevs en vez de 6;
- clase de 50: H 83 × L 93 y la misma Yukawa;
- clase de 54: nada.

**Otros dos fallos de método, corregidos.**
- Una hoja donde «¿hay algún término de W encendido a algún orden?» quedaba sin respuesta se contaba como cerrada. Ahora se prueba con las demás condiciones y, si las pasa, se cuenta como sin decidir. En la clase de 50 había 22 hojas así en una pasada intermedia.
- La prueba de D en las hojas pedía que todos los campos del conjunto pudieran estar estrictamente encendidos. Eso no vale en un marco complejo. Ahora pide lo que sí vale: la condición de cono y todas las cargas rotas.

**E62FC0CF2572 con todo corregido** (*numerical*, letras `MYmDZO`):

| Clase | Resultado | Nudos | Hojas sin decidir |
|---|---|---|---|
| 58 campos (carácter 18) | no hay, árbol completo | 193 165 | 0 |
| 54 campos (carácter 22) | no hay: el par eb 18 × e 17 no tiene masa hasta 8 vevs | 1 | 0 |
| 50 campos (carácter 24) | no hay, árbol completo | 188 213 | 1, decidida aparte |

La hoja sin decidir de la clase de 50 es un conjunto de 30 vevs. Tiene un término de W de grado 16 hecho solo con sus campos (producto explícito, con la regla W → −W comprobada), así que falla.

**Hipótesis bajo las que se mantienen.** En las tres clases el grupo que actúa sobre los campos invariantes son 14 U(1) y un SU(2), con multipletes de tamaño 1 y 2 nada más: caso C. La poda por D en los nudos es la de cono, y ahora también en las hojas. Queda una reserva de `local-hidden-invariants`: en 16 de 377 productos de multipletes los coeficientes de W no son independientes por invariante del grupo pequeño.

**Afirmaciones anteriores que toca el defecto.**
- Repetidas aquí con la regla corregida: R7461, R7465, R7466. Se mantienen, con las hipótesis de arriba en lugar de R7460.
- Calculadas con las entradas viejas y **no repetidas**: R7450, R7451 (masas y rangos del conjunto de 37 vevs), R7453, R7454, R7456 (árboles anteriores) y R7463 (los dos pares d sin masa en el marco girado). R7463 hay que recontarla: dos de las entradas que cambian son masas de pares d.
- No tocadas, porque solo usan términos neutros: R7452, R7455 en su parte neutra, R7457, R7458, R7462, R7464.

# 2. Contenido por contenido

Un carácter por grupo; un grupo son los caracteres con la misma simetría, el mismo número de campos invariantes, las mismas fases ligeras, el mismo número de campos de cada tipo en cada fase, el mismo número de tops cúbicos y el mismo grupo actuando. No está probado que los caracteres de un grupo sean equivalentes. En ningún contenido de los cinco hay W → −W en la prueba de la red.

**0D0A9B9832EE** (64 caracteres de paridad de materia):

| Caracteres | Qué pasa |
|---|---|
| 24 | la parte de Cartan de D = 0 no tiene solución |
| 24 | ningún top cúbico con las fases ligeras |
| 12 (49 campos, caso C) | árbol completo, 2215 nudos, no hay conjunto |
| 4 (45 campos, con tripletes ocultos) | cerrado en la raíz: un quark d no tiene entrada de Yukawa ni de masa hasta 7 vevs |

El grupo de 4 no está en el caso C, pero se cierra por una condición de rango que no depende del marco. Choca con `local-parity-ceiling` (pausado), que tenía conjuntos «con todo» con una condición F más débil; no lo he reconciliado.

**0EF54B38C4FD** (84 caracteres). 17 con más de 62 campos, 8 sin D = 0, 3 grupos (6 caracteres) sin top, 3 grupos cerrados en la raíz por una masa que falta, 15 árboles sin terminar tras unos 200 s cada uno y 11 grupos sin empezar. Conjuntos por rango, comprobados después a todo orden:
- carácter 58, 31 vevs: nada que elegir con W a grado 8; un término con 9 vevs entero encendido;
- caracteres 77 y 14, 39 y 37 vevs: nada que elegir, pero ya hay un término cúbico de W con sus tres campos encendidos, así que dependen de una compensación;
- otros grupos: falta una cosa (un vector extra sin romper, o μ presente).

**F73D172E8E3C** (88 caracteres), gemelo del anterior. Árboles cortados a 40 s para ver cierres en la raíz: 4 grupos cerrados, 20 sin terminar. Conjuntos por rango:
- carácter 58, 30 vevs: nada que elegir; ningún término de W encendido hasta grado 9; el primero tiene 10 vevs. Es el mejor de toda la búsqueda;
- caracteres 30, 28 y 43: nada que elegir, con un término cúbico de W encendido.

**FB6C0481D80E.** 16 paridades de materia, todas con 70 o 74 campos invariantes y con multipletes ocultos de 8 o 16 componentes. El programa usa máscaras de 64 bits y ningún teorema cubre ese grupo.

**E7640B694C90.** `a2cubed_filters_all.characters` no devuelve ningún carácter de orden 2 o 3 igual para las tres familias con todos los pares pudiendo pesar. La prueba no se aplica; el contenido queda abierto, no descartado. Sin simetría, por reglas de selección (*numerical*): ningún udd, QLd ni LLe cúbico; con un vev, 2 de LLe y ninguno de udd ni QLd; 2 bilineales L × H con un vev. No miré órdenes mayores (141 campos neutros no caben en las tablas).

# 3. Controles pedidos por el coordinador

**B565D9970A05, de acuerdo.** Con los certificados de `b565-degree9` @ 729e9827 y su `check` en esta máquina, los dos puntos de la clase 18 cumplen F = 0 y D = 0: V = 6,6·10⁻⁷⁰ y 3,6·10⁻⁷⁰, cada ecuación por debajo de 7·10⁻³⁴ de la suma de sus términos. R7467 queda resuelta a su favor. Su `rotate` con 12 arranques: en el primer punto ningún monomio de los 3595 conserva todos sus campos (había 1524 encendidos); en el segundo la suma baja a 4·10⁻²⁸ pero 3 monomios no tienen ningún campo pequeño. Solo lectura.

**Invariantes ocultos.** El cálculo viejo no cabía en 195 MB con diez tripletes de SU(3). El nuevo los construye como productos de los invariantes elementales. Coincide con el viejo en 1200 productos al azar de tres contenidos y reproduce exactas las listas de la clase de 50 de E62FC0CF2572.

# 4. Desviaciones del criterio

- El criterio decía «clase» = mismos campos invariantes. Cada carácter tiene los suyos; agrupo como se dice en la sección 2.
- Añadí el top cúbico como parte del grupo, tras ver que el primer carácter de un grupo podía no tenerlo y otros sí.
- La columna de rango y «elegidos contra reproducidos» se añadieron después, por la regla de veredictos del 25 de diciembre.
- F73D172E8E3C no tuvo dos horas de árbol: visto 0EF54B38C4FD, repartí su tiempo entre cierres en la raíz y búsqueda por rango.
- No llegué a los demás contenidos de las listas (a) y (b).
- Memoria: el corte propio a 195 MB de bytes privados saltó al construir las listas de términos de 0D0A9B9832EE, antes de cambiar el cálculo de invariantes. Después no volvió a saltar; los árboles que miré iban por 120 MB.

# 5. Lo que no está mostrado

- Que 0EF54B38C4FD o F73D172E8E3C no tengan conjunto: sus árboles no terminan.
- Que los caracteres de un mismo grupo den el mismo resultado.
- Nada sobre los caracteres con más de 62 campos invariantes (17 en 0EF54B38C4FD, 20 en F73D172E8E3C, 159 paridades de materia en E62FC0CF2572, todo FB6C0481D80E).
- Las reglas de selección más allá del orden cúbico: solo ahí se compararon con coeficientes exactos.
- Que los conjuntos por rango sean vacíos: no se resolvió F = D = 0 en ninguno, ni se recontaron masas a orden coherente.
- Protón, QQQL, uude e intercambio de tripletes: no hay superviviente sobre el que calcularlos.

# 6. Títulos propuestos para el registro

- R7480 (numerical): *The generalised all-orders tree reproduces the original one on the class of 50 fields of E62FC0CF2572 node for node (190027 nodes from scratch).*
- R7481 (numerical): *The involution rule of the e62f-set selection rules must use the components of charged multiplets whose charges add up to zero; with highest weights it forbids 36 exact non-zero cubic couplings of 0D0A9B9832EE and 3 of 0EF54B38C4FD.*
- R7482 (numerical): *With the corrected rule and leaf tests valid in a complex frame, the three classes of E62FC0CF2572 have no set with every monomial of W off, D = 0, the F count at every order, all masses and no mu to 8 vevs and Yukawas to 7; the acting group is a torus times one SU(2) with singlets and doublets.*
- R7483 (numerical): *0D0A9B9832EE has no such set in any group of its 64 matter-parity characters, one character per group.*
- R7484 (numerical): *0EF54B38C4FD is undecided by the all-orders tree; its best set, 31 vevs, needs no chosen mass with W cut at degree 8 and has a term of W with nine vevs fully on.*
- R7485 (numerical): *F73D172E8E3C is undecided by the all-orders tree; its best set, 30 vevs, needs no chosen mass with W cut at degree 8 and its first fully-on term of W has ten vevs.*
- R7486 (numerical): *E7640B694C90 has no character of order 2 or 3 of the kind used by the filters; by selection rules it has no cubic udd, QLd or LLe and two LLe terms with one vev. FB6C0481D80E has only matter parities with 70 or 74 invariant fields.*
- R7487 (numerical): *The two stored class-18 points of B565D9970A05 satisfy F = 0 and D = 0 with V below 1e-69 when checked from the certificates on another machine.*
- R7488 (numerical): *Hidden invariants built from the elementary ones agree with the kernel computation on 1200 random products of three contents.*
- R7489: sin usar.

# 7. Siguiente paso exacto

1. Resolver F = D = 0 en el conjunto de 30 vevs de F73D172E8E3C (carácter 58) con W cortado a grado 9, refinar a V < 1e-50 y recontar masas y rangos a ese mismo grado. Es el único conjunto de la búsqueda que aguanta un grado más que el de E62FC0CF2572.
2. Que otro código repita el árbol de la clase de 50 de E62FC0CF2572 con la regla corregida y recuente R7463.
3. Para decidir 0EF54B38C4FD y F73D172E8E3C hace falta otra poda, no más tiempo: los árboles cierran sobre todo por términos de W encendidos, no por materia.
4. Máscaras de más de 64 bits para los caracteres con más de 62 campos invariantes.

# Archivos

`scripts/allorders_labels.py` (espectro y simetrías de cualquier contenido), `allorders_run.py` (un contenido entero), `allorders_cubic_check.py`, `allorders_invariants_test.py`; `e62f_set_{rules,search,tree,deep,halfturn,halfphase}.py` generalizados. `data/allorders_scan.jsonl` (un registro por contenido), `allorders_scan_e62f.jsonl` (árboles de control y repeticiones), `allorders_scan_best.jsonl` (conjuntos por rango). Los dos programas de comprobación leen las etiquetas de una carpeta de trabajo fuera del repositorio.

# Criterio, escrito y subido antes de calcular

**Pregunta.** ¿Tiene algún contenido distinto de E62FC0CF2572 un conjunto de vevs que sobreviva a la prueba a todo orden de `local-hidden-invariants` @ 17997f18?

**Palabras.** *Vev*: valor de un campo neutro en el vacío. *Conjunto*: los campos neutros encendidos. *Simetría exacta del protón*: carácter de orden 2 o 3 de las cargas, igual para las tres familias, con W neutro, que prohíbe udd, QLd, LLe y L H_u (paridad de materia, B + L − 2Y o trialidad bariónica) y que los vevs no rompen. *Clase*: caracteres con los mismos campos invariantes y las mismas fases en los campos cargados. *Par extra*: campos de tipos conjugados que no son las tres familias ni el par de Higgs ligero.

**Contenidos, en este orden:** E7640B694C90, FB6C0481D80E, 0EF54B38C4FD, F73D172E8E3C, 0D0A9B9832EE; después, si queda presupuesto, los demás de las listas (a) y (b) de `local-wide2-filters` por número creciente de pares. Se salta, diciéndolo, el que esté vedado, no tenga simetría exacta del protón con D = 0 posible, o tenga más de 62 campos invariantes (el programa usa máscaras de 64 bits).

**Paso 0, control.** Los programas se generalizan: bloques de masa, pares, estados comidos por vectores, par de Higgs y matrices de Yukawa se deducen de los tipos y las fases de cada contenido, para simetrías de orden 2 o 3. Con ellos se repite desde cero la clase de 50 campos de E62FC0CF2572 (carácter 24, masas y μ hasta 8 vevs, Yukawas hasta 7). Debe dar «no hay». El número de nudos se compara con una pasada desde cero del programa original, porque el número guardado (481 307) viene de un árbol reanudado con dos condiciones distintas y no es reproducible tal cual. Si los dos números no coinciden, se explica o se para.

**Por contenido.**
1. Simetrías exactas del protón con los programas de los filtros (`a2cubed_filters_all.characters`), D = 0 posible y top cúbico con las fases ligeras; clases.
2. Prueba en la red de si existe W → −W (programas de `local-plane-exchange` y `local-e62f-set`); si existe, sus fases entran en las reglas. Si no se puede calcular, se dice y el árbol va sin esa regla, que solo puede dar más conjuntos, no menos.
3. Un árbol por clase (un carácter por clase) con las letras `MYmDZO`: D = 0; ningún monomio de W encendido a ningún orden; ecuaciones F contadas a todo orden; masa para cada par extra; un par de Higgs ligero sin μ y con top cúbico; Yukawas up, down y leptones de rango completo contando la mezcla con los pares pesados. **Corte común: grado total 10** (un término de masa con k vevs tiene grado k + 2 y uno de Yukawa k + 3): masas y μ hasta 8 vevs, Yukawas hasta 7.

**Presupuesto.** Unas dos horas de cálculo por contenido, repartidas entre sus clases. Un proceso; corte propio a 195 MB de bytes privados (120 MB si el editor de Unity está abierto).

**Veredictos, por contenido.**
- *Superviviente*: un conjunto pasa el árbol y además F = D = 0 se resuelve con coeficientes genéricos al mayor grado coherente alcanzado, refinado a V < 1e-50 en multiprecisión, con los pares sin masa y los rangos recontados a orden coherente. Se da el mayor |x| y, por fases, dimensión 4, QQQL, uude y el intercambio de cada triplete de color. Entonces se para y se informa.
- *Cerrado*: todos los árboles de todas sus clases terminan sin conjunto y sin hojas sin decidir.
- *Sin decidir*: algún árbol no termina o deja hojas sin decidir; se da la parte cerrada (peso 2^-profundidad).
- *No aplicable*: sin simetría exacta, vedado o fuera del alcance del programa.

**De qué depende todo «cerrado».** De la conjetura R7460 (un vacío con monomios de W que se compensan se puede girar a uno con todos apagados; dos huecos abiertos) y de coeficientes genéricos. Vale para masas y μ hasta 8 vevs y Yukawas hasta 7. No cubre masas que nazcan a grado total 11 o más, vacíos cortados a grado finito, dW = 0 con W ≠ 0, ni los caracteres de la clase que no se calculan.

# Adenda: el conjunto de 30 vevs de F73D172E8E3C. Criterio, escrito y subido antes de calcular

IDs R7489 y R7720 a R7725, solo propuestas.

**Punto.** F73D172E8E3C, carácter 58, el conjunto de 30 vevs de `data/allorders_scan_best.jsonl`.

**Coeficientes.** Un número al azar por invariante oculto de cada producto de multipletes, semilla fija. Los cúbicos exactos publicados están guardados solo en módulo, así que no se usan; se dice.

**Qué W se usa.** Todos los términos hasta grado 8 entre los campos invariantes. A grado 9 y 10, los términos hechos de campos del conjunto y los lineales en un campo de fuera: son los únicos que entran en F = 0 en un punto con solo el conjunto encendido.

**Pasos y veredictos.**
1. *Grado 9.* F = D = 0 con término de Fayet-Iliopoulos y todos los generadores ocultos, refinado en multiprecisión. «Cero» si V < 1e-50 y cada ecuación está por debajo de 1e-30 de la suma de los módulos de sus términos. Si la homotopía no llega en 12 arranques: «no encontrado», que no es «no existe».
2. *Recuento al mismo grado total 9:* masas y μ con hasta 7 vevs, Yukawas con hasta 6. Se dan los valores singulares; cuenta como cero uno por debajo de 1e-10 del mayor de su matriz. También el recuento con 8 y 7 vevs, aparte, para ver qué nace después.
3. *Grado 10.* Primero la cuenta exacta: si el término de W enteramente encendido es el único de su ecuación, el conjunto no tiene cero a grado 10. Después, para cada campo de fuera añadido de uno en uno, la cuenta de ecuaciones F contra direcciones a grado 10; se resuelve el mejor si alguno pasa. «Sobrevive con el campo X» solo con cero refinado. Si ninguno pasa: «no sobrevive añadiendo un campo»; dos o más campos no se prueban.
4. *(M) aparte:* mayor |x|, y el tamaño de los términos de cada ecuación F grado a grado.
5. *Lista de `chosen-review` @ 9b070fe6* (13 cosas medidas): cada una «reproducida», «no reproducida» o «no calculada», con su número. N = números elegidos, con la lista: las masas de pares que el punto no da y un μ ajustado cuentan como elegidos, no como fallos. Fuerzas, tamaños de masas y neutrinos no se calculan aquí salvo que salgan del recuento; se dirá «no calculado».
6. *Protón:* por fases de la paridad, qué operadores de dimensión 4 y 5 están permitidos; tamaño contra la cota solo si sale del recuento.

**Antes de las tablas.**
- *Atajo del espín oculto* (`local-b565-second` @ a23ffadd): mis reglas calculan los invariantes ocultos de verdad. Prueba: para cada multiplete neutro con carga oculta de los cuatro contenidos, los productos de componentes del mismo multiplete de peso cero y grado 2 a 4; si mis reglas dan invariante donde lo hay (determinante de un bidoblete), la respuesta es «no lo tienen».
- *Choque con `parity-ceiling`* en 0D0A9B9832EE: sus conjuntos, si están subidos, se pasan por mis condiciones y se dice cuál falla y a qué grado.

# Adenda: resultado

**El conjunto de 30 vevs de F73D172E8E3C no da un vacío. No hay «mejor punto», así que la lista de `chosen-review` no se puede evaluar en un punto.** Todo *numerical*, coeficientes al azar por invariante (ningún coeficiente exacto usado), un solo código.

| Grado de W | Qué pasa en el conjunto de 30 vevs |
|---|---|
| 8 | F = 0 tiene soluciones en el toro del conjunto (12 arranques de 12). Al imponer D = 0 a lo largo de ellas, los vevs de 7.0 y 23.1 se van a cero en los 6 arranques mirados, y en 4 de ellos otros tres a cinco más. Queda V entre 5·10⁻¹⁷ y 2·10⁻¹⁵, no un cero. |
| 8, sin 7.0 ni 23.1 (28 vevs) | La cuenta pasa y solo falta la masa del octete de color. D = 0 vuelve a empujar vevs hacia cero (el menor queda entre 10⁻⁶ y 10⁻³): V entre 10⁻¹⁸ y 3·10⁻¹⁶. Tampoco es un cero. |
| 9 | Ningún término de W enteramente encendido, pero 55 términos lineales en un campo de fuera dan 15 ecuaciones independientes y los campos solo resuelven 14. **Excluido por una ecuación** (cuenta genérica, 12 arranques iguales). |
| 10 | 13 términos de W enteramente encendidos, con peso común, y 7 ecuaciones de más. Excluido. |
| 10, con un campo de fuera añadido | Probados los 28. Ninguno pasa la cuenta; el mejor (31.1) deja 6 ecuaciones de más y 19 términos encendidos. Dos o más campos añadidos: no probado. |

- **Mi error:** dije que este conjunto «aguanta un grado más» porque su primer término de W encendido tiene 10 vevs. A grado 9 lo que falla no es un término encendido, sino las ecuaciones F de los campos apagados.
- **(M), aparte.** No hay cero que refinar, así que no hay V < 1e-50 ni recuento de masas a orden coherente. En las soluciones de F = 0 el mayor |x| es 6, en las unidades del programa (término de Fayet-Iliopoulos con coeficiente 1); no lo he pasado a unidades de la cuerda. La serie por grados no se da: sin cero no tiene sentido, y la normalización de los invariantes es arbitraria.
- **Lista de `chosen-review` (13 cosas medidas), a nivel de conjunto y no de punto:**

| n.º | Cosa medida | Estado |
|---|---|---|
| 1 | grupo y tres familias netas | reproducida por la cuenta de campos de cada tipo y fase del carácter 58 |
| 2 | cargas enteras sin color | no calculada aquí |
| 3 | un par de Higgs ligero | solo por ceros de la matriz en el conjunto, con W a grado 8; sin punto |
| 4, 5 | las dos relaciones entre las fuerzas | no calculadas |
| 6 | protón, dimensión 5 | no calculada. La paridad de materia permite QQQL y uude; no miré a qué orden aparecen |
| 7 | protón, dimensión 6 | no calculada |
| 8 | pares extra fuera de alcance | sin punto. En el conjunto de 28 vevs faltaría elegir la masa del octete |
| 9 | top de orden 1 en el Higgs ligero | hay top cúbico con las fases ligeras; tamaño no calculado |
| 10 | tres quarks up con masa | solo por ceros, en el conjunto de 30; sin punto |
| 11, 12 | bottom/top, tau/bottom | no calculadas |
| 13 | tres neutrinos ligeros | no calculada |

  **Elegidos contra reproducidos: sin cifra.** Ningún punto reproduce nada; a nivel de punto solo consta la número 1, que es del espectro. Dimensión 4 del protón: prohibida por la paridad exacta del carácter (udd, QLd, LLe, L H_u).
- **Atajo del espín oculto: no lo tienen mis reglas.** Calculan los invariantes ocultos de verdad. Encuentran el determinante de cada bidoblete neutro (grado 2 y 4) en 0EF54B38C4FD (4 bidobletes) y en F73D172E8E3C (2). E62FC0CF2572 y 0D0A9B9832EE no tienen ningún multiplete neutro que forme un invariante solo a grado 2, 3 o 4; los (3, 2) de E62FC0CF2572 podrían formarlo a grado 6, que no probé. Ningún veredicto de hoy cambia y no repetí nada.
- **Choque con `parity-ceiling` en 0D0A9B9832EE: no lo hay.** Sus conjuntos «con todo» cumplen solo la condición F necesaria (ninguna ecuación de un solo término, W a grado 6). Su propio archivo de estado dice que F = 0 término a término es imposible, que es lo que da mi árbol. Sus conjuntos no están subidos (la rama solo tiene el criterio), así que no pude pasarlos por mis condiciones.
- **Dos cambios de programa:** los invariantes elementales se dividen por 12 para que los coeficientes no crezcan con el número de factores (no cambia qué términos existen: 400 de 400 productos al azar iguales), y una comprobación interna del resolvedor pasa a ser relativa.

**No mostrado.** Que el conjunto no tenga cero a grado 8: es una búsqueda de 12 arranques, y el punto con D = 0 puede estar en un conjunto menor que no localicé. Nada con coeficientes exactos.

**Títulos propuestos.**
- R7489 (numerical): *The own selection rules of allorders-scan keep the invariants that one hidden multiplet forms alone: the bidoublet determinants of 0EF54B38C4FD and F73D172E8E3C are found at degree 2 and 4.*
- R7720 (numerical): *On the 30-vev set of F73D172E8E3C (character 58) F = 0 has solutions with W cut at degree 8, but D = 0 along them sends at least two vevs to zero; no zero of F = D = 0 found in 12 starts.*
- R7721 (numerical): *At degree 9 that set has 15 independent F equations for 14 solvable directions, with no W term fully on: excluded for generic coefficients by one equation.*
- R7722 (numerical): *At degree 10 the set has 13 W terms fully on and 7 equations too many; adding any one of the 28 outside fields does not pass the count.*
- R7723 a R7725: sin usar.

**Siguiente paso exacto.** Seguir el flujo de D = 0 hasta su límite en el conjunto de 28 vevs (qué campos se apagan del todo) y repetir la cuenta en ese soporte; si pasa, resolver ahí. Es barato: medio minuto por arranque.
