**Decisión del 4D que esta nota cambia:** en qué red izquierda se construye la cuerda supersimétrica del giro 1/6. Conviene dejar la red de M30, N(E6⁴), y pasar a **N(D4⁶) − A2** o **N(A5⁴D4) − A2**. En ellas hay cuerdas que pasan a la vez las dos pruebas en que cayó M32: las fuerzas con supercompañeras pesadas y ninguna fuerza U(1) de más.

# SIXTH-LATTICES: otras redes para el giro 1/6

> **Nota (integración 56, 29 de diciembre de 2026).** **Corregido.** (1) «M33 pasa las dos pruebas» suponía masas libres y no miraba si D = 0 hace pesado al Higgs del top: con su paridad el top se pierde, y con las 88 que lo conservan las fuerzas no se juntan (R10401, R10402, R10406, [m33-base.md](m33-base.md)). **M33 pasa a la reserva.** (2) Las listas no eran completas por debajo de k_Y = 5/3: dos filtros tiraban esos valores (R10502, [low-ky.md](low-ky.md)).

> **Nota (integración 55, 29 de diciembre de 2026).** **Corregido.** (1) «Dos cuerdas pasan las dos pruebas» vale para la primera búsqueda; con otras paridades y más rangos pasan nueve (R10385, [forces-filter.md](forces-filter.md)). (2) El m_S de M34, 7·10¹⁰ GeV, suponía masas libres; con las que obligan D = 0 y F cúbica es 1,3·10⁹ GeV como mucho, y con las estimadas las fuerzas no se juntan (R10427, R10428, [m34-base.md](m34-base.md)). **M34 pasa a la reserva.** (3) Hay dos cuerdas con dos grupos ocultos que pasan los filtros uno a uno, no a la vez (R10388, R10389).

> **Nota (integración 54, 29 de diciembre de 2026).** Registrado como R10280 a R10292. A, B y C se llaman **M33, M34 y M35**; M33 y M34 son candidatas, sin vacío. Recontado desde los datos: 254, 205 y 162 cuerdas; 20 con fuerzas, 59 con paridad, 2 con las dos. El m_S máximo de las tres sale igual con `m32_forces.py`. **Precisión:** la fila «parejas extra [Q, u, d, e]» no lo cuenta todo. A y B tienen además dos parejas con color de hipercarga 1/6, que cuentan en las fuerzas. Y a la intensidad donde se juntan las fuerzas de A (1/α de 20 a 26) haría falta un grupo oculto de número de Coxeter 7 o más, no de 3 a 5 (R10302).

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs propuestos R10280 a R10292. Rama `opus-5.5-high/sixth-lattices`. Sitio 3. Una sola persona autora, sin revisar.

## 1. Resultado

**Primero, lo que falla.**

1. **Ninguna cuerda pasa las tres pruebas a la vez**: fuerzas con m_S ≥ 10⁹ GeV, ningún U(1) de más con neutrinos de Majorana, y dos grupos ocultos que fijen el acoplo (`dilaton-target`). Hay dos que pasan las dos primeras y otras tres que pasan la segunda y la tercera.
2. **La simetría Z4R exacta aparece por primera vez en este giro, pero no sirve.** Está en 2 cuerdas de N(D4⁶). En una no hay D = 0. En la otra quedan un U(1) y 9 parejas sin masa, y con k_Y = 3 y su contenido las fuerzas no se juntan ni con todas las masas libres.
3. **μ no está prohibido** en ninguna de las tres finalistas: aparece con 1 o 2 valores neutros.
4. **No he resuelto ningún vacío.** Todo lo que sigue es D = 0, cargas y reglas de selección.

**Las tres cuerdas, en orden.** Todas tienen un solo quark up pesado a tres campos.

| | A | B | C |
|---|---|---|---|
| Red | N(D4⁶) − A2 | N(A5⁴D4) − A2 | N(A5⁴D4) − A2 |
| Desplazamiento V | (18, 15, 22, 45, 56, 3) | (34, 3, 419, 254, 12) | (41, 2, 262, 179, 1) |
| k_Y | **5/3** | 31/15 | 41/15 |
| Parejas extra [Q, u, d, e] | [0, 0, 3, 0] | [0, 0, 6, 2] | [0, 0, 8, 3] |
| Mayor m_S con las tres fuerzas juntas | **1·10¹¹ GeV** | **7·10¹⁰ GeV** | 9·10⁶ GeV |
| Paridad con top y sin U(1) de más | sí, 64 | sí, 16 | sí, 8 |
| Neutrinos con masa de Majorana permitida | 4 | 3 | 6 |
| Pesados a tres campos (up, down, leptón) | 1, 0, 0 | 1, 1, 0 | 1, 1, 0 |
| Bottom y tau: valores neutros que piden | 1 y 1 | 0 y 3 | 0 y 1 |
| uude directo | no aparece hasta 14 (45 de 54 combinaciones probadas) | 1 | 2 |
| QQQL directo | 4 | 3 | 2 |
| Grupos ocultos que quedan enteros | SU(2)⁴ | SU(5) × SU(2)² | **SU(5) × SU(3)** |
| **Primera condición que falla** | acoplo: solo quedan SU(2), y hace falta un C₁ de 3 a 5 | acoplo: falta el compañero SU(3); además uude con 1 valor | **fuerzas**: m_S ≤ 9·10⁶ GeV |

El orden sigue las dos pruebas que pidió la coordinación. La tercera, la de los dos grupos ocultos, es heurística y solo ordena.

| Enunciado | Tipo | Estado |
|---|---|---|
| Lado derecho: punto E6, giro (1/6, 1/6, 1/3); un solo desplazamiento de orden 6 | IMPUESTO | – |
| Color y fuerza débil de nivel 1, k_Y ≤ 11/3, tres Q netas | IMPUESTO | – |
| Un solo up pesado y como mucho un down y un leptón, a tres campos | IMPUESTO | – |
| Paridad de materia, campos encendidos, grupos que confinan | IMPUESTO (elegidos de listas completas) | – |
| Espectros y número de familias | DEDUCIDO | *numerical*, dos programas |
| Fuerzas, pruebas 1 y 2 | DEDUCIDO | *numerical*, un lazo sin umbrales |
| Las tres familias salen 2 + 1 casi siempre | DEDUCIDO | *numerical*, en una muestra |
| Z4R en 2 cuerdas de N(D4⁶) | DEDUCIDO | *numerical* |
| **Contraejemplo** a «el giro 1/6 da siempre un solo up pesado»: hay cuerdas con 2 y 3 iguales | | *numerical* |
| **Contraejemplo** a «Z4R exacta no existe en este giro»: las 2 cuerdas citadas | | *numerical* |

## 2. Las redes, por estructura

El lado izquierdo es una red de Niemeier a la que se quita un A2. El tamaño máximo del grupo oculto lo fija la red, antes de contar nada:

| Red | Mayor grupo oculto posible | Número de Coxeter | Mirada |
|---|---|---|---|
| N(A2¹²) − A2 | SU(3) | 3 | sí, lista completa |
| N(A3⁸) | SU(4) | 4 | no |
| N(A4⁶) | SU(5) | 5 | no |
| N(D4⁶) − A2 | SO(8) | 6 | sí, lista completa |
| N(A5⁴D4) − A2 | SU(6) | 6 | **solo** con color en un A5, SU(5) oculto en otro y A2 quitado del D4 |
| N(A8³) | SU(9) | 9 | no |
| N(E6⁴) − A2 (M30) | E6 | 12 | en `sixth-susy` |

N(A5⁴D4) entra porque es la única de las tres con sitio para SU(3) × SU(5), la pareja que pide `dilaton-target`.

## 3. La cuenta, filtro a filtro

| | N(A2¹²) | N(D4⁶) | N(A5⁴D4), SU(5) oculto |
|---|---|---|---|
| Desplazamientos admisibles, salvo simetría | 195 838 | 152 123 | 248 655 |
| Elecciones de color y fuerza débil con tres Q netas | 13 411 | 16 110 | 56 227 |
| con término Q u H o Q d H | 9 694 | 13 475 | 49 497 |
| con hipercarga k_Y ≤ 11/3 | 6 285 | 8 658 | 16 804 |
| Hipercargas aisladas con H_u | 46 998 | 38 509 | 47 674 |
| con masa de up a tres campos | 23 465 | 17 543 | 24 666 |
| sin cargas fraccionarias sueltas | 6 301 | 6 811 | 8 725 |
| un solo up pesado, k_Y ≤ 3,05 | 320 | 404 | 322 |
| D = 0 y todas las parejas extra con masa | 254 | 205 | 162 |
| **Prueba 1**: fuerzas con m_S = 10⁹ GeV | 2 | 13 | 5 |
| **Prueba 2**: paridad, top, sin U(1), Majorana | 10 | 34 | 15 |
| **Las dos** | **0** | **1** (A) | **1** (B) |

Qué es completo y qué no:

- La lista de desplazamientos es completa en las dos primeras redes. En la tercera lo es dentro de la restricción dicha.
- La búsqueda de hipercargas se corta en 591, 516 y 953 elecciones. Las soluciones con direcciones libres (25 175, 16 419 y 14 583) no se han estudiado.
- Las cuerdas de un solo up pesado con k_Y > 3,05 **no se han probado**: 1 282, 1 030 y 1 123.
- La prueba 2 se ha hecho en las cuerdas cuyas fuerzas se juntan con m_S = M_Z: 70, 131 y 105. Incluyen todas las que pasan la prueba 1.
- De cada cuerda se prueban como mucho 400 paridades distintas, las de más campos pares.

**Cargas fraccionarias.** Todas las cuerdas de la tabla tienen estados de carga eléctrica fraccionaria con carga oculta. Un grupo oculto debe confinarlos o deben pesar. No es un defecto por sí mismo, pero condiciona el vacío: por eso los grupos que confinan se mantienen enteros.

## 4. ¿Por qué un solo quark pesado?

En casi todas las cuerdas miradas las tres Q vienen 2 + 1. Dos forman un doblete: están en el mismo sector con las mismas cargas, porque el giro gira igual dos de los tres planos. La tercera viene de otro sector. El número de quarks pesados depende de dónde caen Q, u y el Higgs:

| Dónde están Q – u – H | Up pesados con un Higgs |
|---|---|
| doblete – doblete – solo | 2, de igual masa |
| doblete – solo – doblete | 1 |
| todos en sectores distintos (1, 2a, 3) | 1 |

Así que **no es una propiedad de M30, ni del giro**. Lo que es del giro es el reparto 2 + 1. El «uno pesado» es una regla de selección de cada cuerda. *Numérico: 45 cuerdas de N(A2¹²) con k_Y < 2,5 y muestras de 60 en cada una de las otras dos redes.* Hay excepciones: cuerdas con las tres Q en sectores distintos.

## 5. La simetría Z4R

La media vuelta que cambia W de signo existe si la parte K de la red izquierda lo permite. De 1 571 soluciones de N(D4⁶) con k_Y ≤ 3,05, 714 cumplen esa condición y 128 tienen la media vuelta completa. En las 128 el espectro es simétrico y las anomalías cuadran.

Solo **dos** tienen elementos con las clases buscadas (materia 1/4, Higgs 0, las demás parejas con masa de W). Son dos hipercargas del mismo desplazamiento, (17, 1, 22, 86, 82, 0), con k_Y = 3 y grupo oculto SU(4) × SU(3)² × SU(2):

- **Primera:** 1 536 elementos, y 768 admiten D = 0 con campos neutros bajo Z4R. En todos queda un U(1) sin romper y 9 parejas de carga fraccionaria sin masa. Las fuerzas fallan por 12,7 unidades en 1/α con m_S = M_Z, incluso con todas las masas libres.
- **Segunda:** 1 536 elementos, ninguno con D = 0.

En N(A2¹²) solo miré la media vuelta en las 14 finalistas de esa red: ninguna la tiene. En N(A5⁴D4) no la he mirado.

## 6. Las finalistas, con detalle

**A.** Es la de menos materia extra. Las matrices de masa de up, down y leptones llegan a rango completo por cargas, y los quarks se mezclan en un solo bloque. Dos avisos:

- El intercambio de las parejas d pares sigue abierto: QQd̄ aparece sin ningún valor y QLd con uno. Eso genera QQQL efectivo aunque el directo pida cuatro. El otro canal está casi cerrado: u e d̄ pide 7 valores y u d d pide 10.
- Los cuatro SU(2) que confinan se quedan sin materia ligera. Un SU(2) puro tiene número de Coxeter par y no fija el acoplo por sí solo. El SU(4) oculto queda roto en este vacío.

**B.** Tiene SU(5) oculto entero, que es compatible con Z4R (número impar), y bottom a tres campos. En contra: uude directo con un solo valor neutro, y el tau pide tres.

**C.** Es la única cuerda de las probadas que deja **SU(3) × SU(5) enteros**, con materia de índice 7 en el SU(5) y toda ella con masa permitida. `dilaton-target` pide 3·(5 − 3) = 6. Falla en las fuerzas. Otras dos cuerdas de N(D4⁶) tienen SU(3) × SU(4) enteros con índice suficiente, pero su m_S máximo es de 2·10⁶ y 2·10⁴ GeV.

**Libro de cuentas** (para las tres): elegidos, el desplazamiento, la hipercarga, la paridad y qué campos se encienden. Reproducidos, tres familias, un top pesado, y en A y B que las fuerzas se puedan juntar. En reserva, ninguna masa ni ángulo: no se ha calculado ningún número medido.

## 7. Correcciones

- La búsqueda antigua de hipercargas (`sixth-susy`) se corta en 6 000 pasos sin podar y **pierde soluciones**. Comparadas 25 cuerdas, en 2 la nueva encuentra más. En N(E6⁴) quedaron 949 desplazamientos cortados que convendría repetir con la nueva.
- R10189 (ninguna media vuelta con las clases de Z4R) vale para N(E6⁴), no para el giro 1/6 en general.
- El criterio «número de Coxeter ≤ 5» del encargo no ordena bien. Lo que ha separado las cuerdas son las fuerzas y el U(1) de más.

## 8. Límites

- Un lazo, sin umbrales de la cuerda, y una masa libre por cada pareja extra. «Se juntan» quiere decir error < 0,5 en 1/α. Con ese margen, el 10¹¹ de A es un borde, no un valor cómodo.
- D = 0 se comprueba sobre las cargas del toro. F = 0 no se ha tocado.
- Los órdenes son el **mínimo** entre todas las copias y con todos los campos pares encendidos. Un vacío concreto puede tener órdenes mayores. Que un término esté permitido no dice su tamaño.
- La condición de los dos grupos ocultos es *heurística*.

**Comprobaciones hechas:** desplazamientos al azar contra la lista (300 de 300, 300 de 300 y 200 de 200); espectros con dos programas (8 de 8 en cada red); hipercargas con dos programas (25 cuerdas: 23 iguales, en 2 el nuevo encuentra más); identidades gauge de los términos de tres campos en A, B y C (violación 0) y anomalías de Y por debajo de 10⁻⁷; control de las fuerzas con M32 (3,57, 4,95, 6,34 y 7,46, frente a 3,5, 4,9, 6,4 y 7,4 de su nota). `ruff` limpio. No he lanzado pytest ni Lean.

## 9. Siguiente paso

Decidir A en dos cuentas cortas, sin resolver el vacío:

1. ¿Hay un subconjunto de campos encendidos, con D = 0, que deje fuera QQd̄ o QLd y mantenga las tres parejas d con masa?
2. ¿Se puede dejar entero el SU(4) de A, con otra paridad de las 64 o encendiendo menos campos?

Si las dos fallan, pasar a B. En paralelo, y barato: en N(A5⁴D4), poner color y A2 quitado en otros sitios y buscar SU(3) × SU(5) con k_Y < 2,1. Eso es lo que le falta a C.

## 10. Registro propuesto

| ID | Estado | Título |
|---|---|---|
| R10280 | numerical | *Complete list of order-6 shifts of the 1/6 twist on N(A2^12)-A2 (195838) and N(D4^6)-A2 (152123), and of the hidden SU(5) part of N(A5^4 D4)-A2 (248655)* |
| R10281 | numerical | *Three families with k_Y at most 11/3, a Higgs and a cubic up mass on all three lattices; k_Y = 5/3 occurs on each* |
| R10282 | numerical | *In the sampled strings two of the three Q form a doublet of the two equal planes and the third sits in another sector* |
| R10283 | numerical | *One heavy up quark is a selection rule of each string, not of the 1/6 twist: doublet-doublet-single gives two equal masses* |
| R10284 | numerical | *Among one-heavy-up strings with k_Y below 3.05, 20 let the three forces meet at m_S = 1e9 GeV (one loop, no thresholds)* |
| R10285 | numerical | *59 of the same strings have a matter parity with cubic top, no extra U(1), all pairs massive and Majorana neutrinos allowed* |
| R10286 | numerical | *Exactly two strings, A on N(D4^6) and B on N(A5^4 D4), pass both tests* |
| R10287 | numerical | *String A: direct uude absent up to 14 neutral values in 45 of 54 combinations, QQQL from 4, but exchange of the even d pair is open* |
| R10288 | numerical | *String C keeps hidden SU(3) x SU(5) whole with matter index 7, but its forces need m_S below 1e7 GeV* |
| R10289 | numerical | *Two hypercharges of one shift of N(D4^6)-A2 have elements with the exact classes of Z4R* |
| R10290 | numerical | *Neither Z4R string is viable: one has no D = 0, the other keeps a U(1), nine massless pairs and forces that never meet* |
| R10291 | numerical | *The capped hypercharge search of sixth-susy misses solutions; pruning by k_Y finds more* |
| R10292 | heuristic | *No string of this list passes forces, no extra U(1) and the two-group dilaton condition together* |

R10293 a R10299 quedan libres. Datos: `data/sixth_lattices.json` (recuentos, 77 cuerdas que pasan al menos una prueba, las tres finalistas y las dos de Z4R). Programas: `scripts/sixth_lattices_*`.
