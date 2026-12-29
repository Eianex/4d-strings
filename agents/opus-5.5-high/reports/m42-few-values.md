**Decisión del 4D que esta nota cambia:** cuál de M43 y M45 se puede construir con pocos números elegidos. **M43 sí admite conjuntos con una sola escala libre, pero todavía no juntan las fuerzas** (fallan por 1,76; el límite es 0,5). M45 solo tiene un caso, con cuatro escalas, y rompe el SU(4) oculto. M42 cae además por otro motivo: con materia de paridad exacta le queda siempre una fuerza U(1) de más.

# Pocos valores: M42 como prueba del método, M43 y M45

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs propuestos R10642 a R10648 (R10649 a R10659 libres). Rama `opus-5.5-high/m42-few-values`, con `m43-proton` incorporada. **Cerrado antes de tiempo por orden de la coordinación:** el apartado 6 dice qué quedó a medias. Un autor, sin revisión.

**Palabras.** «Valor» = campo neutro encendido. X = tamaño al cuadrado de un valor. «Escalas libres» = valores menos cargas independientes: los tamaños que D = 0 no fija. «Término solo» = una ecuación F con un único término, que no se puede cancelar. «Error» = lo que se separan las tres fuerzas, en 1/α; pasa si es menor que 0,5.

## 1. Resultado, con lo que falla primero

1. **M42 y M41 no rompen el último U(1).** Lo daban por roto R10545 y R10546, porque solo se comprobó una parte de D = 0. *Numérico para las cargas; el paso final es un argumento de teoría de grupos.* Va en el apartado 3.
2. **Los 18 conjuntos ajustados de M43 guardados en `m43_proton.json` tienen el mismo defecto de comprobación:** en todos hay parejas de componentes de un mismo multiplete oculto encendidas a la vez. En el conjunto final lo he mirado a mano y D ≠ 0. *Numérico.* Se puede evitar: los conjuntos nuevos de M43 no lo tienen.
3. **M43 con pocas escalas no pasa las fuerzas.** Con una sola escala libre el error es 1,76 con factor 3 y 0,34 con factor 10. El protón sí cumple. *Numérico; búsqueda parada pronto.*
4. **El verdadero mínimo de M43 con fuerzas y protón queda sin decidir.** Las 7 escalas de `m43-proton` siguen siendo lo menos encontrado que pasa, pero falta ver si ese conjunto cumple D = 0 entero.

Lo que sale bien: **el método funciona**. Baja M43 de 7 a 1 escala libre sin perder D = 0, sin U(1) de más y con masa permitida por las cargas para todas las parejas.

| Enunciado | Tipo | Contraejemplo que lo tumbaría |
|---|---|---|
| Cuerda, hipercarga, paridad; X entre 0,01 y 6; W hasta tres campos salvo que se diga | IMPUESTO | – |
| Dos componentes de un multiplete que difieren en una raíz no se encienden a la vez | IMPUESTO | una cancelación entre dos multipletes; solo contada en M42 |
| M42 y M41: queda un U(1) con cualquier conjunto par | DEDUCIDO | un campo neutro par con carga, fuera de los cuartetos: no hay |
| M43 con SO(8) entero: mínimo de 1 escala libre | DEDUCIDO | un conjunto con 0 |
| M45: un solo caso, con 4 escalas | DEDUCIDO | un caso mal agrupado como repetido |

## 2. El método, en tres pasos

1. **D = 0 dibuja una figura.** Los tamaños X son positivos y cumplen ecuaciones lineales, así que forman un poliedro.
2. **Las escalas libres son la dimensión de la cara donde está el conjunto.** Una esquina tiene 0, una arista 1, una cara plana 2. Buscar pocos valores es buscar caras pequeñas.
3. **En una esquina todo queda fijado.** Con cargas independientes, cada masa tiene como mucho un término, y F = 0 se comprueba a todos los órdenes con una cuenta finita.

Hay dos programas. Uno recorre todas las esquinas y aristas (completo; sirve para M42). Otro minimiza el número de valores con programación entera (M43 y M45); el resolutor demuestra cada óptimo.

## 3. M42, prueba del método

**Por qué queda un U(1).**

1. D = 0 tiene una parte por cargas y otra que mezcla componentes de un mismo multiplete. Los informes anteriores miraban solo la primera.
2. El último U(1) de M42 y M41 solo lo sienten los cuartetos del SU(4) oculto. En cada paridad hay dos cuartetos y dos anticuartetos pares.
3. Con dos y dos, lo único que se puede formar neutro bajo SU(4) es cuarteto × anticuarteto. Un producto de cuatro cuartetos distintos exigiría cuatro.
4. Los dos cuartetos tienen la misma carga y los anticuartetos la opuesta. Todo producto permitido tiene carga cero, así que nada par rompe ese U(1).
5. Ese U(1) prohíbe la masa de Majorana de los neutrinos: (L H_u)² tiene carga 67, en las unidades en que un cuarteto tiene 16,75.

Encender además cuartetos impares sí lo rompe, pero pierde la paridad de materia.

**Cuántos valores hacen falta en M42**, aceptando ese U(1) y con SU(4) y SU(5) enteros. Lista completa de caras hasta dimensión 3:

| Escalas libres | Qué pasa |
|---|---|
| 0 | Imposible: hay seis esquinas, con 9 valores o menos, y todas dejan otro U(1) |
| 1, con cargas sin mezcla | Siempre queda un término F solo |
| 1, con mezcla cancelada entre dos multipletes | Cuatro conjuntos de 12 valores; una ecuación F con dos términos fija la escala que queda (W hasta cinco campos) |
| 2 | Doce conjuntos de 12 valores, W hasta cinco campos |

**¿Obliga la relación 1 + k_Y = T_em/T₃?** Sin decidir. En los seis conjuntos que he pasado por las fuerzas (13 valores, 2 escalas) el error con factor 3 va de 0,75 a 1,26 con gauginos a 3 TeV y de 1,58 a 2,13 a 10⁶ GeV. **La masa de gauginos que pide la relación para k_Y = 67/45, 10⁶ GeV, sale peor.** Los seis dejan 5 o 6 parejas sin masa a ningún orden, así que no son una prueba limpia. No he evaluado T_em/T₃ en ellos.

## 4. M43

**Mínimo de escalas libres**, con D = 0 entero, ningún U(1) y ningún término F solo:

| Grupos ocultos enteros | W hasta tres campos | W hasta cuatro campos |
|---|---|---|
| SO(8) | **1** (14 valores) | 1 (15 valores) |
| el primer SU(3) | 4 | ninguno |
| el primer SU(3) y SO(8) | 7 | ninguno |
| el segundo SU(3) | ninguno | sin mirar |
| nada pedido | sin terminar | sin mirar |

*Numérico*; cada óptimo lo demuestra el resolutor. Los cortes suponen que no queda entero ningún grupo mayor que el pedido.

**Fuerzas y protón** (m_S = 10¹⁰ GeV, gauginos y higgsinos a 3 TeV, SO(8) entero, W hasta tres campos):

| Escalas libres | Valores | Error con factor 1 / 3 / 10 | Protón |
|---|---|---|---|
| 1 | 15 | 3,91 / 1,76 / 0,34 | cumple |
| 2 | 16 | 3,91 / 1,76 / 0,34 | cumple |
| 3 | 17 | 3,99 / 1,87 / 0,44 | cumple |

Más escalas no ayudaron en estos primeros conjuntos. Cambiar valores de uno en uno, 381 intentos, tampoco.

**El conjunto de una escala** (campo: X): 40: 2 · 78: 0,645 · 85: 1 · 121: 0,645 · 172: 1 · 175: 5,645 · 188: 2 · 211: 4,645 · 229: 3,645 · 238: 3 · 289: 4 · 314: 0,645 · 315: 2 · 334: 5 · 335: 2. Todos los tamaños salen de uno solo. Ninguna ecuación F tiene términos de tres campos. Deja el SO(8) entero. Los dos quarks up iguales siguen ahí: no hay término que los separe (a·b ≈ 0).

## 5. M45

Las cargas y clases salen de los 968 elementos de simetría. Dan 484 conjuntos de campos; con todo encendido, 197 cumplen D = 0 con X ≤ 6 sin U(1) de más. Los he reducido a 57 casos, contando también los que dejan entero un SU(3) o el SU(4).

- **Solo uno tiene solución:** 19 valores, 15 cargas independientes, **4 escalas libres**. Dos ecuaciones F, con 2 y 3 términos, fijarían dos de ellas.
- **Con un SU(3) o el SU(4) enteros no hay ninguna.** Siempre queda un término F de tres campos solo, o un U(1).
- Esto refuerza R10484: en M45, D = 0 y F = 0 no conviven con el grupo que debía romper la supersimetría.

Vale para W hasta tres campos. No he calculado fuerzas ni masas con ese conjunto.

## 6. Sin decidir

1. Mínimo de M43 que cumple fuerzas (factor 3) y protón: entre 1 y 7. El 7 no tiene comprobado D = 0 entero.
2. M43 sin pedir ningún grupo oculto entero.
3. Si T_em/T₃ obliga en el conjunto de una escala de M43.
4. Fuerzas de M45 con sus 19 valores.

## 7. Cuentas

| | M43, conjunto de una escala | M45, caso único |
|---|---|---|
| **Elegido** | qué 15 campos se encienden; 1 escala; m_S; gauginos y higgsinos a 3 TeV | qué 19 campos; 4 escalas, 2 tras F |
| **Reproducido** | nada: las fuerzas fallan. El límite del protón se cumple | nada |
| **Reservado** | masas de quarks, leptones y neutrinos | lo mismo |

**Primera cantidad que falla:** en M42, los neutrinos; en M43, las tres fuerzas y charm = top; en M45, la rotura de la supersimetría.

## 8. Correcciones

- **R10545 y R10546:** «sin U(1) sobrante» y «tres neutrinos de Majorana» valen solo para D = 0 por cargas. Con D = 0 entero no se cumplen.
- **R10584 y el conjunto final de `m43-proton`:** falta la parte de D = 0 que mezcla componentes. En el final las dos mezclas valen 23,9 y 4,1 (producto de X) y no se cancelan.
- **R10482 (M45, 39 valores):** no se comprobó ni esa parte ni los términos F solos.
- El encargo pedía «top cúbico» en M42. No lo tiene: su top necesita un valor delante.

## 9. Límites

- X como mucho 6. Masas por orden de magnitud y coeficientes 1. A una pareja sin término de hasta cinco valores se le da la mayor masa que permiten sus cargas: es un máximo, no la existencia del término.
- En M45, los casos con los mismos productos de cargas y el mismo número de términos se cuentan como uno.
- No se ha resuelto F = 0: **no hay vacío**.
- `ruff` limpio. Sin pytest ni Lean. Ninguna prueba independiente del argumento del apartado 3.

## 10. Registro propuesto

| ID | Estado | Título |
|---|---|---|
| R10642 | numerical | In M41 and M42 no matter-parity-even values with D = 0 for every hidden generator break the last U(1), so Majorana neutrino masses are forbidden |
| R10643 | numerical | M42 has no D = 0 set with independent charges that leaves only that U(1); its smallest sets without a lonely F term up to five fields have 12 values and one or two free scales |
| R10644 | numerical | All 18 stored tuned sets of M43 have two components of one hidden multiplet on together; in the final set the non-abelian D term is not zero |
| R10645 | numerical | M43 with its hidden SO(8) whole has D = 0 sets with one free scale, no U(1) left and no lonely cubic F term, and none with zero |
| R10646 | numerical | The best M43 set found with one free scale meets the proton bounds and misses the forces by 1.76 (factor 3) at m_S = 1e10 GeV with gauginos at 3 TeV |
| R10647 | numerical | M45 has one case with D = 0, no U(1) left and no lonely cubic F term: 19 values, four free scales, hidden SU(4) broken |
| R10648 | numerical | In M45 no such set keeps an SU(3) of the hidden SU(4) whole |

## 11. Siguiente paso, si se retoma

Seguir `few_values_swap.py` con 2 a 6 escalas libres y SO(8) entero, y pasar el conjunto de 7 escalas por la comprobación de D = 0. Cualquier conjunto de valores futuro debe pasar esa comprobación antes de contar U(1).

Programas: `few_values.py` (esquinas y aristas), `few_values_faces.py`, `few_values_m42_test.py`, `few_values_ilp.py`, `few_values_m43_ilp.py`, `few_values_m43.py`, `few_values_swap.py`, `few_values_m45_data.py`, `few_values_m45.py`. Datos: `data/few_values.json`. `few_values_m43_ilp.py` es la versión limpia del programa que dio la tabla del apartado 4; no la he vuelto a ejecutar.
