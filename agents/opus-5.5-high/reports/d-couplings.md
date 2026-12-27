# ¿Cuánto se acoplan las parejas d pesadas? El protón contra las fuerzas en M15

Tarea `d-couplings`, `opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs propuestos R8680 a R8694; solo propuestas. Continúa [triangle.md](triangle.md), [m15-physics.md](m15-physics.md) y [relations-3.md](relations-3.md).

# Resultado

**1. Dos correcciones primero.**

* **Los siete puntos guardados de M15 quedan por debajo del límite de p → νK⁺, no seis de siete** (corrige R8625). El programa medía cada acoplo con una potencia de 2,5 de menos: usaba para tres campos cargados la regla pensada para las masas. Las amplitudes salían 6,25 veces pequeñas y las vidas 39 veces largas. El punto que se salvaba (cero 3) baja de 1,5·10³³ a 3,7·10³¹ años, y a 1,0·10³² con los tamaños exactos. El límite es 5,9·10³³. La cota de 12 TeV de R8626 usa ese mismo programa y hay que rehacerla.
* **El nombre M9 se ha usado para dos contenidos distintos.** M9 es A2875013B181:0:2 (torsión 2, con octeto). El contenido que `m15-physics` llama M9 es A2875013B181 a secas (torsión 1, sin octeto). Aquí el segundo se llama siempre A2875013B181.

**2. La hipótesis de la ventana falla en M15.** La ventana (masa media de las d entre 1,6·10¹² y 4·10¹⁴ GeV) suponía acoplos del tamaño de las masas de los quarks. En M15 el cociente exacto entre un acoplo de una d pesada y la Yukawa con la que comparte un campo es **1, en los seis casos que hay**. Pero es el cociente con la entrada de la matriz, que es de orden uno, no con la masa del quark ligero. Un ejemplo: el acoplo T93–u–d vale 0,89 g_st, unas 66 veces la Yukawa del quark extraño.

**3. Aun así, M15 no queda excluido: se cambia una condición por otra más precisa.** Solo dos de las cinco parejas d peligrosas llegan a los quarks y leptones ligeros con un solo vev. A las otras tres les hacen falta 6 o más. Entonces no hay que pesar la media, sino dos parejas:

    T93 ≳ 4·10¹⁴ GeV        T̄92 ≳ 1,3·10¹⁵ GeV        (con los vevs v7, v8, v26, v37, v42 en 0,05)

Las otras cuatro pueden bajar a unos 7·10¹³ GeV (10⁻⁴ M_s), pero no mucho más. Con eso las fuerzas cierran con compañeras a 10 TeV; a 3 TeV faltan 0,33 unidades de 1/α. En cuatro de los siete puntos guardados el intercambio de T93 ya pasa por sí solo. Fallan por otra cosa: T107 pesa allí entre 10⁸ y 10¹³ GeV y se mezcla con T93.

**4. Las dos primeras familias sí pueden colocarse en campos sin ningún acoplo cúbico a las d pesadas,** en M15 y por enteros. Basta con que la tercera familia ocupe los campos adecuados.

**5. El contenido más seguro por estructura, entre los que pueden cerrar las fuerzas, es A2875013B181.** Ninguna d pesada puede acoplarse a la vez a QL y ud: el canal de p → νK⁺ por intercambio de d **no existe a ningún grado**. El otro canal pide al menos 7 vevs. Tiene una simetría Z3 que además prohíbe la dimensión 5, y sus fuerzas podían cerrar (R8627). Lo que le falta es un vacío: 16 arranques anteriores no dieron ninguno.

| pregunta | respuesta | estado |
|---|---|---|
| ¿cociente fijo entre acoplo de d y Yukawa? | sí entre términos que comparten un campo: 1 en M15; entre 2^(−1/3) y 2^(1/3) en los 14 contenidos | *symbolic* (reglas de selección) y *numerical* (tamaños, 10⁻⁶) |
| ¿son los acoplos del tamaño de las masas? | no en general; el de T93 es de orden uno | *numerical* para el tamaño; *heuristic* para qué quark es cuál |
| ¿se pueden esconder las dos primeras familias? | sí al orden cúbico, dejando fuera 4 campos | *symbolic* |
| ¿sigue abierta la ventana de M15? | sí, con T93 y T̄92 pesadas y T107 no demasiado ligera | *heuristic* |
| ¿dónde está mejor el protón? | A2875013B181, luego 9099763C47ED | grados: *symbolic*; orden: *heuristic* |

## 1. Los cúbicos de M15

M15 = 3D9BBDB6B447, contenido de A2³ con patrón {Q}. Una **T** es una d pesada con la carga que deja escribir Q L T̄ y u d T. Una **T̄** es una anti-d que deja escribir QQ y ue. El tamaño de un cúbico es W = g_st C φ₁φ₂φ₃ con C = 2^(−n/6): un número exacto, sin sorteo.

| papel | cúbico | C |
|---|---|---|
| Yukawa de los u | Q38 u27 H95 | 2^(−1/6) = 0,891 |
| Yukawa de los d | Q64 d97 L3 | 2^(−1/2) = 0,707 |
| Yukawa de los d | Q25 d39 L96 | 0,891 |
| Yukawa de los leptones | L84 e78 L96 | 1 |
| T con QL | Q64 L23 T107 | 0,707 |
| T con ud | u27 d39 T93 | 0,891 |
| T̄ con QQ | Q25 Q38 T̄92 | 0,891 |
| T̄ con ue | u83 e78 T̄91 | 1 |

(L3 y L96 hacen de H_d.) Las reglas de selección admiten 36, 36, 18 y 42 productos para los cuatro tipos de acoplo de las d. Solo uno de cada tipo existe al orden cúbico: **los demás se anulan exactamente**. Es igual en los 18 caracteres de la simetría.

**Ningún acoplo de una d es el mismo invariante que una Yukawa.** Por simetría sola, pues, el cociente no estaría fijado. Lo fijan los tamaños exactos, y hay algo más:

> **Campo compartido, misma textura.** Si f·g·H y f·g′·T son cúbicos permitidos con el mismo f, las cargas de g·H y de g′·T coinciden. Entonces, poniendo cualquier otra familia en el sitio de f, las dos entradas se rellenan con los mismos productos de vevs, a todos los grados. (*Symbolic.*)

M15 tiene seis parejas así. En las seis C es la misma, y los grados mínimos coinciden para todas las familias. En los cuárticos la coincidencia sigue en los cuatro casos que se pueden comparar: mismo vev y mismo tamaño (por ejemplo Q25 u43 H95 v8 y Q25 L45 T93 v8, los dos 0,794 g_st²Λ). En los 14 contenidos hay 187 parejas con un campo en común: 112 con cociente 1, y las demás entre 2^(−1/3) y 2^(1/3).

**Precisión.** El exponente n sale de un programa, y el tamaño se compara con la tabla de cúbicos con signo de `relations-4`, de otro programa: 25 de 25 a 10⁻⁶. Los doce cuárticos usados, a 10⁻⁵.

## 2. Lo que vale para cualquier vacío

Sea Y la matriz de masas, w un quark ligero (un autovector) e y su Yukawa. Para cualquier entrada Y_if:

    |w_f| ≤ ( y + suma de las otras entradas de la fila i ) / |Y_if|

Es álgebra: la fila i de Y·w = y·q. En palabras: **si un campo f tiene una Yukawa cúbica grande, el quark ligero apenas vive en f**, salvo que otra entrada de su fila la compense. Como el acoplo de f a la d pesada tiene el mismo tamaño que esa Yukawa, el acoplo efectivo queda por debajo de y más el resto de la fila, dividido por la parte del Higgs ligero en esa entrada. (*Symbolic.*)

Este escudo protege a la d pesada solo si la entrada pertenece a la tercera familia. Si no, la Yukawa grande tiene que quedar rebajada por el Higgs, y el acoplo de la d no tiene esa rebaja.

**Eso pasa en M15 con T93.** El Higgs H_d ligero es una mezcla de L3 y L96. El quark b sale de Q64 d97 L3 y el extraño de Q25 d39 L96. La Yukawa del extraño es pequeña solo si L96 pesa poco en la mezcla. T93 u27 d39 no contiene L96, así que se queda en 0,89 g_st. El cociente es

    λ(T93) / y_s = 1/|parte L96 de H_d| = √(1 + 2^(2/3) (y_b/y_s)²) ≈ 1,26 · y_b/y_s ≈ 66

El 2^(2/3) es exacto. Qué campo es qué quark depende del vacío. He tomado los términos de menor grado (t = Q64 u83 H16 v9, b = Q64 d97 L3), que además dan una mezcla CKM pequeña. En los tres ceros guardados el campo d39 es sobre todo el quark d, no el extraño (99 % de T93–u–d); entonces el cociente es aún mayor. Esta elección tiene un coste: la Yukawa del b sería de orden uno, o sea tan β grande. *Heuristic.*

## 3. Esconder las dos primeras familias

Con tres familias se elige qué campos quedan ligeros. ¿Puede alguna elección evitar los cuatro cúbicos de la tabla?

* Sí. Hay seis conjuntos mínimos de cuatro campos que, si pertenecen a la tercera familia o son pesados, dejan a las dos primeras sin cúbicos. Uno es {L23, Q25, d39, e78}.
* Las tres Q tienen algún cúbico con una d, así que esconder una Q depende siempre de otro campo.
* Para cerrar los dos canales del protón (sin quitar todos los acoplos) bastan dos campos: 13 maneras. Entre ellas {Q64, u83}, justo las del top de menor grado.

La siguiente pregunta es cuántos vevs hacen falta después. Con la tercera familia en {Q64, u83, d97}, contando también su mezcla con las ligeras:

| d pesada | canal | vevs mínimos |
|---|---|---|
| T93 | QL–ud: p → νK⁺, e⁺π⁰ | **1** (v8) |
| T107, T34 | el mismo | 6, 7 |
| T̄92 | QQ–ue: p → e⁺π⁰ | **1** (v7, v26, v37 o v42) |
| T̄91 | el mismo | 8 |

Los grados son cotas inferiores exactas: el término puede ser más pequeño, nunca aparecer antes.

## 4. La ventana de M15 con los números exactos

Acoplo común en x = 8, g_st = 1,25. La masa mínima crece como la raíz del producto de acoplos: 2,3·10¹⁵ GeV para νK⁺ y 3,2·10¹⁵ GeV para e⁺π⁰ con producto 1.

* **T93:** producto ≈ 3,1 · v8 · θ. θ es la mezcla que mete el quark que falta (d o s), como mucho unas 0,22. Con v8 = 0,05 sale 4,2·10¹⁴ GeV; con v8 = 0,018, 2,5·10¹⁴ GeV.
* **T̄92:** producto ≈ 3,1 · v, sin mezcla que ayude. Con v = 0,05 sale 1,3·10¹⁵ GeV.

Fallo mínimo de las fuerzas a un lazo, en unidades de 1/α (unas décimas es aceptable):

| T93 y T̄92 | las otras cuatro d, mínimo | 3 TeV | 10 TeV |
|---|---|---|---|
| ≥ 6·10⁻⁴ M_s | 10⁻³ M_s | 1,7 | 1,2 |
| ≥ 2·10⁻³ M_s | 10⁻⁴ M_s | 0,34 | **0** |
| ≥ 10⁻² M_s | 10⁻⁴ M_s | 0,41 | **0,003** |
| ≥ 10⁻² M_s | 10⁻⁵ M_s | 0 | 0 |
| las cinco peligrosas a M_s (cuenta anterior) | 10⁻⁴ M_s | 3,0 | 2,9 |

**La tensión era sobre todo un efecto de contar como peligrosas a tres parejas que casi no se acoplan.**

¿Pueden pesar esas dos? T̄92 tiene un término de masa cúbico (d15 T̄92 v57). T93 no: su primera masa es cuártica, 0,707 g_st²Λ v20 v24, y pide **v20·v24 ≳ 2,5·10⁻⁴**. En los siete puntos guardados, los tres ceros están en el borde (2,3, 2,4 y 4,7, en unidades de 10⁻⁴) y los cuatro movidos quedan por debajo. La cifra vale para x = 8; el orden de magnitud es lo que cuenta.

**Los siete puntos guardados, corregidos** (mediana de 9 sorteos, años, p → νK⁺; límite 5,9·10³³):

| punto | publicado | potencia corregida | con tamaños exactos |
|---|---|---|---|
| cero 1 | 4,3·10³⁰ | 1,1·10²⁹ | 5,7·10²⁹ |
| cero 2 | 2,9·10³⁰ | 7,4·10²⁸ | 3,6·10²⁹ |
| cero 3 | 1,5·10³³ | 3,7·10³¹ | 1,0·10³² |
| movido 1 | 1,6·10²⁴ | 4,1·10²² | 1·10²² |
| movido 2 | 8,4·10³¹ | 2,2·10³⁰ | 2,2·10³⁰ |
| movido 3 | 7,1·10²⁰ | 1,8·10¹⁹ | 5,3·10¹⁹ |
| movido 4 | 1,4·10²² | 3,5·10²⁰ | 1,2·10²¹ |

Los sorteos quedan solo en términos de más de un vev. El mismo canal da p → e⁺π⁰ también por debajo de su límite (2,4·10³⁴) en los siete. El canal de T̄ aguanta en todos.

**Qué pareja mata cada punto.** La amplitud es una suma sobre dos T: una se acopla a QL, la otra a ud, y las une la matriz de masas. Dividida por la permitida (tiene que quedar por debajo de 1; mediana de 5 sorteos):

| punto | masa de T93 (GeV) | masa de T107 (GeV) | solo T93 | T107 con QL, T93 con ud | solo T107 | todo |
|---|---|---|---|---|---|---|
| cero 1 | 4·10¹⁴ | 3·10⁸ | **0,6** | 210 | 17 | 230 |
| cero 2 | 4·10¹⁴ | 2·10⁸ | **0,5** | 460 | 58 | 440 |
| cero 3 | 1·10¹⁵ | 1·10¹³ | **0,3** | 6 | 4 | 8 |
| movido 1 | 1·10¹⁴ | 1·10¹⁰ | 54 | 10⁴ | 7·10⁵ | 8·10⁵ |
| movido 2 | 4·10¹⁴ | 2·10¹² | **0,8** | 10 | 41 | 79 |
| movido 3 | 5·10¹¹ | 2·10⁹ | 10⁷ | 3·10⁴ | 5·10⁴ | 10⁷ |
| movido 4 | 6·10¹¹ | 2·10⁹ | 2·10⁶ | 4·10⁴ | 7·10⁴ | 2·10⁶ |

(«Masa» es aquí 1/√[(M M†)⁻¹] en la entrada de ese campo.) Los tres ceros y el movido 2 cumplen la condición de T93, y eso apoya la estimación de arriba. Lo que falla es la tercera condición, que no estaba escrita: **T107 y T34 no pueden ser muchísimo más ligeras**, porque T93 toma prestada su masa pequeña. Manteniendo acoplos y mezclas, a esos cuatro puntos les bastaría T107 por encima de unos 3·10¹³ GeV. Eso cabe en la ventana, que las quiere hacia 7·10¹³.

## 5. Los demás contenidos

Vevs mínimos en cada canal. «Con todo» = cualquier campo de familia puede ser ligero, vale para todo vacío. «Tercera fuera» = la tercera familia ocupa los términos de menor grado, contando su mezcla.

**Con la simetría Z3** (la dimensión 5 está prohibida):

| orden | contenido | QL–ud, con todo → tercera fuera | QQ–ue | comentario |
|---|---|---|---|---|
| 1 | **A2875013B181** | **no existe** | 7 → ≥ 7 | sin νK⁺ por intercambio de d a ningún grado |
| 2 | 9099763C47ED | 1 → 7 | 4 → 5 | |
| 3 | M16 | 0 → 3 | 2 → 6 | una sola T y una sola T̄ |
| 4 | D5399B351EE1 | 6 → 8 | 2 → 2 | |
| 5 | M15 | 1 → 1 | 1 → 1 | solo dos parejas actúan |
| 6 | 774B35277CC6 | 1 → 1 (12 de 13 caracteres) | 1 → 1 | |
| 7 | 1AC4FB002B50 | 0 → 0, o 1 → 1 | 5 → 6, o 1 → 1 | |
| – | 2F95BE78E13E | 6 → 12 | **0 → 0** | νK⁺ el mejor, e⁺π⁰ abierto con acoplo de orden uno |

(Si las dos puntas están en T distintas unidas por la matriz de masas, 9099763C47ED baja de 7 a 5.) De los seis con margen que pedía el encargo, el mejor es 9099763C47ED. A2875013B181 no estaba en esa lista.

**Con octeto y Q.** No tienen esa Z3; llevan paridad de materia u otras. La paridad de materia deja pasar la dimensión 5, mucho más peligrosa, así que van aparte:

| contenido | intercambio de d | aviso |
|---|---|---|
| M11 | **prohibido a todo grado** con trialidad bariónica (76 caracteres) y con B+L−2Y (58) | con paridad de materia (205), abierto. No he mirado si algún vacío suyo da el espectro ligero |
| M2 | ninguna T en 12 de 40 caracteres; en los otros 28, sin cúbicos y al menos 2 vevs | en esos 12, el término directo Q49 Q50 Q78 L85 está permitido **sin ningún vev**: dimensión 5 |
| M3 | el mejor carácter, 6 y 7 vevs | dimensión 5 permitida |
| M7 | ocho clases con cúbicos en los dos canales; con la tercera fuera, de 2 a 4 | dimensión 5 permitida |
| M9 | QL–ud abierto al orden cúbico en 25 de 41; con la tercera fuera, 3 | dimensión 5 permitida |
| M1 | los dos canales abiertos al orden cúbico en los 183 | el peor de la lista |

El caso de M2 enseña una cosa: quitar las parejas d peligrosas no basta. Al quitarlas, el mismo operador puede venir directo de la escala de cuerdas.

## 6. Límites

* **Grados:** son cotas inferiores por reglas de selección. No dicen que el término exista ni cuánto vale. Solo están calculados los cúbicos de los 14 contenidos y los cuárticos de M15.
* **Mezcla entre d pesadas.** Una T ligera puede contener algo de T93. La condición exacta es sobre [(M M†)⁻¹] en la entrada de T93, no sobre un valor propio. En los puntos guardados esa mezcla domina cuando T107 es muy ligera; en la tabla de fuerzas he supuesto que con T107 en 10⁻⁴ M_s ya no lo hace, lo que solo comprueba la extrapolación del último párrafo de la sección 4.
* **Qué campo es cada quark** es la elección de menor grado, no un cálculo de vacío. La alternativa con H_d ≈ L96 da m_b/m_τ = 2^(−1/6) en la escala de cuerdas, pero deja el top a tres vevs o rompe la mezcla con el b.
* **Vidas:** un factor de unas pocas unidades en la masa de la d. Sin evolución de los acoplos ni factores del potencial K. No incluye el intercambio de los bosones X.
* **M11:** para los caracteres con paridad de materia solo hay cúbicos, no grados. El programa falló en ese contenido al final; el error está corregido, pero no lo he repetido porque no cambia la fila.
* El tamaño del término QQQL de M2 no está calculado.
* **Elegido:** la tercera familia, x = 8, los vevs de ejemplo. **Calculado:** cúbicos, cuárticos, grados y localización. **Reproducido de la naturaleza:** nada nuevo.
* Un autor, sin revisar.

## 7. Siguiente paso exacto

1. **A2875013B181:** buscar un vacío con la Z3 intacta. Es el único contenido con las tres cosas a favor (sin νK⁺ por d, sin dimensión 5, fuerzas que pueden cerrar). Los 16 arranques anteriores eran a grado 7 con un conjunto de 49 vevs. Primero, por enteros, hallar conjuntos más pequeños.
2. **M15:** pedir en la búsqueda v20·v24 ≥ 2,5·10⁻⁴, v57 ≥ 2·10⁻³ y v7, v8, v26, v37, v42 ≤ 0,05, y **T107 y T34 por encima de 3·10¹³ GeV**. Hay una salida concreta: T107 tiene un término de masa cuártico con la anti-d 21, de tamaño 0,71 g_st²Λ v90 v111. En los tres ceros v111 ya vale entre 0,025 y 0,05, y **v90 está apagado**. Bastaría v90 ≳ 10⁻³. Falta ver si el vacío lo permite; no lo he intentado porque el encargo excluye buscar vacíos.
3. **Corregir** `largest` (m13_point.py) donde se use con tres campos cargados, y rehacer R8625 y R8626.

## Títulos propuestos para el registro

* R8680 (numerical): *Exact cubic list of M15: one cubic of each triplet type among 36, 36, 18 and 42 products, sizes 2^(-n/6)*
* R8681 (symbolic): *Two allowed cubics that share a field have the same texture in that field at every degree*
* R8682 (numerical): *In M15 the six pairs of a triplet coupling and a Yukawa with a common field have size ratio exactly one; in 14 contents the ratio lies between 2^(-1/3) and 2^(1/3)*
* R8683 (symbolic): *A light state is suppressed in a field with a large Yukawa entry by its own Yukawa plus the rest of the row*
* R8684 (heuristic): *In M15 the coupling of T93 to u and d is of order one, about 66 times the strange Yukawa, for the lowest-degree third family*
* R8685 (symbolic): *In M15 the first two families can avoid every cubic to a heavy d; four fields must be left out, six ways*
* R8686 (symbolic): *With the lowest-degree third family only two of the five dangerous d pairs of M15 reach light matter below six vevs*
* R8687 (heuristic, one loop): *The window of M15 needs T93 above about 4e14 GeV and T92 above 1.3e15 GeV; the forces then close at 10 TeV with the other four d pairs near 1e-4 of the string scale*
* R8688 (numerical, drawn coefficients above one vev): *All seven stored points of M15 lie below the limit on p to nu K+; corrects R8625*
* R8689 (symbolic): *In A2875013B181 with the order 3 symmetry no heavy d couples to both QL and ud at any degree, and the QQ-ue channel needs at least seven vevs*
* R8690 (symbolic): *Least number of vevs in the exchange of a heavy d for eight contents with the order 3 symmetry*
* R8691 (symbolic): *Baryon triality and B+L-2Y in M11 forbid the exchange of a heavy d at every degree*
* R8692 (symbolic): *Twelve characters of M2 have no dangerous d pair, but the selection rules allow a direct QQQL quartic without vevs*
* R8693 (symbolic): *Matter parity contents M1, M3, M7, M9: cubics and least vevs of the triplet exchange*
* R8694 (numerical, drawn coefficients above one vev): *At four of the seven stored points of M15 the exchange of T93 alone passes; the failure comes from T107 near or below 1e13 GeV, through its mixing with T93*
* R8695 a R8699: libres.

## Archivos

Prueba dirigida, desde `agents/opus-5.5-high/scripts`: `python d_couplings_test.py`. Pasa en 10 segundos: cúbicos contra la tabla con signo, cuárticos, texturas, cota, contenidos y fuerzas. No repite las vidas del protón ni los grados de todos los contenidos.

* [d_couplings.py](../scripts/d_couplings.py): cúbicos, localización y grados. [d_couplings_m15.py](../scripts/d_couplings_m15.py): cuárticos y vidas. [d_couplings_pieces.py](../scripts/d_couplings_pieces.py): qué pareja domina. [d_couplings_test.py](../scripts/d_couplings_test.py).
* Datos: [cúbicos](../data/d_couplings_terms.json), [M15](../data/d_couplings_m15.json), [grados](../data/d_couplings_table.json), [contenidos con octeto](../data/d_couplings_parity.json), [vidas](../data/d_couplings_points.json), [reparto](../data/d_couplings_pieces.json).

Los límites experimentales son los que abrieron `m15-physics` y `triangle`; aquí no se ha abierto ninguna referencia nueva.

## Línea del mapa

Acoplos de las parejas d pesadas: **condición más precisa**. En M15 el acoplo peligroso es de orden uno, no del tamaño de las masas, pero solo dos parejas de cinco actúan directamente (T107 no puede ser muy ligera); A2875013B181 no tiene el canal νK⁺ a ningún grado.
