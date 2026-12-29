**Decisión del 4D que esta nota cambia:** M32 **no** pasa a ser la base de nuestro universo; queda en reserva. Fallan dos cosas de la cuerda, no de un vacío concreto: las tres fuerzas y una fuerza sin masa de más. Además, el orden de los filtros cambia: las fuerzas van antes de buscar vacío.

# M32-VACUUM: ¿sirve M32 como base?

> **Nota (integración 55, 29 de diciembre de 2026).** **Corregido (visto en [m34-base.md](m34-base.md)).** M32 tiene un U(1) anómalo: D = 0 pide ΣX p = −A/12, y los puntos de esta nota usan 0. **No cumplen D = 0**, así que sus masas, bottom/tau y el intercambio de parejas d hay que repetirlos (R10364 a R10366). Los tres conjuntos de campos sí admiten la condición buena. El veredicto no cambia: se apoya en las fuerzas (R10367) y en B − L (R10363).

> **Nota (integración 54, 29 de diciembre de 2026).** Registrado como R10360 a R10369. Repetidos `m32_checks.py` y `m32_forces.py`: mismos números, dato a dato. **Dos precisiones.** Las 888 paridades son todas las de la lista: vistas sobre los campos neutros son 30 patrones distintos, de los que 14 conservan el top a tres campos, y los 14 dejan una fuerza de más. En el mapa, M30 es candidata, no «viva». El rango medido de bottom/tau (0,59 a 0,77) es algo más ancho que el de `m30-couplings` (0,64 a 0,77) porque cada nota declara el suyo.

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs R10360 a R10379. Rama `opus-5.5-high/m32-vacuum`. Una sola persona autora, sin revisar. M32 = hija de M30 con un desplazamiento más de orden 3. Tiene k_Y = 7/3, sobra materia [1 Q, 0 u, 4 d, 4 e, 8 H] en parejas, y un sector oculto SU(3) × SU(4).

## 1. Resultado

**Primero, lo que falla.**

1. **Las fuerzas.** A un lazo y sin umbrales de la cuerda, las tres fuerzas de M32 solo se juntan si las supercompañeras pesan **m_S ≤ 8·10⁶ GeV**. Vale para cualquier reparto de masas de sus parejas extra. El sector oculto SU(3) × SU(4) pide un gravitino de 10⁹ a 5·10¹¹ GeV, y el protón pide m_S ≳ 10¹¹ GeV. No hay valor común.
2. **Una fuerza sin masa de más.** La paridad de materia usada es un trozo de B−L (bariones menos leptones). Los 70 campos neutros que se pueden encender tienen B−L = 0. Por eso B−L queda sin romper: hay un segundo «fotón», y los neutrinos no pueden tener masa de Majorana a ningún orden. Cambiar de paridad no lo arregla.
3. **El cociente bottom/tau.** Sale de 2,4 a 6. El medido, llevado a esa escala, está entre 0,59 y 0,77.

**Lo que funciona.** M32 da en la misma pareja de Higgs ligera un top, un bottom y un tau pesados, con D = 0 y el sector oculto entero. M30 no lo daba en sus vacíos guardados.

He parado antes del paso 4 del encargo, como pedía. **No he resuelto F = 0**, no he congelado coeficientes, y no he calculado condensados.

| Enunciado | Tipo | Estado |
|---|---|---|
| Cuerda, desplazamiento, hipercarga, paridad, campos encendidos | IMPUESTO | – |
| Todas las parejas extra pesan entre m_S y la escala de la cuerda | IMPUESTO | – |
| Espectro (324 de 324 campos) y términos de tres campos (268 de 268) | DEDUCIDO | *numerical*, dos programas |
| Fuerzas: m_S ≤ 8·10⁶ GeV | DEDUCIDO | *numerical*, un lazo sin umbrales |
| B−L sin romper con esta paridad; sin Majorana | DEDUCIDO | *numerical*, exacto por cargas |
| Toda paridad con top a tres campos deja al menos una fuerza U(1) de más | DEDUCIDO | *numerical*, las 888 paridades de la lista |
| Tres conjuntos con D = 0 y familia pesada completa | DEDUCIDO | *numerical*; F = 0 sin resolver |
| bottom/tau de 2,4 a 6 | DEDUCIDO en esos puntos | *numerical* |
| El protón pide m_S ≳ 10¹¹ GeV | DEDUCIDO con supuestos | *heuristic* |
| **Contraejemplo** a «menos materia extra es mejor»: M32 tiene poca y sus fuerzas admiten menos m_S que las de M30 | | *numerical* |

## 2. Las fuerzas

Notación: x = 1/α en la escala de la cuerda. T = ln(M_cuerda/m_S)/2π mide cuánto recorrido tienen las parejas extra. A₃ y A_Y son los valores de 1/α de color e hipercarga en la escala de la cuerda, contando solo el Modelo Estándar y sus supercompañeras.

El argumento corto tiene dos lados:

- **El color empuja x hacia arriba.** Cada pareja con color lo baja como mucho T. Con n_c = 2n_Q + n_u + n_d, queda x ≥ A₃ − n_c T. En M32, n_c = 6.
- **La hipercarga lo empuja hacia abajo:** x ≤ A_Y/k_Y. Un k_Y grande deja menos sitio.

Si m_S sube, T se acorta y el color ya no baja lo bastante. El menor n_c que admite cada k_Y es:

| k_Y | m_S = 3 TeV | 10⁹ GeV | 10¹¹ GeV | 5·10¹¹ GeV |
|---|---|---|---|---|
| 5/3 | 1,0 | 2,6 | 3,8 | 4,5 |
| 7/3 (M32) | 2,3 | 5,2 | 7,4 | 8,5 |
| 3 (M30) | 3,0 | 6,5 | 9,3 | 10,7 |
| 11/3 | 3,4 | 7,4 | 10,5 | 12,0 |

La tabla es una condición **necesaria**, no suficiente. A 10⁹ GeV M32 la cumple (6 > 5,2) y aun así falla, porque sus parejas d también gastan hipercarga. La cuenta completa, optimizando todas las masas, da:

| m_S (GeV) | 3·10³ | 10⁷ | 10⁸ | 10⁹ | 10¹⁰ | 10¹¹ | 5·10¹¹ |
|---|---|---|---|---|---|---|---|
| menor error en 1/α | 0 | 0,59 | 2,0 | 3,5 | 4,9 | 6,4 | 7,4 |

Pongo el límite en un error de 0,5. Los valores de 10¹⁰ y 5·10¹¹ coinciden con el programa anterior del repositorio (4,89 y 7,40). Un segundo programa corto, escrito aparte y con el error de la hipercarga dividido por k_Y, da la misma tendencia: 0,3 a 8·10⁶ y 2,5 a 10⁹ GeV.

Incluso con m_S = 3 TeV, la pareja Q extra debe pesar menos de 5·10¹¹ GeV. En los puntos con D = 0 pesa de 2,5·10¹⁶ a 1,5·10¹⁷ GeV, y el error sube a 12–16.

**La lista corta de `sixth-shifts`, con la misma cuenta.** Mayor m_S admitido, en GeV: M32, 8·10⁶; SU(5) × SU(4), 1,1·10⁶; SU(6), 6,5·10⁶; n.º 4, 1,2·10⁸; n.º 5, 3,8·10⁷; n.º 6 y 7, 9,5·10¹¹; n.º 8, 4·10⁹. M30 llega a 8,6·10¹¹, aunque a 10¹¹ solo con x de 1 a 4 y sus parejas Q cerca de m_S.

**Qué lo quitaría:** una hija con más parejas de color, o con k_Y cercano a 5/3. También unos umbrales de la cuerda de varias unidades en 1/α, que no he calculado.

## 3. La fuerza de más y los neutrinos

Que la paridad sea B−L tiene un lado bueno: prohíbe de forma exacta los términos udd y QLd, que destruirían el protón. El precio es el fallo 2. B−L no tiene anomalía (10⁻¹³), así que tampoco la rompe el mecanismo habitual de la cuerda.

Quedan tres neutrinos derechos netos con masas de Dirac desde un solo valor neutro. Su acoplo llega a 0,01–0,3 g. Eso da masas del orden del GeV, frente a los 0,05 eV medidos.

He mirado las 888 paridades de la lista (30 distintas sobre los campos neutros):

| Fuerzas U(1) sin romper | Parejas extra sin masa | Términos de top a tres campos | Cuántas de las 30 |
|---|---|---|---|
| 0 | 8 | **0** | 12 |
| 0 | 16 | **0** | 3 |
| 1 | 8 | 2 | 6 |
| 1 | 0 | 2 | 2 |
| 1 | 16 | 2 | 6 |
| 2 | 2 | 0 | 1 |

Las que rompen todo pierden el top a tres campos y dejan ocho o más parejas de carga eléctrica semientera sin masa.

**Qué lo quitaría:** romper B−L a escala intermedia encendiendo una pareja N(+1) + Ñ(−1). El campo 296 no reabre udd ni QLd, ni mezcla L con el H_u ligero, hasta cinco valores neutros. Pero los términos de Majorana de los N ligeros solo aparecen con los Ñ 85 y 86, que son pesados. Se arreglaría la fuerza de más, **no** los neutrinos.

## 4. La familia pesada

Hay tres conjuntos de campos: C y E (24 campos) y D (26). Los tres cumplen D = 0, no dejan ninguna ecuación F con un solo término hasta grado 5, y tienen tantas direcciones libres como ecuaciones F o más. Todas las parejas extra pueden tener masa. Eso hace **posible** F = 0; no lo demuestra.

| | D | C y E |
|---|---|---|
| y_top / g | 0,96 a 1,0 | 0,09 a 0,34 |
| y_bottom / g | 1,0 | ≈ 1 |
| y_tau / g | 0,17 a 0,33 | 0,22 a 0,41 |
| μ (masa del Higgs) | aparece con 5 valores: 9·10¹¹ a 8·10¹³ GeV | cero hasta 5 valores |
| Rango de la matriz up hasta 5 valores | 1 | 2 |
| Down de la segunda familia / g | 0,001 a 0,014 (los tres conjuntos) | ídem; el tercer down es cero |

**Por qué falla bottom/tau.** El Higgs H_d ligero es casi puro el campo 133, y el bottom sale de él con acoplo exactamente g. El tau necesita un valor neutro más. Su coeficiente exacto es λ = 12,51, o sea y_tau ≤ 0,317 g²·√ΣX, con X = 4π²α′|v|². Lo arreglaría un H_d con solo una parte pequeña del 133, mezclado con los campos 170 y 171. No he encontrado ese conjunto ni he demostrado que no exista.

**Términos de cuatro campos.** De los 117 con campos neutros, 108 tienen un valor finito y distinto de cero. Los otros 9 equivalen a redefinir un campo en un término de tres; no son información nueva.

## 5. El protón

- El término uude directo no aparece hasta cinco valores neutros en C, y aparece con cinco en D. QQQL no aparece hasta cinco en C ni en D. Son órdenes para los quarks ligeros de verdad.
- Domina el intercambio de las parejas d extra, que pesan de 2·10¹³ a 2·10¹⁶ GeV. Pide m_S ≥ 1,4·10¹¹ a 1,2·10¹² GeV en C y E. En D, de 10¹¹ a 6·10¹² GeV para las dos familias ligeras.
- Estado: *heuristic*. Los coeficientes de más de cuatro campos son sorteados.

## 6. Correcciones a `sixth-shifts`

- **«Balancín permitido»: no.** El término N N que se contó es N(+1)·N(−1), una masa de Dirac. Con B−L entera no hay balancín.
- **«Las fuerzas se juntan con 1/α de 1 a 13»:** solo con m_S igual a la masa del Z. Con m_S alto no se juntan.
- **El filtro del dilatón** se pasa por el contenido oculto, pero su ventana de gravitino choca con las fuerzas.
- **«uude desde dos valores neutros»** es una cota sobre todas las copias, no sobre los quarks ligeros.
- **Lista corta:** los n.º 1 a 5 no admiten m_S ≥ 10⁹ GeV; el n.º 8 llega a 4·10⁹.

## 7. Límites

- F = 0 sin resolver. Los puntos con D = 0 son sorteados: cuatro por conjunto, con el mayor X igual a 1 y a 0,3.
- Más allá de cuatro campos, los coeficientes son sorteados componente a componente y no respetan las relaciones de los grupos ocultos. Los tamaños de esos términos son solo órdenes de magnitud.
- Que un orden esté permitido es necesario, no suficiente, para que el término exista.
- Fuerzas a un lazo, sin umbrales, con todas las parejas por encima de m_S y las supercompañeras a una sola masa.
- La conclusión sobre paridades vale para las 888 de la lista, no para toda simetría posible.
- No he mirado mezcla de quarks ni m_c/m_t con coeficientes congelados.

## 8. Números elegidos, reproducidos y reservados

- **Elegidos:** la cuerda, el desplazamiento, la hipercarga, la paridad, los campos encendidos, los puntos con D = 0 y g = 1,3.
- **Reproducidos:** ninguno medido. Que y_top/g salga cerca de 1 en D es consecuencia de haber **pedido** un top a tres campos.
- **Reservados** (no usados para elegir): fuerzas, **fallan**; neutrinos, **fallan**; m_c/m_t, mezcla y uude con coeficientes congelados, sin comprobar. bottom/tau tampoco se usó, y **falla**.

## 9. Registro propuesto

- R10360 (*numerical*) Independent engine reproduces the 324 massless fields, the 268 cubic terms and k_Y = 7/3 of M32.
- R10361 (*numerical*) Of the 117 neutral quartic terms of M32, 108 are finite and non-zero; the other 9 are field redefinitions of a cubic.
- R10362 (*numerical*) The chosen matter parity of M32 lies in an anomaly-free U(1) of B−L that every even neutral field preserves; no Majorana mass at any order.
- R10363 (*numerical*) Every one of the 888 listed parities of M32 with a cubic top leaves at least one extra massless U(1).
- R10364 (*numerical*) Three sets of fields in M32 with D = 0 and top, bottom and tau in one light Higgs pair; F = 0 not solved.
- R10365 (*numerical*) At those points y_b = g and b/tau = 2.4 to 6, against 0.59 to 0.77 measured.
- R10366 (*heuristic*) Exchange of the extra d pairs of M32 asks for m_S of at least about 1e11 GeV.
- R10367 (*numerical*) The three forces of M32 meet only for m_S up to 8e6 GeV, whatever the masses of its extra pairs (one loop, no thresholds).
- R10368 (*numerical*) Colour and hypercharge alone give a least number of extra coloured pairs for each k_Y and m_S.
- R10369 (*numerical*) Largest m_S allowed by the forces for the short list of sixth-shifts.

R10370 a R10379 quedan libres.

**Estados del mapa.** M32: de candidata a **en reserva**. M30: sigue **viva**, con el aviso de que a m_S alto pide x de 1 a 4. Lista corta n.º 1 a 5 y 8: **en reserva** para m_S alto. N.º 6 y 7: vivos solo en cuanto a fuerzas.

## 10. Siguiente paso

Antes de abrir otro vacío, pasar dos filtros baratos a las listas de `sixth-lattices` y `sixth-shifts`:

1. **Fuerzas:** la cuenta completa del apartado 2 para m_S de 10⁹ a 5·10¹¹ GeV, usando la tabla de n_c como primer corte.
2. **Fuerza de más:** exigir una paridad con top a tres campos cuyos campos neutros rompan todos los U(1) sobrantes, B−L incluido.

Solo la cuerda que pase los dos merece resolver D = F = 0.

## 11. Programas

En `agents/opus-5.5-high/scripts`: `m32_engine.py`, `m32_checks.py` (paso 0), `m32_orders.py`, `m32_sets.py` (conjuntos), `m32_physics.py` (puntos y masas), `m32_forces.py` (fuerzas). Datos en `data/m32_checks.json`, `m32_points.json` y `m32_forces.json`. En `m30_values.py`, que no es mío, `Values.__init__` admite ahora un argumento opcional `v` para pasar el desplazamiento; sin él hace lo mismo que antes. El segundo programa de fuerzas del apartado 2 fue una comprobación de usar y tirar; no está guardado.
