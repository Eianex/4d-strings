**Decisión del 4D que esta nota cambia:** M48 y M49 dejan de ser candidatas a universo. El laboratorio de la ley pasa a ser otra cuerda de la misma lista, la **fila 271**: cargas enteras, k_Y / k₂ = 5/3, tres familias netas, solo SU(3) × SU(2) × U(1) y un quark up pesado a primer orden.

# CORE-15: qué cuerda sirve de laboratorio de la ley (R10980–R10999 propuestos)

> **Nota del 30 de diciembre de 2026, integración 76.** El punto con F de tres campos se ha releído mirando el salto entre tamaños: 12 fuerzas, como decía (`core-point51`). R10981, R10984 y R10985 usan el mismo corte de 10⁻⁷ y no se han releído (R12668).

`opus-5.5-high` (Opus 5.6), 29-12-2026. Rama `opus-5.5-high/core-level2`, sobre `core-families`. Un autor, sin revisar. Nivel de árbol, con supersimetría, en el punto E6. No se calcula ninguna masa. La ampliación del punto 4 responde a una pregunta de Astra.

## 1. La página corta

Todas estas cuerdas llevan el elemento común g = exp(2πiY), de orden 2 × 3, en dos bloques E8, y un segundo elemento h, de orden 3. Se añade una exigencia en cada paso.

1. **Tres familias con cargas enteras y k_Y / k₂ = 5/3.** De las 441 cuerdas quedan 174.
2. **Además, campos ligeros que unan las dos copias del color y las dos de la fuerza débil.** Quedan 36.
3. **Además, que esos campos se puedan encender sin coste (D = 0 para todo el grupo).** Quedan 30. En las 30 hay además lecturas con F = 0 en los términos de tres campos.
4. **Además, un término de masa para un quark up con tres campos.** Quedan 4 filas, con el mismo grupo y los mismos campos. Las represento por la fila 271.

**Qué tiene la 271.** Al encender campos neutros quedan 12 bosones de fuerza: 8 + 3 + 1, los conocidos. No sobra ningún grupo oculto. Si dos valores se dejan en cero, un quark up y un quark down tienen masa a primer orden.

**Qué le falta.** El sector de g, contando sus productos con h, empieza en −1/2 y no en −1/6. Sobran muchas parejas de quarks y leptones. Y h sigue elegido a mano.

| Enunciado sobre la fila 271 | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha, giro (1/6, 1/6, 1/3), tres bloques a la izquierda, g en dos de ellos | IMPUESTO | – |
| h de orden 3, y cuál | IMPUESTO: uno entre 441 | – |
| Qué factores son color y fuerza débil | IMPUESTO | – |
| Dos valores a cero, para conservar el u del término | IMPUESTO | – |
| Tres familias netas, cargas enteras, k_Y / k₂ = 5/3 | DEDUCIDO, dado h y la lectura | numerical |
| D = 0 completo y F = 0 a orden cúbico con solo SU(3) × SU(2) × U(1)_Y | DEDUCIDO | numerical |
| Una masa up y una down a primer orden | DEDUCIDO, dados los dos ceros | numerical |
| **Primer fallo como laboratorio:** los tres vacíos −1/6, −1/3, −1/2 | **FALLA**: −1/2, −1/3, −1/2 | numerical |
| **Primer fallo como universo:** las parejas de más que quedan ligeras | **FALLA** a primer orden | numerical |

*Falsación:* un término de cuatro o más campos que impida F = 0 en todo punto con esos dos ceros.

**Para la ley 26 → 10 → 4.** El elemento de los cuatro términos es compatible con las fuerzas conocidas, su proporción 5/3 y un quark pesado en una sola cuerda. No la obliga. Lo que decide es h, y no he encontrado una razón para él.

## 2. M48: k_Y = 17/3 no llega a las fuerzas medidas

Uso inversos de los acoplos: a₃, a₂ y a_Y. En la escala de la cuerda valen k₃·a, k₂·a y k_Y·a. La cuenta se hace con una sola combinación, C = a_Y − (2/3)·a₃ − a₂.

1. **Lo medido.** C vale 63 a la energía del Z. Baja con la energía y es cero a 2,1 × 10¹⁶ GeV. Es la unificación habitual con supercompañeras ligeras. A 4 × 10¹⁷ GeV, la escala usual de una cuerda heterótica débil, C = −5,7.
2. **Lo que pide M48.** C = 17/3 − 2/3 − 1 = 4 veces a. Es positivo.
3. **Lo que hace cada pareja de más** sobre C, por cada ln(M/m) / 2π:

| Pareja | Cambio de C |
|---|---|
| d, o doblete L | 0 |
| u, o e | −2 |
| Q | **+4** |
| Otras cargas enteras posibles a nivel 1 | negativo |
| Octete de color, o triplete débil (solo a nivel 2) | +2 |

M48 no tiene parejas Q y a nivel 1 no hay octetes ni tripletes. Por tanto C no puede subir. El reparto de escalas no importa. **La estimación del coordinador queda confirmada.** Si los gauginos pesan más, C baja aún más.

**Condición general** *(symbolic, a un bucle)*. A nivel 1, con cargas enteras y sin parejas Q de más, a cualquier escala M por encima de 2 × 10¹⁶ GeV sale k_Y por debajo de 5/3. Pero las cargas enteras sin SU(5) piden k_Y ≥ 17/3 (R10823). Las dos cosas no caben juntas.

**Hipótesis:** acoplo débil, sin correcciones de umbral, compañeras de cada familia juntas, supercompañeras no mucho más ligeras que lo supuesto. Con una escala de cuerda baja sí habría solución: por ejemplo 10¹⁰ GeV con a = 6,9. No es la relación de la cuerda heterótica débil. Con parejas Q harían falta logaritmos que sumen 40 y otros 51 en parejas d.

**Lo bueno de M48.** Faltaba comprobar F = 0. En sus lecturas 2 + 1 **hay puntos con D = 0 para el grupo completo y F = 0 a orden cúbico**, y en uno quedan exactamente los 12 bosones de fuerza conocidos *(numerical)*. Se conserva como ejemplo de 2 + 1.

## 3. M49: la lectura publicada no se puede encender

**Corrección a `core-families` 5.3.** Allí se comprobó D = 0 solo para las cargas conmutantes. Con el grupo completo falla, y el motivo cabe en tres pasos.

1. Las dos copias de la fuerza débil solo se unen con campos que llevan también índice de un SU(3) oculto, el número 4.
2. D = 0 en ese SU(3) pide tres vectores iguales y perpendiculares, o ninguno.
3. Los campos neutros solo dan dos vectores. Luego valen cero, y las copias no se unen.

El primer paso es una lista de estados; el resto es álgebra. El programa lo confirma: la violación no baja de 0,08.

**Orden de la primera masa up en esa lectura.** Serían tres valores: H Q u · (color) · (débil) · (oculto). Por orden las tres familias son iguales. Pero la matriz es (vector de Q) × (vector de u), así que solo una familia tendría masa: **rango uno**. Es la forma que se buscaba, y se pierde porque uno de los tres valores no puede existir. Sin él no hay término hasta orden 8, el máximo mirado.

**Las otras lecturas de M49.** Hay diez clases con campos que unen las copias. Dos cumplen D = 0 y una también F = 0. En esa, las tres familias son un triplete de un SU(3) oculto que ningún campo neutro permitido por D = 0 rompe. Las tres tendrían la **misma masa**, y la down aparece a primer orden y la up no antes de tres valores. No describe nuestro mundo.

## 4. Las 441

| Condición, añadida paso a paso | Cuerdas | Clases de lectura |
|---|---:|---:|
| Tres familias netas, cargas enteras, niveles (2, 2, 10/3) | 174 | – |
| Campos ligeros que unen las dos copias de color y de débil | 36 | 124 |
| D = 0 para el grupo completo | 30 | 50 |
| F = 0 a orden cúbico | 30 | 46 |
| Término H Q u de tres campos | **4** | **4** |

Sin exigir D = 0 hay diez cuerdas con término H Q u. De las seis que caen, cuatro no tienen ningún punto con D = 0, por su U(1) anómala. Las otras dos (410 y 413) sí lo tienen, pero no uniendo el color. Son las que tienen los tres vacíos −1/6, −1/3 y −1/2: **el patrón completo y el up pesado coinciden en los campos, pero no en un punto con D = 0**.

Un «no» de D o F aquí es un mínimo distinto de cero desde varios comienzos. No es una demostración.

### La fila 271

h = diag(1, ω, ω, ω, ω, ω²) en los dos bloques y el elemento de E6 que deja SU(6) × U(1), con fase 1/3. Grupo SU(6) × SU(4)² × SU(3)² × SU(2)² × U(1)⁵, con una U(1) anómala. Son 358 campos quirales.

**Quién es quién entre los Q.** Hay 8 Q y 5 espejos. A primer orden pesan cuatro parejas.

| Q que queda ligero | Sector | Masa up |
|---|---|---|
| uno solo | 0 | **a primer orden**, con u y H del sector 3 |
| una pareja con cargas iguales | 2 | uno a orden 1, otro sin término hasta orden 6 |
| una pareja Q con su espejo | 1, con espejos de los sectores 1 y 2 | materia de más |

Si la pareja de más recibe masa, las tres familias son otra vez **una sola y dos iguales**. Los órdenes son reglas de selección para esos campos y no incluyen todas las mezclas.

**Los dos ceros.** El u del término pesado también puede emparejarse con dos espejos, mediante los valores 229 y 52. Con ambos a cero sigue habiendo D = 0, F = 0 cúbico y solo las fuerzas conocidas. La cuerda tiene un segundo término igual con Q y u intercambiados; se conserva apagando 235 y 49.

**Lo que queda ligero a primer orden** en el punto hallado con el primer par de ceros:

| | Q | u | d | e | L y Higgs |
|---|---:|---:|---:|---:|---:|
| Parejas de más | 5 | 5 | 10 | 8 | 12 |
| Pesadas a primer orden | 4 | 3 | 4 | 1 | 1 |
| Quedan | 1 | 2 | 6 | 7 | 11 |

Otros puntos dan algo más de masa: como mucho 4, 4, 7, 3 y 3, con cálculo genérico. De esas once parejas de dobletes una debe ser el Higgs.

**Octetes y tripletes** (pregunta del coordinador). Hay un octete de color y tres tripletes débiles.

- El **octete** lo absorben los bosones de fuerza que se hacen pesados al unir las dos copias. No queda ninguno.
- **Un triplete** corre la misma suerte. Los otros **dos no reciben masa a primer orden**.
- Esos dos ayudan. Suben C, que es lo que falta a 4 × 10¹⁷ GeV. Con los dos a unos 6 × 10¹³ GeV y parejas d intermedias, las tres fuerzas casan a un bucle con a₃ = a₂ = 18 y a_Y = 30. Es un ejemplo con masas elegidas, no una predicción. Cada pareja u o e ligera lo empeora.

## 5. ¿Qué obliga a h?

**La clase de h en cada E8.** g² deja E6 × SU(3) y su norma mínima es 2/3.

| | Clase de h en los dos E8 | ¿Es la de g² o su inverso? | Coste 1/3 en las tres piezas | Tres vacíos | Un E6 intacto |
|---|---|---|---|---|---|
| M48 | SU(9); E6 × SU(3) | no; sí | no | sí | no |
| M49 | E6 × SU(3) en ambos | **sí; sí** | **sí** | no | no |
| Fila 271 | SU(9) en ambos | no; no | no: 4/9 en las tres | no | no |

**Recuento de los filtros de Astra:** coincide con el suyo. 45 filas con coste 1/3 en las tres piezas, 17 con los tres vacíos además, y 4 con un E6 intacto. De esas cuatro, `core-families` da tres familias diagonales comunes exactamente en 060+330 y en 006+303.

**Qué queda elegido cuando h es otra copia de g².** La orientación respecto a g. En un bloque hay cinco: 060, 006, 330, 033 y 303. Las dos primeras no están giradas: 060 es el inverso de g² y 006 es g². Las otras tres sí. Con los dos bloques y la fase son las 45 filas, que se reducen a **18 firmas distintas** de grupo, materia neta, vacíos y lectura común. Es un mínimo de clases distintas; no he probado equivalencias.

**¿Coinciden esas orientaciones con k_Y / k₂ = 5/3 y un up a primer orden?** De las 45, 40 tienen tres familias con la proporción 5/3 y 26 además campos que unen las copias. El término H Q u aparece **en ninguna** de esas 26.

**Razón estructural: no la encuentro.** h es IMPUESTO, uno de 441.

- El intercambio de bloques invierte el signo del número neto. Prohíbe algunos h, pero no pide ninguno.
- R2455–R2456 hablan de g y de los dobletes de Higgs. No fijan un segundo elemento.
- El coste 1/3 selecciona pocas filas, pero deja fuera M48 y la 271. En la 271 el coste también es igual en las tres piezas, 4/9. «Coste igual» solo no decide.

## 6. Límites

- F = 0 solo con términos de tres campos. Falta orden cuatro y superior, y no hay vacío estable.
- D y F se resuelven en precisión doble. La violación relativa es del orden de 10⁻³². No uso esos puntos para dar masas.
- Los signos cúbicos son exactos y respetan todo el grupo: E_raíz W = 0 hasta 10⁻¹⁴. No doy tamaños.
- Solo W² = 4, niveles (2, 2, 10/3) y h de las 441. Las lecturas sin campos que unan las copias no se han seguido.
- Las cuatro filas (271, 274, 310, 313) tienen los mismos datos. No he probado que sean la misma cuerda. Resolví los dos ceros solo en la 271.
- Protón, neutrinos, dobletes ligeros y masas: sin mirar.

## 7. Comprobaciones hechas

Desde `agents/opus-5.5-high/scripts`, con `PYTHONPATH=.:../../../src`:

- `core_level2_running.py`: sección 2, un segundo.
- `core_level2_scan.py SCAN.pkl`: las 441, unos 40 minutos. El archivo intermedio no se guarda; el resumen está en `data/core_level2_scan.json`.
- `core_level2_vacuum.py SCAN.pkl VAC.pkl`: D y F en las 124 clases, unos minutos.
- `core_level2_m48_m49.py SCAN.pkl`: secciones 2 y 3.
- `core_level2_best.py ../data/core_level2_best.json`: la fila 271.
- `core_level2_h.py`: sección 5.
- `ruff` limpio en los archivos nuevos. No he corrido pytest ni Lean.

## 8. Entradas propuestas para el registro

| ID | Título | Estado |
|---|---|---|
| R10980 | At level 1 with whole charges only extra quark doublet pairs raise a_Y − (2/3)a₃ − a₂; without them k_Y = 17/3 cannot meet the measured couplings above 2 × 10¹⁶ GeV (one loop, no thresholds) | symbolic |
| R10981 | M48 has points with D = 0 for the whole gauge group and F = 0 at cubic order that leave only SU(3) × SU(2) × U(1)_Y | numerical |
| R10982 | In the published reading of M49 the fields that join the weak copies vanish at D = 0, because they give two vectors of a hidden SU(3) and three are needed; corrects R10831 | symbolic, from a numerical list of states |
| R10983 | In that reading the first up mass term has three neutral values and rank one; without the weak joiners there is none up to order 8 | numerical |
| R10984 | The one reading of M49 with D = 0 and F = 0 at cubic order keeps a hidden SU(3) that makes the three families equal | numerical |
| R10985 | Of the 441 strings, 174 have three net families at levels (2, 2, 10/3), 36 have light joiners, 30 allow D = 0 and also cubic F = 0, and 4 also a cubic H Q u term | numerical |
| R10986 | Row 271 reaches SU(3) × SU(2) × U(1)_Y with D = 0 and cubic F = 0, one up and one down first-order mass when two values are zero | numerical |
| R10987 | In row 271 the colour octet and one weak triplet are eaten; two triplets stay massless at first order | numerical |
| R10988 | The two strings with a cubic H Q u term and left vacua −1/6, −1/3, −1/2 have no point with D = 0 that joins the colour copies | numerical |
| R10989 | h is in the class of g² in both E8 in M49, in one in M48 and in none in row 271; the filters of Astra leave 45, 17 and 4 rows | numerical |

R10990 a R10999 quedan libres.

## 9. Siguiente paso exacto

En la fila 271, con los valores 229 y 52 a cero: listar los términos de cuatro campos neutros y ver si F = 0 sobrevive. Después, contar qué parejas u, e y dobletes siguen ligeras a ese orden.

## 10. Estado para el mapa

- Fila 271 (g con h, red de niveles 2, 2, 10/3): **candidato**. Grupo exacto y up a primer orden; sobran parejas y falta el vacío −1/6.
- M48 «dos y una»: **apartado** como universo por k_Y = 17/3; queda como ejemplo de 2 + 1.
- M49 «dos copias»: **apartado**. La lectura publicada no cumple D = 0.

## Nota al integrar (29 de diciembre, integración 63)

- M51 pasa a **en reserva** (`core-m51`): el último Higgs ligero no toca al up y el protón no está protegido (R11147, R11148).
- El punto con F = 0 vale solo a orden cúbico; con términos de cuatro campos hacen falta otros (R11143).
- Se retira el fallo «vacíos distintos de los de la ley»: una de sus madres los tiene (R11243).
