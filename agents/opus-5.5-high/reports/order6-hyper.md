# Orden 6: por qué k_Y = 17/3, y si las fuerzas lo permiten

`opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs R8720 a R8739, solo propuestas. Continúa [order6.md](order6.md) y [triangle.md](triangle.md). Un autor, sin revisar.

## Resultado

@@RESULT@@

## 1. De dónde sale 17/3

**La idea.** En el Modelo Estándar la carga eléctrica es entera en todo lo que no tiene color, y vale 2/3 o −1/3 en los quarks. La combinación «carga eléctrica menos la parte de color» es entera en todos los campos. Se escribe con un vector λ del espacio de 16 dimensiones de E₈ × E₈:

λ = Y + (peso débil) − (peso de color), y la carga de un estado p es λ·p.

**Paso 1: cuándo son enteras todas las cargas.** Tienen que serlo en todos los estados de la cuerda, también en los muy pesados. Eso pasa exactamente cuando

- λ es un vector de la red E₈ × E₈, y
- λ·P es múltiplo de N para cada giro y cada línea P (en unidades de 1/N).

*Simbólico. La red es su propia dual; de ahí sale la equivalencia.*

**Paso 2: la norma.** Las tres partes de λ son perpendiculares. Con k_Y = 2 Y² (Q con Y = 1/6),

λ² = k_Y/2 + 1/2 + 2/3, es decir **k_Y = 2λ² − 7/3**.

En E₈ × E₈ toda norma es par. Solo quedan estos valores:

| λ² | 2 | 4 | 6 | 8 |
|---|---|---|---|---|
| k_Y | 5/3 | **17/3** | 29/3 | 41/3 |

**Paso 3: por qué no 5/3.** Un vector de norma 2 es una raíz. Por el paso 1 ningún giro ni línea la elimina. Es un bosón con color y carga débil, del tipo de SU(5), y ningún vev neutro lo hace pesado. Por tanto: **sin cargas fraccionarias y sin ese bosón, k_Y es al menos 17/3.** *Simbólico.*

La primera parte es conocida: la relación entre niveles y cargas fraccionarias es de Schellekens (Phys. Lett. B 237 (1990) 363), que cito a través de la revisión de Dienes, [hep-th/9602045](https://arxiv.org/abs/hep-th/9602045), abierta.

**Paso 4: qué tiene que ver la protección.** Las anomalías ligan la clase de la masa del Higgs (μ) con la del superpotencial (t). Con tres familias, y λ² = L entero:

(3L − 5) μ = (3L − 2) t, módulo N

| simetría | qué da |
|---|---|
| W → −W (N = 4, t = 2) | si L es par, **μ prohibido siempre**. Si L es impar, μ no es neutro o no hay solución |
| orden 3 | μ y W tienen la misma clase siempre: el orden 3 no protege, para ninguna k_Y |
| L = 4 (17/3), t de orden 2ᵃ3ᵇ | μ neutro solo si t tiene orden 1 o 2 |

*Simbólico; el programa lo comprueba sumando campo a campo sobre todas las elecciones de clases.* La segunda ecuación de la anomalía, la que compara fuerza débil y color, no contiene k_Y.

**Respuesta a la pregunta.** La protección no fuerza por sí sola k_Y = 17/3. Lo que lo fuerza son las cargas enteras más la ausencia del bosón. Al revés sí hay un regalo: **las cargas enteras hacen que W → −W prohíba μ sin pedir nada más.**

**Corrección a R8573.** Ahí aparece k_Y = 3. Eso da λ² = 8/3, que no es entero: esos modelos tienen cargas fraccionarias.

## 2. Las fuerzas con k_Y = 17/3, a un bucle

Generalizo las seis desigualdades de [triangle.md](triangle.md). Cada tipo de pareja extra mueve dos combinaciones que no dependen de la intensidad de la cuerda:

| k_Y = 17/3 | Q | u | d | L | e |
|---|---|---|---|---|---|
| combinación con U(1) | @@K@@ |
| débil − color | @@L@@ |

El error es la mayor diferencia en 1/α, con los valores medidos como referencia (8,5, 29,6 y 59,0 en la masa del Z).

| parejas permitidas | error mínimo, 17/3 | error mínimo, 5/3 |
|---|---|---|
| ninguna | 18,3 | 3,4 |
| todas las que se quiera de u, d, L, e | 5,3 (5,1 a 1 TeV; 5,9 a 100 TeV) | 2,7 |
| con alguna de Q | **0** | **0** |

**Hace falta una pareja extra de Q, y ligera.** Es una condición necesaria y suficiente en el programa lineal, con masas libres:

- Con una pareja de Q: masa cerca del TeV en la solución con más margen, y 1/α de la cuerda por debajo de 3,4.
- Con dos: cerca de 2·10⁸ GeV, y 1/α por debajo de unos 5.
- Además hacen falta varias parejas de d hacia 10¹³–10¹⁵ GeV.
- Eso es α ≈ 0,2–0,3 en la cuerda. Un bucle ya no es fiable ahí.

**Prueba extra: ¿salen solas esas masas?** Para cada pareja calculo el menor grado del superpotencial que le puede dar masa. Es una cuenta exacta con las reglas de selección, sin coeficientes. En @@NQ3@@ de los 15 casos con Q extra, esa Q toma masa ya a grado 3: lo natural es que sea pesada. La excepción es el modelo 434·747, donde la espera el grado 15.

Si todos los vevs tienen el mismo tamaño y los coeficientes son 1, **el error es de unos 18 en los 15 casos**. No mejora nada respecto a no tener parejas, porque las muchas parejas de L y e empujan al revés. *Heurístico.* Para cerrar las fuerzas hay que elegir vevs muy distintos entre sí.

## 3. Color y fuerza débil en E₈ distintos

@@SPLIT@@

## 4. Las búsquedas que estaban cortadas

El enunciado del punto 1 cambia el problema. Buscar cargas enteras es buscar vectores de la red, que es una lista finita. Para el resto escribí un árbol que recorre todas las hipercargas dentro de los U(1). **No se cortó en ningún espectro.**

@@CUT@@

## 5. Cuenta de F = 0, grado a grado

Solo cuento. No busco vacío ni uso coeficientes. Cada estado neutro de clase 2 da una ecuación, que empieza en el menor grado que permiten las reglas. Las incógnitas son los estados encendidos, menos los generadores rotos, más tres formas de los planos.

@@F@@

Que falten ecuaciones no prueba que haya solución. No he mirado si un subgrupo de ecuaciones tiene menos incógnitas que las que necesita.

## Impuesto y deducido

| | |
|---|---|
| **Impuesto** | D = 4, E₈ × E₈ perturbativa, orden del giro, número y lugar de las líneas, supersimetría, nivel 1 de color y fuerza débil, tres familias exactas, familias Q en los tres puntos, top a primer orden |
| **Elegido** | qué modelo, qué hipercarga de la lista, el elemento gauge de la media vuelta, qué estados se encienden, las masas de las parejas |
| **Deducido** | la lista de valores de k_Y; que 5/3 sin cargas fraccionarias trae el bosón; μ prohibido por W → −W; que hace falta una Q extra |
| **Medidas reproducidas** | ninguna |

## Límites

@@LIMITS@@

## Correcciones a informes anteriores

- **R8590**: decía nueve modelos vivos. Son más. Su límite ya avisaba de que la búsqueda estaba cortada.
- **R8573**: los casos con k_Y = 3 tienen cargas fraccionarias.
- `order6_z36_end.py` leía un archivo temporal al importarse y rompía las pruebas. Ahora solo lo lee al ejecutarse.

## Títulos propuestos

@@TITLES@@

## Siguiente paso exacto

@@NEXT@@

## Cómo repetirlo

Prueba dirigida `scripts/order6hyper_test.py`: cinco pruebas, unos segundos, con `-o addopts=`. Pasan. No corrí nada más, salvo `ruff`.

| programa | qué hace |
|---|---|
| `order6hyper_statement.py` | punto 1 |
| `order6hyper_forces.py`, `order6hyper_pairs.py` | fuerzas; grado de masa de cada pareja |
| `order6hyper_lattice.py` | todas las hipercargas con cargas enteras |
| `order6hyper_tree.cpp`, `order6hyper_tree.py` | todas las hipercargas en los U(1) |
| `order6hyper_judge.py`, `order6hyper_class.py` | top, D = 0, clases, masas de lo que sobra |
| `order6hyper_split.py`, `_split_top.py`, `_split_judge.py` | color y débil en E₈ distintos |
| `order6hyper_z36.py`, `order6hyper_z6ii.py` | las listas cortadas de Z₃×Z₆ y Z₆-II |
| `order6hyper_live.py`, `order6hyper_fcount.py` | modelos vivos; cuenta de F = 0 |

Datos: `data/order6hyper_live.json`, `_forces.json`, `_fcount.json`, `_pairs.json`, `_counts.json`. Los programas leen los resúmenes de la tarea order6 en `/tmp/order6`, que rehacen los programas `order6_z33_*.py`.
