# Orden 6: por qué k_Y = 17/3, y qué exige eso de las fuerzas

> **Nota (integración 35, 28 de diciembre de 2026).** (1) Registrado como R8720 a R8733. (2) **El punto 1 no es nuevo en esta línea:** la fórmula k_Y = 2λ² − 7/3, la escalera 5/3, 17/3, 29/3… y el bosón de tipo SU(5) con 5/3 ya estaban en R2061 (18 de diciembre) y R720. Lo que se añade es la condición sobre giros y líneas y el enlace con W → −W (R8722). (3) «μ prohibido siempre» supone cargas enteras, tres familias exactas, anomalía universal, una clase por tipo de materia y que la simetría W → −W exista. (4) La lista guardada tiene 38 opciones en 33 espectros; las cinco halladas después, en otros tres, solo están contadas.

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R8720 a R8739, solo propuestas. Continúa [order6.md](order6.md) y [triangle.md](triangle.md). Un autor, sin revisar.

## La relación, en una tabla

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumbaría** | **¿Buscado?** |
|---|---|---|---|
| Red E₈ × E₈; color y fuerza débil de nivel 1; toda carga eléctrica entera, también en estados pesados | k_Y solo puede ser 5/3, 17/3, 29/3, 41/3… | una hipercarga con todas las cargas enteras y otra k_Y | Sí, en las 6882 hipercargas de Z₃×Z₃. Ninguno |
| Lo anterior y ningún bosón de tipo SU(5) | k_Y ≥ 17/3 | 5/3 con cargas enteras y sin bosón | Es demostración; además buscado. Ninguno |
| Cargas enteras, tres familias, anomalía universal | W → −W prohíbe **siempre** la masa del Higgs (μ) | un caso con cargas enteras y μ permitido | Sí, todas las clases a mano. Ninguno |
| Solo protección, sin pedir cargas enteras | **no** fuerza 17/3 | protección con otra k_Y | Sí, y **existe**: 9 casos (5/3, 11/3, 14/3). Ninguno llega a un vacío limpio |
| k_Y ≥ 5/3, un bucle, supersimetría desde 1 TeV o más | hace falta una pareja extra de Q ligera, y más ligera cuanto mayor es k_Y | parejas extra solo de u, d, L, e que unan las fuerzas | Es demostración; el programa lineal coincide |

En todas las filas están impuestas D = 4 y el orden de los giros. **Nada de esto explica por qué hay cuatro dimensiones.**

## Resultado

1. **17/3 sale de las cargas enteras, no de la protección.** Es el valor más pequeño posible sin cargas fraccionarias y sin un bosón de tipo SU(5).
2. **Las cargas enteras regalan la protección del Higgs.** La causa es que la red E₈ × E₈ es par, que es lo que exige la consistencia de la cuerda.
3. **El precio está en las fuerzas.** Con 17/3 la cuerda tiene que estar fuertemente acoplada: α de 0,2 a 0,3 a un bucle. Hace falta además al menos una pareja extra de Q muy por debajo de la escala de la cuerda.
4. **De los nueve modelos de order6, cuatro quedan fuera a un bucle** porque no tienen esa pareja. Los otros cinco pueden cerrar las fuerzas solo con masas elegidas a propósito.
5. **k_Y = 5/3 queda cerrado en las listas de este tipo.** Ninguna opción llega a un vacío limpio, tampoco con color y fuerza débil en E₈ distintos. Es una lista finita, no un teorema general.
6. **La lista de nueve era incompleta.** Al terminar las búsquedas cortadas salen al menos 36 espectros vivos, todos con 17/3. Ninguno evita el problema de las fuerzas.

## 1. De dónde sale 17/3

**La idea.** La carga eléctrica es entera en todo lo que no tiene color, y vale 2/3 o −1/3 en los quarks. Si se le resta la parte de color queda un número entero en todos los campos. Esa combinación se escribe con un vector λ del espacio de 16 dimensiones de E₈ × E₈:

λ = Y + (peso débil) − (peso de color), y la carga de un estado p es λ·p.

**Paso 1: cuándo son enteras todas las cargas.** Exactamente cuando λ es un vector de la red E₈ × E₈, y además λ·P es múltiplo de N para cada giro y cada línea P (P/N es el desplazamiento). *Simbólico: la red es su propia dual.*

**Paso 2: la norma.** Las tres partes de λ son perpendiculares. Con Y = 1/6 para Q y k_Y = 2Y²:

λ² = k_Y/2 + 1/2 + 2/3, es decir **k_Y = 2λ² − 7/3**.

En E₈ × E₈ toda norma es par:

| L = λ² | 2 | 4 | 6 | 8 |
|---|---|---|---|---|
| k_Y | 5/3 | **17/3** | 29/3 | 41/3 |
| sin²θ en la cuerda, 3/(2(3L − 2)) | 3/8 | **3/20** | 3/32 | 3/44 |

**Paso 3: por qué no 5/3.** Un vector de norma 2 es una raíz. Por el paso 1, ningún giro ni línea la elimina. Es un bosón con color y carga débil, y ningún vev neutro lo hace pesado. *Simbólico.*

La primera parte es conocida: la relación entre niveles y cargas fraccionarias es de Schellekens (Phys. Lett. B 237 (1990) 363). La cito a través de la revisión de Dienes, [hep-th/9602045](https://arxiv.org/abs/hep-th/9602045), que es lo que he abierto.

## 2. La relación entre el Higgs y el ángulo de mezcla

Llamo t a la clase del superpotencial y μ a la de la masa del Higgs. Con tres familias, las anomalías dan (3L − 5) μ = (3L − 2) t, módulo N. Escrito con s = sin²θ en la cuerda, es

**(1 − 2s) μ = t**, multiplicado por 3/(2s) para que todo sea entero.

La misma cantidad, 3L − 2 = 3/(2s), fija dos cosas a la vez: el ángulo de mezcla y qué simetrías protegen al Higgs. Con s = 3/8 da el μ = 4t ya conocido en esta línea. Con s = 3/20 da 7μ = 10t.

| simetría | qué da |
|---|---|
| W → −W (N = 4, t = 2) | L par obliga a μ = 0: **prohibido siempre**. Con L impar, μ no es neutro o no hay solución |
| orden 3 | μ y W tienen la misma clase: no protege, para ninguna k_Y |
| cualquier orden n con μ neutro | n tiene que dividir a 3L − 2: 4 para 5/3, 10 para 17/3, 16 para 29/3 |

*Simbólico; comprobado sumando campo a campo sobre todas las clases.* La otra ecuación de anomalía, débil menos color, no contiene k_Y.

La cadena completa es: consistencia de la cuerda → red par → L par → μ prohibido por W → −W. **La protección no fuerza las cargas enteras; las cargas enteras fuerzan la protección, si la simetría existe.** Que exista W → −W sigue siendo una elección.

## 3. Qué exige eso de las fuerzas

**La desigualdad, a un bucle.** Los aportes de cada pareja a las tres fuerzas (b₃, b₂, b_Y) son:

| | Q | u | d | L | e | octete | triplete débil |
|---|---|---|---|---|---|---|---|
| b₂ + (2/3) b₃ − b_Y | **+4** | −2 | 0 | 0 | −2 | +2 | +2 |

Las parejas u, d, L, e nunca ayudan. Solo ayudan Q, el octete y el triplete débil. Sumo ln(M_s/m) sobre las parejas Q y lo llamo ℓ_Q. Sin octetes ni tripletes:

**ℓ_Q ≥ constante + π (L − 2)/α_cuerda**

La constante es unos 13–16 con supersimetría desde 3 TeV y varía poco con α. *Simbólico, con las medidas como entrada; el programa lineal da los mismos límites.*

- Para k_Y = 5/3 el segundo término es cero. Hacen falta parejas Q, pero no cambia con α.
- Para 17/3 el segundo término es 2π/α: **el producto de las masas de las Q, en unidades de la cuerda, tiene que ser menor que e^(−2π/α) por una constante pequeña.**
- Ese factor tiene la forma del de un instantón de una fuerza con ese α. Puede ser casualidad. *Idea por comprobar.*

**El límite sobre α.** Una pareja no puede ser más ligera que las superparejas, y ninguna pareja debilita la hipercarga. De ahí sale el mayor 1/α permitido:

| k_Y | con una Q extra | con cualquier contenido |
|---|---|---|
| 5/3 | sin límite útil | 22,6 |
| **17/3** | **3,1** | **6,5** |
| 29/3 | 1,5 | 3,7 |
| 41/3 | 1,0 | 2,6 |

*Superparejas a 3 TeV.* Con 17/3 y dos parejas de Q el programa lineal da 1/α ≤ 4,9. Al subir k_Y la cuerda se acopla más fuerte. Con α de 0,2 a 0,3 un bucle ya no es fiable: digo «a un bucle no cierra», no «está excluido para siempre».

**Error en 1/α si no se cumple:**

| parejas permitidas | 17/3 | 5/3 |
|---|---|---|
| ninguna | 18,3 | 3,4 |
| todas las que se quiera de u, d, L, e | 5,3 | 2,7 |
| también Q | **0** | **0** |

**¿Salen solas esas masas ligeras?** Para cada pareja calculo el menor grado del superpotencial que le puede dar masa. Son reglas de selección, sin coeficientes.

- En 11 de los 15 casos con Q extra, la Q toma masa ya a grado 3. Lo natural es que sea pesada, lo contrario de lo que hace falta.
- La excepción es el modelo 434·747: ahí la Q espera al grado 15.
- Con todos los vevs del mismo tamaño y coeficientes 1, el error es de unos 18 en los 15 casos. No mejora nada, porque las muchas parejas L y e empujan al revés. *Heurístico.*

## 4. Color y fuerza débil en E₈ distintos

**Los pesos no lo prohíben.** Un doblete de quarks en un punto fijo de orden 3 cabe si un E₈ queda en SU(9) y el otro en E₆ × SU(3). No hay otra pareja de grupos posible. *Numérico, lista completa de clases.*

**Con cargas enteras, 5/3 es imposible.** λ tiene parte en los dos E₈. Cada parte tiene norma par y no nula, así que L ≥ 4 y k_Y ≥ 17/3. *Simbólico.* Para tener 5/3 hay que aceptar cargas fraccionarias.

**La lista, acotada:** Z₃×Z₃ con una línea y tres Q en los tres puntos.

| paso | número |
|---|---|
| modelos | 215 040, que son 48 111 espectros |
| con top a primer orden | 19 235 |
| k_Y ≤ 5/3 | hipercargas en 299 espectros. **Ninguna pasa**: fallan clases o D = 0 |
| k_Y = 17/3 con cargas enteras (muestra de 575 espectros) | 5 opciones vivas en 2 espectros, ninguna con Q extra, así que no cierran las fuerzas |

## 5. Las búsquedas que estaban cortadas

Buscar cargas enteras es buscar vectores de una red: una lista finita y corta. Para el resto escribí un árbol que recorre todas las hipercargas dentro de los U(1). **Terminó en todos los espectros, sin cortes.**

| lista | antes | ahora |
|---|---|---|
| Z₃×Z₃, 8248 espectros, cargas enteras con 17/3 | 4491 cortados | 8992 opciones: **46 vivas**, 73 sin decidir por tamaño |
| Z₃×Z₃, con alguna carga fraccionaria, cualquier k_Y | cortado | 4677 opciones: **ninguna viva** |
| Z₃×Z₆, 2573 espectros | 169 cortados | 6843 opciones: ninguna viva |
| Z₆-II con bosón (3,2), 92 modelos | sin terminar | ninguna viva: falla D = 0 o el top |

- **Los vivos.** Son 38 distintos en sus números, en 33 espectros. Al repetir 10 de los 83 casos que eran demasiado grandes salieron 5 opciones más, en otros tres espectros (385·1226), todas sin Q extra. Los diez casos de order6 están dentro. Todos tienen 17/3 y cargas enteras.
- **Con Q extra** hay 15, en 13 espectros. Los demás no cierran las fuerzas a un bucle.
- **Control.** 146 opciones encontradas por la red, en uno de cada ocho espectros, aparecen todas en el árbol.

## 6. Cuenta de F = 0, grado a grado

Cada estado neutro de clase 2 da una ecuación, que empieza en el menor grado permitido. Las incógnitas son los estados encendidos, menos los generadores rotos, más tres formas de los planos. No busco vacío.

| modelo (con Q extra) | incógnitas | ecuaciones | cuándo sobran ecuaciones |
|---|---|---|---|
| 407·707, SU(5) × SU(4) × SU(2) | 49 | 49 en total | **nunca** |
| 434·747 | 36 | 2 hasta grado 10; 44 en total | grado 16 |
| 1471·1204, familias enteras en los puntos | 37 | 45 en total | grado 11 |
| 275·9225 | 34 | 44 en total | grado 9 |
| 314·1424 | 50 | 52 en total | grado 8 |
| los otros diez | 27 a 60 | 39 a 78 | grados 3 a 7 |

Que no sobren ecuaciones no prueba que haya solución. No he mirado si un grupo pequeño de ecuaciones ya es demasiado para las incógnitas que contiene.

## Impuesto, elegido y deducido

| | |
|---|---|
| **Impuesto** | D = 4, E₈ × E₈ perturbativa, orden del giro, número y lugar de las líneas, supersimetría, nivel 1 de color y fuerza débil, tres familias exactas, Q en los tres puntos, top a primer orden |
| **Elegido** | modelo, hipercarga, elemento gauge de la media vuelta, estados encendidos, masas de las parejas |
| **Deducido** | los valores de k_Y; el bosón con 5/3 y cargas enteras; μ prohibido; la Q extra y el límite sobre α |
| **Medidas reproducidas** | ninguna. Las tres fuerzas medidas son entrada |

## Límites

- **Un bucle.** Sin correcciones de umbral de la cuerda ni dos bucles. Con α tan grande pueden importar.
- El punto 3 usa supersimetría cerca del TeV. La desigualdad vale para otros contenidos de fermiones, pero no he hecho las tablas sin supersimetría.
- El árbol recorre los U(1). Las direcciones dentro de grupos ocultos no abelianos solo están cubiertas con cargas enteras.
- **29/3 y 41/3 no están juzgados en Z₃×Z₃.** Existen hipercargas de ese tipo. Sus fuerzas son peores.
- En familias con parámetros libres uso la menor k_Y.
- Un representante por espectro. Clases de orden 4.
- E₈ distintos: 17/3 es una muestra, no la lista. Un espectro tenía 38 736 hipercargas con 5/3; miré 1550, que son tres casos distintos.
- El límite del grado de masa supone encendidos todos los estados neutros que D = 0 permite.
- **Errores míos corregidos:** la primera lista con E₈ distintos salió vacía porque un programa usaba el color del otro caso. Lo delató una segunda búsqueda, y está rehecha.
- **Reparto con Astra:** no he tocado las deformaciones de métrica y campo B ni el cambio de momento por enrollamiento de los nueve modelos. No tengo nada calculado de eso.

## Correcciones a informes anteriores

- **R8590** decía nueve modelos vivos. Son más; el informe ya avisaba de que la búsqueda estaba cortada.
- **R8573** (k_Y = 3) sigue bien como cuenta, pero L sería 8/3. Esos modelos tendrían cargas fraccionarias.
- `order6_z36_end.py` leía un archivo temporal al importarse y rompía su prueba. Arreglado.

## Títulos propuestos

| ID | estado | título |
|---|---|---|
| R8720 | symbolic | *All charges whole in the heterotic string iff lambda is in E8 x E8 and lambda.P = 0 mod N; then k_Y = 2 lambda^2 - 7/3 is 5/3, 17/3, 29/3, ...* |
| R8721 | symbolic | *With whole charges k_Y = 5/3 leaves a (3,2) gauge boson that no neutral vev breaks; without it k_Y >= 17/3* |
| R8722 | symbolic | *Three families: (1 - 2 sin^2 theta) mu = t after clearing denominators; whole charges make W -> -W forbid mu always* |
| R8723 | numerical | *Protection alone does not force whole charges: nine choices with k_Y = 5/3, 11/3, 14/3 pass the class test, none reaches a clean vacuum* |
| R8724 | symbolic | *One loop: b2 + (2/3) b3 - bY is positive only for Q, octet and weak triplet, so l_Q >= const + pi (L - 2) / alpha_string* |
| R8725 | numerical | *k_Y = 17/3 with one extra Q pair needs 1/alpha_string <= 3.1 (superpartners at 3 TeV); without Q pairs the best miss is 5.3* |
| R8726 | numerical | *Z3 x Z3 with one line: every hypercharge on the U(1) directions found for 8248 spectra; no choice with fractional charges is live* |
| R8727 | numerical | *Z3 x Z3, k_Y = 17/3 with whole charges: 46 live choices of 8992, 73 undecided; replaces the count of nine of R8590* |
| R8728 | numerical | *Z3 x Z6 and the 92 Z6-II models with a (3,2) boson: complete on the U(1) directions, none live* |
| R8729 | symbolic | *Colour and weak force in different E8 with whole charges need k_Y >= 17/3* |
| R8730 | numerical | *Split Z3 x Z3 with one line: only SU(9) with E6 x SU(3) gives quark doublets at the points; k_Y <= 5/3 has no live choice* |
| R8731 | numerical | *In 11 of the 15 live choices with an extra Q pair that pair can get a mass at degree 3* |
| R8732 | heuristic | *One size for all vevs and coefficients 1: the forces miss by about 18 in 1/alpha in the 15 choices* |
| R8733 | numerical | *Counting F = 0 by degree: the equations never outnumber the unknowns in one of the 15 choices* |

R8734 a R8739 quedan sin usar.

## Siguiente paso exacto

1. **Probar si la relación (1 − 2s) μ = t sobrevive fuera de E₈ × E₈**, en una red par cualquiera, también con giros asimétricos. Ahí el nivel de la hipercarga y la dimensión entran en la misma condición de paridad. Contraejemplo a buscar: una red par con cargas enteras y μ permitido.
2. **Correcciones de umbral** para un solo modelo, 407·707: ¿pueden dar 5 unidades en 1/α? Si no, esta clase queda apartada por las fuerzas.
3. No abrir más listas de modelos de este tipo.

## Cómo repetirlo

Prueba dirigida `scripts/order6hyper_test.py`: seis pruebas, unos segundos, con `-o addopts=`. Pasan, y también las cuatro de `order6_test.py`. No corrí nada más, salvo `ruff`.

| programa | qué hace |
|---|---|
| `order6hyper_statement.py`, `order6hyper_relation.py` | puntos 1 a 3: clases, ángulo, desigualdad |
| `order6hyper_forces.py`, `order6hyper_pairs.py` | programa lineal; grado de masa de cada pareja |
| `order6hyper_lattice.py` | hipercargas con todas las cargas enteras |
| `order6hyper_tree.cpp`, `order6hyper_tree.py` | todas las hipercargas en los U(1) |
| `order6hyper_judge.py`, `order6hyper_class.py` | top, D = 0, clases, masas de lo que sobra |
| `order6hyper_split*.py` | color y fuerza débil en E₈ distintos |
| `order6hyper_z36.py`, `order6hyper_z6ii.py` | listas cortadas de Z₃×Z₆ y Z₆-II |
| `order6hyper_live.py`, `order6hyper_fcount.py` | modelos vivos; cuenta de F = 0 |

Datos en `data/order6hyper_*.json`: counts, live, split_live, forces, relation, pairs, fcount. Las búsquedas leen los resúmenes de la tarea order6 en `/tmp/order6`, que rehacen los programas `order6_z33_*.py`.

**Línea para el mapa:** Z₃×Z₃ con k_Y = 17/3 — **en reserva**: protege el Higgs y da cargas enteras, pero a un bucle exige una Q extra ligera y una cuerda fuertemente acoplada. Los modelos sin Q extra — **apartados** por las fuerzas a un bucle.
