> **Nota del 31 de diciembre de 2026, integración 104.** Registrado como R17189 a R17196 y R17237 a R17239. Un autor, sin lector.

**Construido:** la masa de los quarks up en las cuerdas guardadas con tres Q en triplete oculto, k_Y/k₂ = 5/3, las dos copias de color y débil unidas y D = F = 0. En una clase basta **un** valor neutro, y su tamaño sale de la cuerda.

**Qué elección cambia:** ninguna cuerda guardada pasa a ser la de trabajo por este camino. Las ocho filas de `build-triplet` **no** valen. Fuera de ellas, la fila 349 da un up pesado con un valor, pero «uno pesado y dos ligeros» pide elegir la dirección del Higgs. No sale por regla.

**Nuevo / conocido.** *Nuevo en esta línea:* la tabla de las ocho filas; la clase de la fila 349 con un solo valor; su matriz M = 9,756 S⊗h − 6,504 (h·S)·1; que los tres valores iguales los obliga D = 0 cuando los neutros llevan el índice en un solo sentido. *Ya estaba:* las 50 clases con D = 0 (`core-level2`), los números 9,756 : 6,504 : 3,252 (`build-mix`) y la forma «vector por vector».

# build-heavyone: ¿una familia pesada con un solo valor? (R17189 a R17196 y R17237 a R17239, propuestas)

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. Rama `opus-5.5-high/build-triplet`. Un autor, sin lector, nivel árbol, supersimetría sin romper. Programa: [build_heavyone.py](../scripts/build_heavyone.py). Salida: [build_heavyone.txt](../data/build_heavyone.txt). Sin rastreo nuevo de cuerdas y sin ajustes.

## Para el propietario

**Paso 1. Lo que buscaba.** Las tres familias de Q son los tres colores, 1, 2 y 3, de una fuerza oculta. Enciendo un campo neutro con el número 1. Debería pesar solo la familia 1: el top. Las otras dos quedan ligeras.

**Paso 2. Las ocho candidatas.** En estas cuerdas el color y la fuerza débil vienen en dos copias. Unos campos neutros tienen que soldar cada pareja, o las fuerzas no son las nuestras. En ninguna lectura buena de las ocho se sueldan las dos parejas a la vez. **Respuesta: no, ocho de ocho.**

**Paso 3. Fuera de las ocho.** Hay otras cuerdas ya guardadas con tres Q en triplete, fuerzas soldadas y energía cero al orden mirado. Son cuatro clases:

| Clase, primera cuerda | Valores que hacen falta para un up | ¿Uno pesado por regla? |
|---|---|---|
| fila 349, lectura 5 | **uno** | no: depende de hacia dónde mire el Higgs |
| fila 349, lectura 2 | tres | no: los tres índices reciben lo mismo |
| fila 349, lectura 4 | tres | no mirado; demasiado ligero |
| fila 350, lectura 7 | tres | no: los tres reciben lo mismo |

**Paso 4. La que usa un solo valor.** El Higgs h y el valor S llevan los dos un índice de familia. La cuerda suma dos piezas:

- una pieza «S por h», que da masa a una sola familia, con número 9,756;
- una pieza que da la misma masa a las tres, con número 6,504, y solo existe si h y S miran al mismo índice.

Si S apunta al 1 y h al 2, pesa **una** familia y las otras dos quedan exactamente sin masa. Es lo que buscaba.

**Paso 5. Lo que lo estropea.** El valor S no puede apuntar solo al 1 y dejar la energía en cero. En el punto guardado reparte entre los tres números. Entonces lo normal es que el segundo quark pese 0,7 veces lo que el primero. Solo en el 3 % de las direcciones del Higgs pesa menos de 0,3 veces. En la naturaleza, el charm pesa cientos de veces menos que el top.

**Paso 6. ¿Cuánto pesa?** Con S/M_P = 0,1:

- en el punto guardado, y ≈ 0,24;
- con S y h alineados del todo a favor, y ≈ 0,40;
- el top pide alrededor de 0,5 a esa escala.

**Se queda corto por un factor entre 1,3 y 2.** No es un top de primer orden, pero tampoco es ridículo: S/M_P entre 0,13 y 0,21 bastaría.

**Paso 7. ¿Qué queda?** Los down, donde hay término, salen con **tres masas iguales**. Y quedan dos fuerzas ocultas SU(3) que nadie rompe, con parejas ligeras de más.

| | |
|---|---|
| **Impuesto** | la cuerda, la lectura de las fuerzas, el punto encendido y la dirección del Higgs ligero |
| **Deducido** | la forma de la matriz, los números y la masa cero de las otras dos familias si S y h son perpendiculares |
| **Primer fallo** | el valor no puede apuntar a una sola familia con D = F = 0 (no lo he conseguido; no está demostrado) |

*Confianza: pasos 2 a 5, comprobados por código; paso 6, cálculo más dos supuestos que digo abajo.*

---

## 1. Las ocho filas (R17189, R17190)

*Numerical.* Lecturas exactas de tres familias con niveles (2, 2). «Unidas»: algún neutro siente cada copia por separado.

| Fila | Tres Q sin espejos: ¿se unen color y débil a la vez? | Con espejos de Q y D = 0 | ¿Sirve? |
|---:|---|---|---|
| 145 | no | una lectura, 9 Q y 6 espejos | **no** |
| 146 | no | una lectura, 12 Q y 9 espejos | **no** |
| 289 | no | ninguna | **no** |
| 344 | no | ninguna | **no** |
| 354 | no | ninguna | **no** |
| 355 | no | ninguna | **no** |
| 366 | no | ninguna | **no** |
| 394 | no | ninguna | **no** |

- Las 184 lecturas de R17188 caen aquí. En cada una se une solo el color, solo la débil o ninguna. *R17188 sigue siendo cierto como cuenta de cargas; su lista de ocho cuerdas deja de ser una lista de candidatas.*
- Las dos lecturas con espejos tienen D = 0 y F = 0 cúbico, pero Y queda dentro de SU(6) × SU(2). Ningún neutro siente esa SU(6), y ningún valor encendido toca esa SU(2). Quedan 48 a 50 dimensiones de fuerza sin romper. **No son nuestras fuerzas**, y tampoco hay masa up o down ligera a primer orden.

## 2. Las 50 clases con D = 0 (R17191)

*Numerical.* Solo hay ocho repartos de materia distintos. Cuatro tienen tres Q sin espejos y además rompen la fuerza de familias:

| Reparto | Cuerdas | Q u H por primera vez | Otros |
|---|---|---|---|
| A | 349, 360, 361, 373, 374, 405, 406, 428 | **1 valor** | F = 0 cúbico en 8 de 8; quedan 32 a 34 dimensiones |
| B | las mismas ocho | 3 valores (243 términos) | F = 0 en 8 de 8; el índice de familia, en un solo sentido |
| C | las mismas ocho | 3 valores (81) | F = 0 en 8 de 8; en el punto guardado no están los tres encendidos |
| D | 350, 393, 395, 427 | 3 valores (108) | F = 0 cúbico en 0 de 4 |

Es la lista completa hasta tres valores, por cargas y con la regla derecha, en la primera cuerda de cada reparto. Un quinto reparto (350, 393, 395, 427) deja la fuerza de familias sin tocar y no lo he seguido.

**Por qué tres valores no dan uno pesado (R17192).** *Symbolic.* En B y D todos los neutros con índice de familia lo llevan en el mismo sentido. D = 0 de esa SU(3) pide entonces Σ v v† proporcional a la identidad. Las tres familias reciben el mismo valor total, en **cualquier** punto con D = 0. En B, el punto guardado da 1,794, 1,794 y 1,794. Eso no fija la matriz de masas, pero quita la dirección única que haría falta.

Tamaño, *heuristic*: tres factores de N·S/M_P ≈ 0,32 a 0,40 dejan y ≈ 0,03 a 0,06. No he calculado el coeficiente de seis campos. Es demasiado poco para el top.

## 3. Reparto A: un valor (R17193, R17194)

Q = (3), u = (3b), los dos de la **misma** SU(3) oculta. El término es Q(3) u(3b) h(3) S(3b).

*Numerical, exacto.* Los 540 componentes de cada bloque solo tienen dos combinaciones que respetan todas las fuerzas. El número cerrado de cada componente, por sus exponentes, vale 9,7558, 6,5039 o 3,2519. Las dos combinaciones los reproducen con error 10⁻¹³, y con signo contrario:

    M_ij = c · g/M_P · [ 9,756 S_i h_j − 6,504 (h·S) δ_ij ]

- 9,756 − 6,504 = 3,252. Es la proporción 3 : 2 : 1 de `build-mix`, ahora **con los signos**.
- S lleva además un índice de otra SU(3) oculta, y se suma con el del Higgs.
- Regla: con S y h en una sola componente y perpendiculares, masas (0, 0, m). Paralelos: proporción 1 : 2 : 2, dos pesados iguales.
- Por cargas: de 36 parejas (Higgs, valor), 24 dan masa a un solo Q y 12 a los tres.

**El Higgs que hace falta es ligero.** De los 10 Higgs up sin masa cúbica en el punto guardado, 6 son de ese tipo: tres por cada una de dos copias iguales. El otro tipo que se une con un valor es pesado.

**La matriz con todo encendido.** |S| es el tamaño de todos los valores con índice 3b. Masas en unidades de c·g·|S|·h/M_P, por copia del Higgs:

| Cuerda | Mejores direcciones encontradas | Segundo entre primero, mediana | Direcciones con menos de 0,3 |
|---|---|---:|---:|
| 349 | 5,76 : 0,018 : 0 | 0,72 | 3,2 % |
| 360 | 6,27 : 0,42 : 0 | 0,71 | 2,6 % |
| 361 | 5,75 : 1,00 : 0 | 0,71 | 2,8 % |

*Es un punto guardado por cuerda. El 0,018 depende de él y no predice m_c/m_t.* Los porcentajes son una malla fija sobre todas las direcciones, no un sorteo.

## 4. ¿Puede S apuntar a una sola familia? (R17195, R17196)

En la fila 349, si S tuviera un solo índice de familia, la primera pieza daría un solo quark pesado para cualquier Higgs.

1. **D = 0: sí.** *Numerical, programa entero exacto.* Con S = (3b;3;2) en una componente, n = (3;3b) y t = (2) del mismo tamaño, D = 0 en el grupo completo y con las copias de color y débil soldadas.
2. **F = 0: no lo consigo.** S·n·t es justo uno de los tres tipos de término cúbico entre neutros. Con los tres encendidos hay energía. Dejando libres todos los demás neutros, el mejor punto se queda en V = 0,2265 en vez de 0. Tres búsquedas con distintas componentes acaban en el mismo suelo.

*Eso es una búsqueda numérica de semilla fija, no una demostración.*

## 5. Tamaño (R17237)

y = N g S/M_P, con dos supuestos:

- **c = 1/√6**, el peso que `build-mix` calculó en M30 para la misma clase de choque (niveles 1/6, 1/3 y 1/2). *Aquí no lo he recalculado.* Entonces N = 9,756/√6 = 3,98 en el mejor caso, y 5,76/√6 = 2,35 en el punto guardado.
- **g es la de la cuerda.** A nivel 2, g² = 2 g₂². Con α = 1/25, g₂ = 0,71 y g = 1,00. *Este √2 no estaba en la estimación del encargo y ayuda.*

| | y con S/M_P = 0,1 | S/M_P para y = 0,5 |
|---|---:|---:|
| punto guardado, S total | 0,24 | 0,21 |
| una sola componente, perpendicular | 0,40 | 0,13 |

El 0,5 es el orden usual del acoplo del top a escala alta; no lo he corrido para esta cuerda. Con S/M_P ≈ 0,2 el siguiente orden ya no es pequeño, así que el cálculo pierde control justo donde hace falta. **Veredicto: ligero por un factor 1,3 a 2.**

## 6. Las dos familias ligeras y los rastros (R17238, R17239)

- **Up.** Si h es perpendicular a S, dos up quedan sin masa a este orden. Si no, la segunda pieza se la da, del mismo tamaño que al top. *No hay un paso intermedio natural.* El siguiente sería con más valores; no lo he calculado.
- **Down.** Con cero o un valor, todos los términos con un Higgs down ligero unen un 3 con un 3b sin más índices: **tres masas iguales**. Quedan 7 de los 13 Higgs down ligeros sin ningún término a estos órdenes. Con uno de esos, el bottom empieza más tarde y sería ligero, como se ve. No he mirado qué forma tendría.
- **Fuerzas que quedan.** Dos SU(3) ocultas, #7 y #8, que ningún valor encendido toca, más las nuestras. Son 32 a 34 dimensiones en total.
- **Materia de más.** Sin masa a orden cúbico quedan tres parejas u, seis parejas d y muchos dobletes. Incumple «solo nuestras partículas» mientras no pesen.
- **Bosones de familia.** La SU(3) de familias se rompe con valores del tamaño de S. Pesan cerca de la escala de la cuerda y no se ven. Q y d* cuelgan en sentidos opuestos, el caso sin K⁰–K̄⁰ directo si los bosones pesan igual (R17186).

## 7. Veredicto

| Frase | Estado |
|---|---|
| Las ocho filas dan una familia pesada con un valor | **cerrado: no** |
| Q en triplete con el compañero en *otra* SU(3), en lo guardado con D = 0 | existe, pero pide tres valores: top demasiado ligero |
| Reparto A (fila 349), un valor | **en reserva**: tamaño casi suficiente, jerarquía elegida |
| «Familias = colores de una fuerza oculta» | explica **por qué hay tres copias**, no sus masas |

**La cuerda de trabajo no cambia.**

## 8. Límites

- La lista de órdenes está hecha en la primera cuerda de cada reparto. La matriz del reparto A, en tres de ocho.
- F = 0 solo a orden cúbico. «Ligero» quiere decir sin masa cúbica.
- La matriz es la de una copia de u y una de Higgs. Las dos copias tienen la misma forma; cómo se reparten el peso c no está calculado.
- Cuál de los 10 Higgs up es el nuestro no está decidido. De eso depende todo el paso 5.
- La búsqueda del apartado 4 se ha hecho solo en la fila 349.
- Ejecutado: `build_heavyone.py` con `rows`, `classes`, `orders` (repartos A a D), `masses` (349, 360, 361) y `one` (349), y `ruff` sobre ese archivo. Ni pytest ni Lean. Lee `three.pkl`, `scan.pkl` y `vac.pkl`, que escriben `core_441_writings.py`, `core_level2_scan.py` y `core_level2_vacuum.py` y no están en git.

## 9. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R17189 | In the eight rows 145, 146, 289, 344, 354, 355, 366, 394 no level (2,2) reading with three mirror-free Q has light neutral fields that join both copies of colour and both of the weak force, so the 184 readings of R17188 give no vacuum with our forces | numerical |
| R17190 | The D = 0 readings of rows 145 and 146 keep Y inside an unbroken SU(6) x SU(2) and have no first-order mass for light up or down quarks | numerical |
| R17191 | The 50 D = 0 classes have eight matter contents; the four with a mirror-free hidden triplet Q whose SU(3) is broken need 1, 3, 3 and 3 neutral values for Q u H | numerical, first string of each |
| R17192 | If all neutral fields carry the family index in one sense, D = 0 forces the sum of v v+ to be proportional to one, so no single family direction is preferred | symbolic |
| R17193 | In row 349 reading 5 the one-value up term is 9.756 S_i h_j - 6.504 (h.S) delta_ij: one heavy and two massless for S and h perpendicular in one component, 1 : 2 : 2 for parallel | numerical, exact signs from gauge invariance |
| R17194 | At one stored D = F = 0 point of rows 349, 360, 361 the up Higgs of that term is massless at cubic order (6 of 10); second over first up mass has median 0.71 to 0.72 over its directions and is below 0.3 in about 3 percent | numerical |
| R17195 | In row 349 that value can sit in one component with D = 0 of the whole group and both copies joined | numerical, exact integer programme |
| R17196 | With the value on one family index in row 349 no point with cubic F = 0 was found; three searches end at V = 0.2265 | numerical, search only |
| R17237 | With c = 1/sqrt 6 and g^2 = 2 g_2^2 the heavy up coupling is 0.24 at the stored point and at most 0.40 in one component for S/M_P = 0.1 | heuristic |
| R17238 | In rows 349, 360, 361 every down term with zero or one value and a massless Higgs is 3 x 3b x 1: three equal masses | numerical |
| R17239 | In rows 349, 360, 361 two hidden SU(3) stay untouched by every value of the stored point | numerical |

R17240 a R17246 quedan libres.

## 10. Siguiente paso exacto

Una sola pregunta cerrada, en la fila 349: ¿obligan los tres tipos de término cúbico a que S reparta entre varias familias, o existe un punto con D = F = 0 y S en una? Se decide a mano con esas tres ecuaciones y los D de las SU(3) #0, #3, #4 y #5. Si existe, la primera pieza da una sola pesada y falta únicamente que h sea perpendicular a S (dos de las tres direcciones). Si no, el reparto A se cierra. *No recomiendo más rastreos de este tipo de cuerda.*

## 11. Estado para el mapa

- Ocho filas de `build-triplet`: **cerradas**. No unen las copias.
- Fila 349 y sus siete compañeras, reparto A: **en reserva**. Un up pesado con un valor, y ≈ 0,24 a 0,40; jerarquía elegida; dos SU(3) ocultas sin romper.
- Familias como triplete oculto: **explica el número tres, no las masas**.
