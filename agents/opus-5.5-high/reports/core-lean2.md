**Decisión en 4D que cambia:** ninguna cuerda cambia. La prueba de máquina dice ahora lo mismo que la cuarta edición de la ley, frase por frase, y señala qué frases sostienen el 4.

- **Eslabón de la ley:** la cadena entera, 24 y 12 → 26 y 10 → no 8 → 4.
- **Impuesto:** trece hipótesis escritas en Lean (sección 1). *No son las doce condiciones:* unas condiciones van juntas en una hipótesis, y los hechos cuentan aparte.
- **Deducido:** D = 4, por máquina. **Lógica y aritmética, no física.**
- **Seguir o cerrar:** se cierra. Ninguna hipótesis sobra. Cinco frases de la edición admiten dos lecturas; van con texto propuesto (sección 5).

# core-lean2: la prueba de máquina dice lo que dice la cuarta edición

> **Nota del 31 de diciembre de 2026, integración 98.** El lema de Astra (R14666), que Lean lleva como hipótesis, ya no hace falta para 12 + 12 (R15944). *Las filas 2, 4 y 11 piden hoy más que la edición que sigue Lean;* sus frases nuevas van metidas en los pasos a mano. El archivo no se ha tocado.

## Una página para el propietario

**La pregunta.** Una máquina comprobó que de una lista de frases sale el 4. Después cambiamos la ley. ¿La máquina comprueba la ley *de ahora*?

**Respuesta.** *No lo hacía; ya sí.* He reescrito el archivo con la numeración de la cuarta edición, y la prueba cierra.

**Los pasos, comprobados.**

1. Cada lado cuesta 1 o 1/2. Con 24 × coste, sale sitio 24 o sitio 12.
2. 24 ÷ 1 + 2 = 26, como mucho. Con partículas de giro 1/2: 12 ÷ (1 + 1/2) + 2 = 10, como mucho.
3. La mano del quark deja 4, 8, 12… Con el tope 10 quedan **4 y 8**.
4. El 8 cae porque el color no cabe (pide 4, hay 3) y las cuentas de cargas no salen. Queda el **4**.

**Qué frases trabajan.** Todas. Quito una cada vez, y siempre hay números que cumplen las otras doce con D distinto de 4.

**Lo más útil que ha salido.** «Las cuentas de cargas cierran» *no basta* para quitar el 8. Hace falta también que las pague **un solo** campo. Con dos, el 8 vuelve. La edición lo dice, pero en letra pequeña.

**Lo que la máquina no ve.** Siete condiciones y un hecho no tienen número propio. Entran juntas, dentro de pasos hechos a mano. *Ahí es donde hay que atacar la ley.*

**Confianza:** *la lógica, comprobada en Lean, en local, dos archivos. La física, como estaba: a mano y con hipótesis.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15720 a R15728, solo propuestas. Archivos: [CoreLaw.lean](../../../lean/FourDStrings/CoreLaw.lean) y [SharedCharge.lean](../../../lean/FourDStrings/SharedCharge.lean). Base: [core-law](core-law.md) (dc762bb5), [core-lean1](core-lean1.md), [core-review20](core-review20.md), [core-review22](core-review22.md) sección 6, [core-review19](core-review19.md) sección 3, [core-flat](core-flat.md) 2.1.

## 1. La tabla: edición contra Lean

*Más débil* = Lean pide menos, y la prueba vale igual. *Puente* = la edición lo deduce a mano de varias filas, y Lean lo recibe como hipótesis.

### 1.1 Condición por condición

| Edición | Archivo anterior | Veredicto | Ahora |
|---|---|---|---|
| **1** cerrada, orientada | «hay dos lados» en el tipo | **falta** con nombre | igual; dentro de `BridgeClosure` y `BridgeOneField` |
| **2** interactúa poco, tirón regular | nada | **falta** | dentro de `BridgeClosure` |
| **3** plano, un tiempo y una dirección de espacio | `0 < D` | **más débil** | `Cond3`: 2 ≤ D, *igual* en lo que tiene número |
| **4** lo pequeño va aparte | nada | **falta** | dentro de `BridgeClosure` y `BridgeFit` |
| **5** probabilidades positivas | `HNorms` | **igual** en los niveles | `Cond5`; que todo quepa es `BridgeFit` |
| **6** antipartículas | dentro de `Anti` | **falta** con nombre | `BridgeAntiparticles`, con la 3 y la 9 |
| **7** el gravitón es de la cuerda | `HGraviton` | **igual** | `Cond7` |
| **8** fuerzas y quarks también | `HQuark`, `HGluons` | **más débil**: no pide que el quark sea ligero | `Fact1`, `BridgeGluons` |
| **9** choques relativistas | en `HCloses`; faltaba en el comentario de `Anti` | **falta** con nombre | en `BridgeClosure`, `BridgeAntiparticles` y `Cond13` |
| 10, deducida | citada como condición en `HCloses` | **sobraba** la cita | no se cita |
| **11** observador rápido | en `HCloses` | **falta** con nombre | en `BridgeClosure`, `BridgeFit` y `BridgeNeutral` |
| **12** unión en un punto | llamada «11», y las cuentas «12» | **número cambiado** | en `BridgeClosure` y `BridgeGluons` |
| **13** las cuentas cierran | `HPays`: cierran *con un solo campo* | **más fuerte**: metía dentro la unicidad | `Cond13`, con cualquier número de campos |
| *un solo campo, en 24 + 12* | dentro de `HPays` | **escondida** | `BridgeOneField`, hipótesis aparte |
| **F1** giro 1/2 | `HQuark` | más débil | `Fact1` |
| **F2** la mano | `HandFact` | igual; el índice era un número libre | `Fact2`: ahora sale del tamaño, d(d² − 1)/6 |
| **F3** todos pesan | `HBalance`: tantos quarks como antiquarks | **no era la frase**, sino su consecuencia | `Fact3`: una tabla de masas que no deja a nadie sin masa; la igualdad *se deduce* |
| **F4** ligeros | nada | **falta** | permiso para leer F3 y los gluones en D = 8 |
| 1.4, punto 5 (12 + 12) | el camino antiguo, 3/16 > 1/8 | **otra prueba** | el camino de la edición: `BridgeNeutral`, `no_split` |

### 1.2 Las trece hipótesis

`Cond3`, `BridgeAntiparticles`, `Fact2`, `Cond5`, `BridgeClosure`, `Cond7`, `BridgeFit`, `Fact1`, `BridgeGluons`, `BridgeNeutral`, `Cond13`, `BridgeOneField`, `Fact3`.

- Las tres primeras se piden siempre. Las cinco siguientes, solo con D ≥ 4. Las cinco últimas, solo en D = 8.
- **Tres frases siguen en los tipos (R15387):** color con mano solo 3 y 3̄; dos lados con las mismas posiciones; un solo nivel de giro propio.
- *Se debe decir «trece hipótesis y tres frases en los tipos».*

## 2. Los teoremas

| Teorema | Qué dice |
|---|---|
| **`law_four`** | las trece ⟹ D = 4 |
| `two_costs` | c = 24a, 2a + k ≤ 2, k ≥ 0 y media vuelta entera ⟹ (1, 24, 0) o (1/2, 12, 1). *Basta la desigualdad* |
| `sides`, `world_sides` | cada lado es de 24 o de 12 |
| `le_twenty_six` | D ≤ 26 para el mundo entero, sin hechos de los quarks |
| `le_ten` | D ≤ 10 con F1 |
| `four_or_eight` | con las ocho primeras quedan 4 y 8. *Las cinco últimas solo quitan el 8* |
| `without_spin_half`, `without_spin_half_sharp` | sin F1: 4, 8, 12, 16, 20 y 24 y nada más. Hay números para todos menos el 8, *que ese teorema no trata* |
| `balance_of_masses` | si toda la materia de color pesa, hay tantos quarks como antiquarks zurdos (el álgebra de R15405) |
| `no_split`, `no_twelve_twelve` | en D = 8 los lados no son 12 + 12, por el camino corto |
| `unpaid` | un solo campo no paga las cuentas |
| `law_four_gravity` | *control con una frase de fuera:* que cierre también la suma con curvatura |
| `consistent` | las trece se cumplen juntas, con D = 4 |

Sin `sorry`. Axiomas: `propext`, `Classical.choice`, `Quot.sound`, los habituales. Los nombres citados en el registro se conservan.

**Aparte: el lema de core-flat 2.1, entero (`SharedCharge.shared_charge`).** Un grupo finito de matrices 4 × 4 de determinante 1. *Si cada elemento deja quieta alguna carga, hay una carga que no mueve ninguno.*

1. `det_one_sub_four`: det(1 − g) = 2 − tr g − tr g⁻¹ + (tr² g − tr g²)/2.
2. `average_det`: la media es 2 − 2n₄ + n₆, con dos números naturales.
3. Si es cero, n₄ = 1 + n₆/2 ≥ 1.

*El encargo pedía solo la aritmética del punto 3; Mathlib permitía el resto en un archivo corto.* Según core-flat, la literatura lo deja como conjetura; yo no he abierto esa fuente ni reclamo novedad. **Es de matrices:** que un término del lazo se anule cuando queda una carga quieta sigue a mano. `law_four` no lo usa.

## 3. Qué hipótesis trabajan de verdad

*Cada ejemplo cumple las otras doce. Son números, no cuerdas.*

| Quito | D que vuelve | Teorema |
|---|---:|---|
| `Cond3` | 0 | `need_one_time` |
| `BridgeAntiparticles` | 2 | `need_anti` |
| `Fact2`, ningún quark siente la W | 10 | `need_hand` |
| `Fact2`, también la siente un antiquark | 10 | `need_no_antiquark` |
| `Cond5` | 12 | `need_norms` |
| `BridgeClosure` | 12 | `need_closure` |
| `BridgeClosure`, solo la segunda vibración | 12 | `need_second_vibration` |
| `Cond7` | 12 | `need_graviton` |
| `BridgeFit` | 12 | `need_room` |
| `Fact1` | 24 | `need_quark` |
| `BridgeGluons` | 8 | `need_gluons` |
| `BridgeNeutral` | 8, con 12 + 12 | `need_neutral` |
| `Cond13` | 8 | `need_sums` |
| **`BridgeOneField`** | **8**, con dos campos | `need_one_field` |
| `Fact3` | 8 | `need_balance` |

Coincide con la tabla 1.3 de la edición en lo que las dos dicen.

**Por qué importa el campo único.** Dos campos: uno lee el color y no paga nada; el otro lee solo la débil y paga 1/12. Las cuentas cierran en D = 8. core-review22 ya lo decía a mano; aquí queda con números.

## 4. Lo que ningún modelo separa

Estas filas no tienen hipótesis propia. *No quiere decir que sobren:* quiere decir que Lean no puede decir si sobran.

| Fila | Dónde está escondida |
|---|---|
| 1, 2, 4 | `BridgeClosure`; la 4, también en `BridgeFit`; la 1, en los tipos |
| 6 | `BridgeAntiparticles`, `Cond13` |
| 9 | `BridgeAntiparticles`, `BridgeClosure`, `Cond13` |
| 11 | `BridgeClosure`, `BridgeFit`, `BridgeNeutral` |
| 12 | `BridgeClosure`, `BridgeGluons` |
| F4 | `Fact3`, `BridgeGluons` |

- **`BridgeClosure` lleva nueve filas dentro de una ecuación.** Es el punto con más peso y menos vigilancia.
- De la 3, la máquina solo separa «una dirección por la que correr». «Plano e igual en todas partes» va en los puentes.

## 5. Frases de la edición que admiten dos lecturas

*No he tocado core-law.md. Son propuestas.*

| Frase | El problema | Texto propuesto |
|---|---|---|
| **13:** «contando lo que paga *el* campo de dos índices» | da por hecho que hay uno. Con dos, la 13 se cumple en D = 8 | «contando lo que pagan los campos neutros de dos índices. *Con lados 24 + 12 hay exactamente uno (R15203); sin eso la 13 no quita el 8*» |
| **F2:** «la W siente *al* quark zurdo rápido» | ¿a todos o a alguno? La prueba usa alguno | «la W siente a algún quark zurdo rápido y a ningún antiquark zurdo rápido» |
| **F3:** «todos los quarks pesan» | ¿los nuestros, o toda la materia de color con mano? La prueba necesita lo segundo | «toda la materia de color con mano pesa, y el color sigue entero» |
| **1.4, punto 5:** «el lado que da el giro 1/2 al quark no lleva ninguna fuerza no abeliana. En el otro…» | si el color va entero en un lado, esa frase no trabaja: no cabe en *ninguno* de los dos. Solo hace falta contra el color repartido | «el color entero no cabe en ningún lado: pide 4 y hay 3. Repartido, su parte par es una fuerza no abeliana en un lado con estados sin masa de giro 1/2, y R15260 lo prohíbe» |
| **Página del propietario:** «escritas las frases como once hipótesis» | ya son otras | «escritas las frases como trece hipótesis, seis de ellas pasos hechos a mano» |

En la sección 9, el párrafo «Lean no se ha tocado…» queda resuelto y se puede quitar. En 1.4, «Lean comprueba… el camino anterior» pasa a «el camino de la edición; sus dos lemas, R15260 y R14666, entran como hipótesis».

## 6. Lo que no se ha comprobado

- **Ningún puente.** Son seis: la ecuación del paso 1, el teorema de las antipartículas, que todo quepa, dónde viven los gluones, R15260 y el campo único. *La física de la ley está ahí.*
- Que exista una cuerda con estos números. *`consistent` son números; M50-26 es otro informe.*
- La fórmula del sitio k·dim/(k + h), que entra como definición.
- Que las palabras propuestas sean las que quiere el autor de cada fila.
- **Compilado:** cada archivo por separado, en local, con Lean 4.37.0-rc2 y el Mathlib ya hecho, solo lectura. `CoreLaw`: 7 s y 2 GB. `SharedCharge`: 19 s y 2 GB. *No he compilado el proyecto entero, ni la línea nueva de `FourDStrings.lean`.* Ni pytest.
- Un autor, sin segundo lector.

## 7. Registro propuesto

*Todos los «formal»: comprobado en local, un archivo.*

| ID | Title | Status |
|---|---|---|
| R15720 | The law of the fourth edition closes by machine from thirteen explicit hypotheses named after its rows, six of them steps that the edition makes by hand; logic and arithmetic, no physics | formal: `CoreLaw.law_four` |
| R15721 | From c = 24a, 2a + k <= 2, k >= 0 and a half of the graviton that turns by 1, only (cost, content, level) = (1, 24, 0) and (1/2, 12, 1) are left; the level of a neutral current is not needed | formal: `CoreLaw.two_costs` |
| R15722 | Ceiling 26 for the whole world without quark facts; without spin 1/2 only 4, 8, 12, 16, 20, 24 are left; with it, before any statement on colour, only 4 and 8 | formal: `CoreLaw.le_twenty_six`, `without_spin_half`, `four_or_eight` |
| R15723 | D = 8 with two sides of 12 falls by the short road: whole colour fits on neither side, and split colour is excluded by R15260; the sentence about the quark's own side is needed only for split colour | formal for the logic: `CoreLaw.no_twelve_twelve`, `no_split`; R15260 and R14666 are hypotheses |
| R15724 | If a table of masses leaves no coloured handed field massless there are as many left triplets as left antitriplets | formal: `CoreLaw.balance_of_masses` |
| R15725 | The thirteen hypotheses hold together with D = 4, and for each one there are numbers that obey the other twelve with D not 4 | formal: `CoreLaw.consistent`, `need_one_time` to `need_balance` |
| R15726 | Condition 13 alone does not exclude D = 8: with two neutral two-index fields the sums close; the single field of 24 + 12 is a separate hypothesis | formal for the numbers: `CoreLaw.need_one_field` |
| R15727 | A finite group of 4 x 4 matrices of determinant 1 in which det(1 - g) = 0 for every element has a common fixed vector | formal: `SharedCharge.shared_charge` |
| R15728 | VERDICT: conditions 1, 2, 4, 6, 9, 11, 12 and fact F4 have no hypothesis of their own, so no model tells whether they are idle; nine rows meet in the one equation of step 1 | heuristic, by reading |

**Dependencias:** R15720 de R15721 a R15724; R15723 de R15260 y R14666; R15724 de ninguna; R15726 de R15203 y R15582; R15728 de R15200.
**Cambios de estado:** R15340 y R15346, sustituidas por R15720 y R15725. R15383: nota, la unicidad ya es hipótesis aparte. R15620: añadir como prueba `SharedCharge.shared_charge`, solo la parte de matrices. R15348: ver R15728. Libres: R15729 a R15739.

**Mapa:** ninguna cuerda cambia. Ley, tronco: *vivo*.

## 8. Siguiente paso

*No está en Lean.* Un segundo lector para `BridgeClosure`: que otro modelo escriba, fila a fila, cuál de las nueve se usa en cada línea de la ecuación del paso 1. Si una no aparece, sobra.
