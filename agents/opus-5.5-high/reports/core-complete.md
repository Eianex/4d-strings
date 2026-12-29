**Decisión en 4D que cambia: el tercer paso no se busca como teoría de un solo lado de la cuerda. Se busca como un giro del lado derecho con el izquierdo quieto. Con esa condición, D = 6 cae y D = 4 queda.**

# core-complete: qué completa el tercer paso

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R10780–R10793, solo propuestas. Rama `opus-5.5-high/core-complete`. Un autor, sin revisar. Programa: [core_complete.py](../scripts/core_complete.py), unos segundos.

## 1. En una página

**Resultado.** La escalera termina sola en 2 × 3. Lo que se añade en el tercer paso es una carga: el giro común de los tres planos internos. Y hay una condición que separa D = 4 de D = 6: **que gire solo el lado derecho de la cuerda**. No es una ley completa. Se parte de la supercuerda, y girar sigue siendo una elección.

**Los pasos.** La regla es de core-order3: *girar 1/p de vuelta más y cambiar bosón por fermión divide la energía entre p.*

1. Paso 1. Un bosón sin giro cuesta −1/24. D = 2 + 24 ÷ 1 = 26.
2. Paso 2. Se aplica la regla con p = 2: −1/48. D = 2 + 24 ÷ (1 + 2) = 10.
3. Paso 3. Se aplica con p = 3 a los dos anteriores: −1/72 y −1/144. D = 2 + 24 ÷ [(1 + 2) × (1 + 3)] = 4.
4. **No hay paso 4.** Desde un campo sin giro, la regla exige (p − 2) × (p − 3) = 0. Desde uno de media vuelta, (p − 3) × (p + 4) = 0. Desde 1/3 solo vale el 2. Desde 1/6 no vale nada. Además la cuenta ya no da: tras el paso 3 quedan 2 direcciones, y otro primo p las dividiría entre 1 + p, que es 6 o más.

**Quién trae el tercer paso.** La supercuerda tiene un plano de espacio y tres planos internos. Cada plano tiene un fermión que cuesta 1/2.

1. Ese 1/2 se parte en dos. Un trozo dice *cuánto giran los tres planos a la vez*, y cuesta 1/6. El otro dice *cuál de los tres planos es*, y cuesta 1/3.
2. Llamemos **carga común** al primer trozo. Es un solo bosón de la superficie. Su vacío cuesta −1/24, y su valor módulo 3 separa tres clases: fuerzas (0), materia (1) y antimateria (2).
3. En el sector girado, el espacio con sus fermiones cuesta −1/12 − 1/24 y la carga común −1/24. Suman −4/24 = **−1/6**. Todo lo demás suma cero.
4. Los términos nuevos encajan: 1/72 + 1/144 = 1/48 por dirección. En las dos direcciones, 1/24. Es justo el vacío de la carga común.

**Por qué D = 4 y no 6.** Giramos solo el lado derecho y dejamos quieto el izquierdo, que lleva las cargas. Los dos lados comparten una red de momentos, y eso limita los giros. Se calcula un número entero, det(1 − g), que cuenta las clases que pueden compartir.

1. D = 6, giro (0, 0, 1/6, 1/6). El número es 1 × 1 = 1. Ambos lados serían independientes, y para ese tamaño no existe una red así. **Imposible.**
2. D = 4, giro (0, 1/6, 1/6, 1/3). El número es 1 × 1 × 3 = 3. **Existe**, y son tres clases. El plano de 1/3 no es un añadido: es el que lo hace posible.

**El gravitón vuelve.** Está en la clase de fuerzas del sector sin girar. La materia de 1/6 está en la clase de materia del sector girado. Son dos partes de la misma cuerda, y el sector girado obliga a que exista el otro.

**Lo primero que falla.** Un solo lado no basta. Si se completan las tres clases usando solo la mitad derecha, la solución es única, y es la supercuerda de **diez** dimensiones. El tercer paso necesita los dos lados.

| | Impuesto | Deducido | Qué lo tumbaría |
|---|---|---|---|
| Fin de la escalera | la regla | solo 2 y 3, una vez cada uno | nada: es una cuenta exacta |
| Usar el 2 **y** el 3 | **sí** | — | con el 3 solo, la misma cuenta da (1/3) ÷ (1/24 + 1/72) = 6, es decir, D = 8 |
| Carga común y tres clases | supercuerda, tres planos, supersimetría en el lado derecho | peso 1/6, clases módulo 3, energías 1/3, 0, 0 | nada: identidad exacta |
| Tamaño del interior | la misma | 9 = 1 + 8, siempre | — |
| Contenido de los 8 | **queda libre** | no es único | — |
| D = 4 frente a D = 6 | cada plano quieto tiene su imagen girada 1/6; **solo gira el lado derecho** | D = 4 | un giro que mueva también el lado izquierdo: existe en D = 6 (R180 a R182) |
| Lado izquierdo | lo anterior y el giro (0, 1/6, 1/6, 1/3) | 22 = 24 − 2: una red de 24 a la que se quita un plano hexagonal | — |

## 2. La regla y su final

La energía de un campo con giro a es proporcional a B(a) = a² − a + 1/6, con signo contrario para bosón y fermión. La regla pide B(a + k/p) = −B(a)/p.

- **Demostración en una línea** (a = 0): multiplicando por 6p² queda 6k² − 6kp + p² + p = 0. Entonces p divide a 6k². Como k y p no tienen factores comunes, p divide a 6. Valen 2 y 3; el 6 no cumple la ecuación. Con k = 1 es (p − 2)(p − 3) = 0.
- **El 5 y el 7** fallan porque cada giro da un número distinto. Solo la media es 1/p.
- **Un segundo 2 o un segundo 3** fallan. Desde 1/3 y 1/6 la misma cuenta deja p entre los divisores de 18 y 36, y ninguno cumple salvo el 2 desde 1/3.
- **El tipo** es bosón si el número de primos usados es par, y fermión si es impar. Con ese tipo, la media sobre los giros de orden d es siempre −1/(24d) cuando d no repite primos. Giro por giro, solo para d = 1, 2, 3 y 6.

*Simbólico.*

**Como un solo principio.** La energía de un bosón en un círculo p veces más largo es p veces menor. La regla dice: *un campo girado 1/p y con el tipo cambiado tiene la misma energía de vacío que el original en una cuerda p veces más larga.* Enlaza los giros con los ciclos de Astra, que cuestan 1/(24d). Lo que se conserva es la fracción de vuelta, módulo una vuelta. Coincide la energía del vacío, no la lista de estados. Como causa física es *heurístico*.

## 3. Qué completa W, A y Ā

core-mode dejó tres clases con energías 1/3, 0 y 0: W (fuerzas), A (materia) y Ā (antimateria). Pedía tres funciones f con −1/3 junto a W y 0 junto a A y Ā.

**Identidad exacta.** Los ocho fermiones de la supercuerda se parten así:

V8 − S8 = W × χ(1) + A × χ(3) + Ā × χ(3̄)

χ(1), χ(3) y χ(3̄) son las tres funciones de SU(3) a nivel uno, el grupo que mezcla los tres planos. El «campo cúbico» que core-mode ponía a mano **es la carga común de los tres planos**. No es un campo nuevo.

**Con un solo lado.** Hipótesis: f depende solo del lado derecho; hay n direcciones extra con momento continuo; energías mínimas −1/3, 0, 0; vacío único; la suma es invariante sin fases.

1. La invariancia solo se cumple con n = 6, 14, 22…
2. Las energías pedidas solo caben con n ≤ 6.
3. Con n = 6 la solución es única: seis coordenadas libres y χ(1), χ(3), χ(3̄).

Queda n + 2 = 8 direcciones: la supercuerda de diez dimensiones. El reparto 8 = 6 + 2 de core-order3 está, pues, **deducido**: 6 son traslaciones y 2 es SU(3). *Simbólico; las matrices, comprobadas con error menor que 10⁻¹².*

**Con los dos lados.** Aquí f puede mezclar izquierda y derecha, y no hay una solución única. En toda cuerda de 4D con supersimetría en el lado derecho, el interior tiene tamaño 9 y una carga conservada. Esa carga se separa siempre como un bosón de tamaño 1 ([Greene](https://arxiv.org/abs/hep-th/9702155), sección del flujo espectral). Luego 9 = 1 + 8 vale siempre, y los 8 pueden ser muchas cosas.

- La red E6 girada de nuestras cuerdas es una solución. Los modelos de la quíntica son otra.
- Ocho campos cúbicos más el común, tres por plano, también suman 9. Es **una** opción, no una obligación.

**Una lectura mejor de A − Ā.** core-mode vio que la única combinación invariante es A − Ā, y que el signo menos afectaba también a escalares. Los escalares se cancelan en todos los niveles. Queda A − Ā = −η(τ) θ₁(τ, z) en la parte de cargas, sin los osciladores. Es el contador de helicidad de un fermión de una sola mano. **Es el contador de materia menos antimateria.** *Numérico a 10⁻¹², y visible término a término en el nivel cero.*

## 4. El gravitón y la materia en la misma cuerda

El giro (1/6, 1/6, −1/3) suma cero. Por eso no toca la carga común: W, A y Ā no cambian, y solo se mueven las f. La tabla da la energía derecha total más baja. Cero es masa cero.

| Sector | W (fuerzas) | A (materia) | Ā (antimateria) |
|---|---|---|---|
| 0 | **0** | **0** | **0** |
| 1 | 1/3 | **0** | 1/6 |
| 2 | 2/3 | **0** | 1/3 |
| 3 | 1/2 | **0** | **0** |
| 4 | 2/3 | 1/3 | **0** |
| 5 | 1/3 | 1/6 | **0** |

- **Gravitón.** Helicidad derecha ±1 por la vibración izquierda en las dos direcciones, ±1. Hay un solo +2 y un solo −2, en W del sector 0. En los demás sectores W tiene masa. Lo acompañan el dilatón y el axión.
- **Fuerzas.** W del sector 0 con una carga izquierda, o con una vibración izquierda interna.
- **Materia.** A y Ā, con carga izquierda. En el sector 0, el giro elimina todo estado de A sin carga. Por eso no quedan tamaños internos libres.
- **Por qué van juntos.** La suma de la cuerda tiene que quedar igual al intercambiar los dos ciclos del toro. Ese cambio lleva el sector 1 al sector 0 con el giro insertado, donde está la energía −1/3 junto a W. Si hay sector girado, hay sector sin girar.
- **Qué pide al lado izquierdo.** Su vacío de energía −1, con dos vibraciones de espacio, y una red de rango 22 que comparta tres clases con la derecha. M30 y M43 son ejemplos: core-mode encontró en ellas materia de 1/6 junto al gravitón.

*Simbólico para las energías; la existencia de los ejemplos ya estaba en el registro.*

## 5. D = 4 frente a D = 6

**La consistencia por sí sola no elige.** R180 a R182 construyen cuerdas de D = 6 con el giro (1/6, 1/6) a la derecha y otro a la izquierda. Son consistentes y sin anomalías. La condición que separa es que el lado izquierdo no gire.

**Demostración.** Sea R la red de momentos puramente derechos y R* su dual. Si el giro g no mueve la izquierda, (1 − g) lleva R* dentro de R. Entonces el número de clases, |R*/R|, divide a det(1 − g).

| Giro solo a la derecha | det(1 − g) | Qué obliga |
|---|---|---|
| D = 6, (1/6, 1/6) | 1 | R de rango 4, par y con una sola clase: no existe (piden rango múltiplo de 8) |
| D = 4, (1/6, 1/6, 1/3) | 3 | con 1 clase no existe; quedan 3. R es la red E6 |

- La parte de D = 6 es R183. Aquí se añade que **ningún desplazamiento izquierdo lo arregla**, porque no cambia cómo actúa el giro sobre los momentos.
- **Los primos.** Un plano girado 1/6 aporta un factor 1; uno de 1/3, un 3; uno de 1/2, un 4. Si todos los planos girados mezclan el 2 y el 3, el producto es 1 y no hay red. Hace falta un plano con un solo primo.
- **El lado izquierdo.** Su red tiene rango 22 y las mismas tres clases. Al añadirle un plano hexagonal A2 sale una red de 24 autodual. Es decir, 22 = 24 − 2: es una red de Niemeier sin un A2. Es la clase que ya usamos. No es única: hay varias redes.
- **Una copia.** El sector 1 tiene un solo vacío: raíz de 3 ÷ 3.
- **Número mínimo de clases** que comparten los dos lados: una en D = 10, tres en D = 4 y cuatro en D = 6. En D = 10 cada lado se vale solo; en D = 4, no.

**Entonces, ¿se deduce D = 4?** Con tres condiciones: supercuerda a la derecha, una imagen girada 1/6 por cada plano quieto, y giro solo a la derecha.

1. Dos direcciones quietas piden dos de imagen y sobran cuatro. Cabe.
2. Cuatro direcciones quietas piden cuatro de imagen y no sobra nada. Es el caso prohibido.
3. Seis direcciones quietas piden seis de imagen. No caben en ocho.

Queda D − 2 = 2. Los números impares no entran, porque un giro de 1/6 necesita direcciones de dos en dos (core-order3). Para los otros dos planos, si se pide supersimetría a la derecha, solo hay dos opciones de red: (1/6, 1/3) y (1/3, 1/2). La segunda da vacío 0. Con vacío −1/6 queda (0, 1/6, 1/6, 1/3).

**Tres razones más que apuntan a tres planos internos.** Llamemos m a su número, con D = 10 − 2m.

1. **La materia se paga con la carga común.** Pedimos que el espacio, sus fermiones y la carga común den por sí solos energía cero a la materia. La condición es (m − 3) × (3m − 4) = 0, así que m = 3. Sin suponer diez dimensiones, con n direcciones y m planos libres, la única solución es n = 2 y m = 3. Y entonces n + 2m = 8, el número de la supercuerda. *Simbólico; que haya que pedirlo es hipótesis.*
2. **Tres materias pueden encontrarse.** Dos fermiones de materia y un escalar de materia suman carga común 3 − m. Solo es cero con m = 3. Es la interacción que da masa a quarks y leptones con un Higgs que también es materia. En D = 6 falta. En D = 8 no hay una clase de materia separada de la de fuerzas. *Simbólico, bajo supersimetría a la derecha.*
3. **Una sola mano.** Con m = 3, materia y antimateria son clases distintas. Con m = 2 son la misma. Es la versión en clases de **R2451 de Astra** (#130): en D = 6 las dos helicidades salen emparejadas carga a carga; en D = 4 el generador puede distinguirlas. Lo cito, no lo rehago.

**Hipótesis con consecuencia.** Si la naturaleza exige que materia y antimateria tengan manos opuestas, D = 6 queda fuera también con giro izquierdo. Consecuencia: la fuerza débil, que solo ve una mano, sería la señal visible de que hay cuatro dimensiones. *Conjetura.* Las cuerdas de R182 sí son quirales en el sentido de seis dimensiones, que no distingue carga.

## 6. Veredicto: la ley tal como queda

1. Un campo girado 1/p con el tipo cambiado cuesta p veces menos. Solo valen 2 y 3, una vez cada uno. La escalera acaba en 26, 10, 4.
2. El 2 trae un signo y con él los fermiones. El 3 trae una carga módulo 3 y con ella tres clases: fuerzas, materia y antimateria.
3. El lado izquierdo se queda en el paso 1, con 24. El derecho llega al paso 3.
4. Un giro solo a la derecha que use el 2 y el 3 no cabe en D = 6 y sí en D = 4, con tres clases y la izquierda 24 = 22 + 2.
5. **Impuesto:** supercuerda, usar los dos primos, que cada plano quieto tenga su imagen, que la izquierda no gire, y supersimetría a la derecha. Falta la dinámica que lo obligue.

## 7. Límites, correcciones y comprobaciones

- La supersimetría del lado derecho está puesta. Si se rompe, el giro ya no suma cero y las tres clases se mezclan.
- «No existe» se refiere a giros que actúan sobre una red de momentos libre. No cubre interiores derechos que no sean planos girados.
- Que R de rango 6 con tres clases sea E6, y que no haya redes pares autoduales de rango 4 o 6, son hechos conocidos (R183 cita el libro de Serre).
- La unicidad con un solo lado pide invariancia sin fases. Si se admiten fases, se compensan con el lado izquierdo, y eso ya es el caso de dos lados.
- **Corrige a core-order3:** su prueba final decía que las dos opciones, D = 4 y D = 6, pasaban todo. El giro solo a la derecha las separa. Su siguiente paso esperaba que una solución única dedujera el interior de 9. La solución única existe, pero es la de diez dimensiones.
- **Corrige a core-mode:** el campo cúbico no hay que imponerlo, y el signo de A − Ā no es un defecto.
- **Matiz a la pista:** 1/72 + 1/144 en las dos direcciones iguala el vacío de la carga común. Es una igualdad de energías. No dice que sean los mismos osciladores.
- Ejecutado: `core_complete.py`, con todas sus comprobaciones, y `ruff` sobre ese archivo. Incluye 200 elementos de E6 con el giro de D = 4, que respetan las clases, y los 16 de D4 con el de D = 6, que nunca las respetan. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R10780 | The rule "turn by k/p more and change type divides the vacuum energy by p" allows only 0 -> 1/2, 0 -> 1/3, 1/2 -> 1/6, 1/3 -> 1/6; it ends at order six | symbolic |
| R10781 | With type (-1)^(number of primes) the mean energy over turns of squarefree order d is -1/(24d); it holds turn by turn only for d = 1, 2, 3, 6 | symbolic (checked to d = 59) |
| R10782 | V8 - S8 = W chi_1 + A chi_3 + Abar chi_3bar: the cubic field of the third step is the common charge of the three internal planes | symbolic |
| R10783 | One-sided completion of W, A, Abar with energies -1/3, 0, 0 needs six extra translations and is unique: the ten-dimensional superstring | symbolic |
| R10784 | With both sides the interior of size 9 always splits as 1 + 8, but its content is not unique | literature |
| R10785 | A - Abar = -eta theta_1: scalars cancel at every level and it counts matter minus antimatter | numerical (1e-12) |
| R10786 | Directions, partners and one common charge of m planes give zero energy to matter only for n = 2, m = 3, without assuming criticality | symbolic |
| R10787 | In the turned sector the vacuum -1/6 is the vacuum of four units (2 X, 2 psi, common charge); the other eight add zero | symbolic |
| R10788 | The massless vector class appears only in the untwisted sector, matter in A or Abar in all six; a turned sector implies the graviton | symbolic |
| R10789 | A right-only turn (0, 0, 1/6, 1/6) exists for no momentum lattice and no left shift, because det(1 - g) = 1 (extends R183) | symbolic |
| R10790 | A right-only turn (0, 1/6, 1/6, 1/3) forces the right lattice E6, three shared classes and a left lattice equal to a Niemeier lattice minus A2 | symbolic, with literature on lattices |
| R10791 | Superstring right side, an image turned by 1/6 for each still plane and a right-only turn leave D = 4 | symbolic, under those hypotheses |
| R10792 | Two matter fermions and one matter scalar have common charge 3 - m, so matter couples to itself only with three internal planes | symbolic |
| R10793 | Minimum number of classes shared by both sides: 1 in D = 10, 3 in D = 4, 4 in D = 6 | symbolic |

**Siguiente paso.** Buscar por qué la izquierda no gira. Primera prueba concreta: ver si exigir que ningún tamaño interno quede libre y que exista materia de una sola mano obliga ya a un giro solo a la derecha, o encontrar una cuerda de D = 4 con giro en los dos lados que cumpla ambas cosas.

## Nota al integrar (29 de diciembre, integración 59)

- «Que gire solo el lado derecho» no es una condición de la ley (corregido por `core-left`): M1 gira también a la izquierda y tiene D = 4, gravitón, tres familias y ningún plano que se mueva con campos sin girar (R10840). La cuenta det(1 − g) sigue bien dentro de su clase.
- El mínimo de tres clases compartidas no distingue D = 4: la salida del programa da también tres en D = 8 (R10793).
- Sección 7: decía que al romper la supersimetría el giro deja de sumar cero y las tres clases se mezclan. En nuestras cuerdas no pasa (R10904).
