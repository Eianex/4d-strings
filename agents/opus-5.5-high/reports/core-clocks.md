# core-clocks: ¿cada paso añade la distinción más pequeña que faltaba?

> **Nota del 31 de diciembre de 2026, integración 90.** **PRECISIÓN a R14145:** con un interior abstracto, lo que falta puede no ser una carga (R14544). M1, mirada: todos sus campos con carga nuestra llevan otra (R14552).

> **Nota del 30 de diciembre de 2026, integración 88.** La pregunta de las tres horas o cuatro está cerrada (`core-fourhours`, R14212): los dos se quedan. 4x = 0 supone una hora común a toda la materia y exacta hoy.

> **Nota del 30 de diciembre de 2026, integración 87.** Registrado como R14140 a R14148. Programa repetido, misma salida. *Para leer 2.4:* en la misma tabla, un reloj de seis horas, signo y tercio, tiene 16 soluciones con un solo Higgs si cada clase de partícula lleva su hora. La regla deja fuera el reloj de tres uniforme y solo, no el tercio.

- **Eslabón de la ley:** la cadena entera, 26 → 10 → 4. **Decisión en 4D que cambia:** se deja de justificar el tres con «es el reloj más pequeño». El paso 3 se escribe con la mano y los tres planos.
- **Impuesto:** cuerda cerrada débil, supercuerda a la derecha, izquierda sin girar, y las palabras «más pequeño» y «un reloj nuevo en cada paso».
- **Deducido:** la materia con mano pide un reloj de tres horas o más. Uno de cuatro también sirve, y es el que aparece con medias vueltas.
- **Seguir o cerrar:** la frase **se cierra como ley**; queda como regla para recordar. Sigue abierto por qué las direcciones quietas llenarían el sitio.

## Para el propietario

**La idea.** Un reloj clasifica las partículas. En cada choque, las horas suman cero.

1. **Reloj de una hora:** no distingue nada.
2. **Reloj de dos:** bosón 0, fermión 1. El contrario de 1 es 1, porque 1 + 1 = 2, que vuelve a 0.
3. **Reloj de tres:** fuerza 0, materia 1, antimateria 2. Aquí 1 y su contrario ya son distintos.

**¿Es el tres el más pequeño?** Como reloj nuevo y aparte, sí. Pero hay otra manera: partir en dos cada hora del reloj que ya teníamos.

| Hora | Reloj de cuatro | Qué es |
|---|---|---|
| 0 | fuerza | bosón |
| 1 | materia | fermión |
| 2 | Higgs | bosón; es su propio contrario |
| 3 | antimateria | fermión |

Par es bosón e impar es fermión: hace los dos trabajos a la vez. Un signo y un tres juntos necesitan 2 × 3 = 6 horas; este, solo 4.

**No es un juego de números.** Sale entero en una cuerda sin supersimetría con media vuelta en los tres planos. La razón es el espín: al girar media vuelta, un fermión avanza un *cuarto*.

**Nuestro mundo encaja mejor con el cuatro que con «toda la materia en la hora 1» de un reloj de tres.**

1. La masa del top junta dos materias y un Higgs: 1 + 1 + Higgs.
2. La del bottom junta dos materias y el Higgs contrario: 1 + 1 − Higgs.
3. Al sumar las dos, el Higgs se va: 1 + 1 + 1 + 1 tiene que ser 0.
4. Con cuatro horas, 4 vuelve a 0. Con tres, 4 es 1: las propias masas romperían ese reloj.

*Un reloj de tres con horas distintas para cada partícula, o ya roto, sigue siendo posible. En M56 está roto.*

**¿Y las dimensiones?** Hay dos cuentas distintas:

| | Tres planos que giran | El techo: 24 ÷ maneras de cerrar |
|---|---|---|
| Signo y tercio | 8 − 6 = 2 → D = 4 | 24 ÷ [(1 + 2) × (1 + 3)] = 2 |
| Reloj de cuatro | 8 − 6 = 2 → D = 4 | 24 ÷ [(1 + 2) × 2] = 4 |

La primera da D = 4 con cualquiera de los dos relojes. La segunda es un máximo, y con el tres se llena justo. **La flecha que falta:** nada conocido obliga a llenarlo.

**Lo que queda en pie:** *la materia que no es el espejo de su antimateria hace girar tres planos, y quedan 8 − 6 = 2.* Eso no elige entre tres y cuatro horas. La mano se midió en 4D: une dos hechos, no explica el 4.

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. Un autor, sin revisar, nivel árbol. Programa: [core_clocks.py](../scripts/core_clocks.py) (4 segundos); salida: [core_clocks.txt](../data/core_clocks.txt).

## 1. Primera lectura de core-otherthree

Rehecho desde cero, sin usar su programa.

### 1.1 (a) «La materia con mano tiene una clase distinta de su opuesta»: se sostiene, con hipótesis

**Prueba.**

1. Una cuerda con los dos lados racionales empareja una a una las clases izquierdas x con las derechas, y el contrario va con el contrario.
2. En la heterótica las cargas están a la izquierda. La mano de un estado con masa cero, espín 1/2 y cargas p está entera a la derecha.
3. Sea x = −x. La clase derecha es entonces su propia contraria. Tiene tantos estados de mano + como de mano −, a la misma energía.
4. El número neto con cargas p es la suma, sobre las clases, de (estados izquierdos con p) × (mano neta de la derecha). Las clases con x = −x aportan cero. ∎

**Las fuerzas llevan clase 0:** su lado derecho es la vibración del espacio, que está en la clase del vacío. Si el vacío es único, su pareja izquierda también lo está.

**Tres precisiones al enunciado R14101:**

- *«En cualquier cuerda cerrada» es demasiado.* Hace falta que un solo lado lleve las cargas y el otro la mano. En las de tipo II hay además vectores del sector RR, con espín en los dos lados, que no están en la clase 0. No son candidatas nuestras.
- *Racional.* No cubre un toro de tamaño cualquiera.
- *«Lleva una carga central de orden mayor que 2» solo vale si las clases se suman como horas.* Pasa con la izquierda sin girar. En general x ≠ −x puede darse **sin ningún reloj**. Ejemplo de álgebra: SU(3) de nivel 4 sin su centro. El 10 y su contrario son clases distintas y ninguna carga aditiva los separa. **M1 gira la izquierda:** su materia tiene clase distinta de la opuesta, pero que eso sea un reloj *no está demostrado*. Corrige el §6 de aquel informe.

### 1.2 (b) «El compañero del tres está fuera del color, la débil e Y»: se sostiene, con hipótesis

Determinante rehecho. J = color + débil + Y tiene cuadrado k_Y/2 + 1/2 + 2/3 y debe ser par, 2n. Sale 3k_Y = 12n − 7. No es múltiplo de tres, así que el bloque se separa en todo lo que toca al tres. ∎

**Se puede decir más (R14141).** 12n − 7 tampoco es múltiplo de **dos**. Con cargas enteras, *ningún* reloj hecho de doses y treses cabe dentro de nuestras tres fuerzas. También el de cuatro es una carga de fuera. Con cargas sueltas en medios, esto último ya no vale.

**Lo que se impone:** nivel 1, izquierda sin girar, y que las cargas libres sean enteras *a cualquier masa*. Lo observado solo llega a las masas alcanzadas.

### 1.3 Un aviso que cambia la frase

Con giro solo a la derecha, tres clases no bastan: ninguna materia con mano y sin masa cabe en menos de 27 (R14103, rehecho). El reloj literal «0, 1, 2» no existe solo. Son tres a la vez, por lo menos.

## 2. El reloj de cuatro

### 2.1 Una sola media vuelta en los tres planos

Fases de los 16 estados derechos: cada plano girado media vuelta da −1 a un vector e i o −i a un espinor.

| Hora | Derecha | E8 → SO(10) × SU(4) |
|---|---|---|
| 0 | 2 bosones: el espacio | (45, 1) + (1, 15): fuerzas |
| 1 | 4 fermiones de una mano | (16, 4) |
| 2 | 6 bosones: los planos | (10, 6) |
| 3 | 4 fermiones de la otra mano | (16, 4) opuestos |

- **La cuarta clase es su propio contrario.** Lleva el 10 de SO(10), donde está el doblete de Higgs. No puede tener mano neta. Su término natural es 16 × 16 × 10: 1 + 1 + 2 = 4, que vuelve a 0. Es el de las masas.
- **Su cuadrado es el signo** en los estados sin girar: hora impar es fermión.
- Una cuerda así ya consta: R11480, orden 4, con nada girado bajo cero, y mano en R11482. Aquí solo rehago las horas de los estados sin girar.

Con giros de un cuarto, (1, 1, 2)/4, y supersimetría la tabla izquierda es la misma (R11166). La hora ya no dice bosón o fermión, porque cada partícula tiene compañera.

### 2.2 Dos medias vueltas

Uso la cuerda NAHE, conocida: SO(10) × SU(4)³ × E8 y 48 familias (R1110). Todas sus operaciones son de orden dos. Horas del tipo de un estado con mano:

| Hora | Estados sin masa |
|---|---|
| 0 | 632 vectores y sus compañeros |
| 1 | 128 fermiones, **todos de una mano** |
| 2 | 60 fermiones de cada mano, y sus escalares |
| 3 | 128 fermiones, todos de la otra |

Los 768 estados con mano llevan un reloj de **orden exactamente cuatro**. (a) se cumple.

**¿De dónde sale el cuatro si todo es de orden dos?** En la clase cerrada con una media vuelta sobrevive el espinor de *un* plano. La otra media vuelta lo gira, y un espinor girado media vuelta da i o −i. **Dos por espín y dos por media vuelta: cuatro.** No entra ningún primo nuevo. Es R11163 y R12189 visto en las cargas izquierdas.

Hay tres relojes así a la vez, uno por cada clase girada.

### 2.3 Qué significa «más pequeño»

| Qué se cuenta | Con el tres | Con el cuatro | Gana |
|---|---|---|---|
| Horas del reloj de la mano | 3 | 4 | tres |
| Horas en total, con el signo | 2 × 3 = 6 | 4 | cuatro |
| Factor que se añade al reloj anterior | × 3 | × 2 | cuatro |
| Clases mínimas con materia sin masa, cota | 27 | 4² = 16 | cuatro |
| Clases mínimas encontradas | 27 | 64 | tres |

*La cota: si x tiene orden n y energía entera, hay al menos n² clases. En el tres sube de 9 a 27 porque el exponente es impar, con el giro solo a la derecha.*

El resultado depende de lo que se cuente. «Más pequeño» es una elección, no una propiedad física. **No encuentro una razón física para «reloj nuevo y aparte».**

### 2.4 Las masas y las horas (R14144)

**Regla de cuatro materias.** Sean todas las materias de la misma hora x. El término del up da Hu = −2x. El del down, Hd = −2x. Tras encenderse el Higgs, el reloj sobrevive solo si una rotación de hipercarga lo compensa. Hu y Hd tienen hipercargas opuestas, así que hace falta Hu + Hd = 0. Luego **4x = 0**. Como x ≠ −x, x tiene orden cuatro. ∎

**Horas distintas para cada partícula, un solo Higgs.** Pido clase no nula en todas y contraria distinta en la materia. Es lo que impone una izquierda sin girar, si las fuerzas de fuera no llevan cargas de quark, leptón o Higgs.

| Reloj | Soluciones | Con toda la materia igual |
|---|---|---|
| 2, 2 × 2, 2 × 2 × 2 | 0 | 0 |
| **3** | **0** | **0** |
| **4** | **4** | **2: horas 1, 1, 1, 1, 1 y Higgs 2** |
| 5 | 24 | 0 |
| 6 | 16 | 0 |
| 3 × 3 | 336 | 0 |

**El primero que admite un solo Higgs es el de cuatro.** Es el centro de SO(10), *conocido*. García-Etxebarria y Montero ([arXiv:1808.00009](https://arxiv.org/abs/1808.00009), solo el resumen) relacionan un Z4 así con los 16 fermiones por familia, y la trialidad bariónica con un número de familias múltiplo de 3. No he leído si sus hipótesis valen aquí.

**Límite.** A escala de la cuerda puede haber dos Higgs distintos, que se mezclan al encenderse valores. Eso rompe el reloj de tres sin contradicción. La regla no refuta el tercio. Refuta «fuerza 0, materia 1, antimateria 2» como cuenta **exacta y uniforme** hoy.

## 3. De los relojes a las dimensiones

### 3.1 Del reloj a una operación: sí hay flecha (R14143)

**Toda partícula cargada sin masa es una fuerza de otra cuerda, la de antes de girar.** *Hipótesis:* izquierda sin girar y los dos lados escritos como redes.

1. La partícula es un vector (p, r) de una red par y autodual Γ, con p² = 2.
2. Sea n el orden de su clase: n p está en las cargas de las fuerzas, y ninguno menor.
3. Tomo los vectores de Γ con producto entero con p, y les añado (p, 0). Sale otra red par y autodual, Γ′. *Es la construcción habitual de redes vecinas.*
4. En Γ′, (p, 0) es una fuerza. (0, r) queda solo a la derecha: si la partícula es un fermión, es una supercarga.
5. Se vuelve a Γ con una operación de orden n. Actúa sobre p y sobre r con la misma hora. ∎

Es decir, **cada quark es el compañero de una fuerza que la operación apartó**. Un reloj de n horas y una operación de orden n son lo mismo. En la cuerda NAHE, al deshacer el reloj de un tipo, SO(10) × SU(4) vuelve a ser E8 (*comprobado*). Son dos medias vueltas, pero cada tipo ve *un* cuarto.

### 3.2 La cadena, con cada hipótesis

| Paso | Enunciado | Tipo |
|---|---|---|
| 1 | La materia con mano tiene hora x ≠ −x | deducido de la mano, §1.1 |
| 2 | Hay una operación de orden n = 3, 4… | deducido, §3.1 |
| 3 | No deja ningún plano interno quieto a la derecha | deducido, R11161 y R12280 |
| 4 | Son tres planos: quedan 8 − 6 = 2, D = 4 | deducido; el 8 viene de la supercuerda |
| 5 | Hay ψ maneras de cerrar: 1 + p para un primo; (1 + 2) × 2 para cuatro | aritmética |
| 6 | **Cada dirección quieta paga 1/24 en cada manera** | deducido, si los bloques cierran salvo fases |
| 7 | Solo la cuerda sin girar empieza bajo cero, con −1 | **impuesto** |
| 8 | (D − 2) × ψ ÷ 24 ≤ 1, luego D − 2 ≤ 24 ÷ ψ | deducido de 5, 6 y 7 |
| 9 | Se llena: D − 2 = 24 ÷ ψ | **sin razón conocida** |

- **Dónde las clases pasan a ser direcciones.** En el paso 3 → 4, por la derecha: la fase de un espinor es la semisuma de los giros de los planos. Ahí basta x ≠ −x; el número de horas no entra. Y en el paso 6, por la izquierda, pero solo como techo.
- **El 1 + 3 no son las horas.** Son las maneras de poner el reloj en los dos círculos del toro: 3 × 3 − 1 = 8 parejas no nulas, que por parejas opuestas son 4.
- **Con cuatro horas sobra sitio:** 2 × 6 ÷ 24 = 1/2. D = 4 cabe, pero no llena.
- **El techo no habla de nuestros candidatos.** M30, M43 y M51 incumplen el paso 7. El camino de la derecha sí vale para ellos.

**La flecha que falta, en una línea:** *nada obliga a que las direcciones quietas llenen el techo.*

## 4. La carga de más

**4.1 Existe (R14145).** Sin masa, p² = 2. Lo que ponen color, débil e Y es como mucho 6/5 con k_Y = 5/3, y menos con los otros k_Y permitidos. El resto, 4/5 o más, son otras cargas. Basta nivel 1, izquierda sin girar y cargas enteras; ni la mano ni el tres hacen falta. *En M1 no está probado:* el resto puede no ser una carga.

**4.2 ¿Puede conservarse exactamente?**

- *Con un portador sin masa.* La cuerda lo permite: con la izquierda sin girar, toda carga nace con uno, y convive con la gravedad. **Los experimentos no**, si actúa sobre la materia corriente. MICROSCOPE da η = (−1,5 ± 2,3 ± 1,5) × 10⁻¹⁵ ([arXiv:2209.15487](https://arxiv.org/abs/2209.15487), resumen). Para una fuerza de largo alcance ligada a B − L estimo a mano una intensidad menor que unas 10⁻²⁵. La cuerda pide del orden de 0,5. El portador tiene que ser pesado.
- *Con un portador pesado.* ATLAS excluye uno de E6, el Z′ψ, por debajo de 4,5 TeV ([arXiv:1903.06248](https://arxiv.org/abs/1903.06248), resumen). Otros acoplos tienen otros límites.
- *Solo las horas.* Pueden quedar exactas aunque la fuerza desaparezca, si todos los campos encendidos tienen hora 0, salvo una rotación de hipercarga. Entonces deben cumplir la regla de §2.4. En M56 no quedan.

**4.3 Qué se vería con un reloj de cuatro exacto y un solo Higgs.**

- La masa de Majorana del neutrino, L L H H, suma 2 en las cuatro soluciones: **prohibida**. No habría desintegración doble beta sin neutrinos. Límite actual: más de 3,8 × 10²⁶ años ([arXiv:2406.11438](https://arxiv.org/abs/2406.11438), resumen). Verla rompería el reloj de cuatro y dejaría solo su signo.
- El protón queda permitido (QQQL = 4) si leptones y quarks tienen la misma hora, y prohibido por QQQL si tienen horas opuestas. Límite: más de 2,4 × 10³⁴ años en e⁺π⁰ ([arXiv:2010.16098](https://arxiv.org/abs/2010.16098), resumen).

*Es una consecuencia condicional, no una predicción de la ley.*

## 5. Veredicto

| | |
|---|---|
| **Impuesto** | «más pequeño», «un reloj aparte», nada girado bajo cero, techo lleno |
| **Observado** | fermiones; el quark no es el espejo de su antiquark; up y down con masa |
| **Deducido** | x ≠ −x; una operación de tres horas o más; tres planos; D = 4; una carga de más a nivel 1 |
| **Contraejemplo** | media vuelta en tres planos y dos medias vueltas: D = 4 y mano, con relojes de cuatro y sin ningún tres |

**La frase es una regla para recordar.** Falla en «más pequeño», no en la mano. Forma honesta del paso 3: *«la distinción nueva es la mano; cuesta tres planos; quedan dos direcciones»*. El reloj puede tener tres horas o cuatro.

## 6. Límites

- Un autor, sin revisar. Pruebas a mano; las tablas, por programa exacto, salvo la pertenencia a la red, redondeada con control.
- No he repetido las listas de 1636 cuerdas de core-otherthree. Mi control de (a) es una cuerda de otro programa, con 768 estados.
- §2.1 lista solo los estados sin girar.
- El 16 de §2.3 es una cota; no conozco una cuerda que llegue.
- Los artículos: solo resúmenes.

## 7. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14140 | Review of R14100-R14103: they hold with hypotheses; R14101 needs charges on one side and hand on the other and rational sides, and 'central charge of order larger than two' only when the left classes add like hours (left side not turned), so it is not proved for M1 | symbolic, second derivation, same model |
| R14141 | At level 1 with whole free charges the block of colour, weak and Y has determinant 12 n - 7, prime to 2 as well as to 3: no clock made of twos and threes lies inside our charges | symbolic |
| R14142 | COUNTEREXAMPLE to 'three is the smallest': one half turn of the three planes gives force 0, matter 1, a self-opposite Higgs-like class 2 and antimatter 3, with odd hours exactly for fermions among the unturned states; with two half turns the 768 handed states of the NAHE string have clocks of order exactly four | symbolic and numerical |
| R14143 | With an unturned left side every massless charged fermion whose class has order n is the gaugino of another string, from which its own string is recovered by an operation of order n; for handed matter n >= 3 | symbolic, written proof; one string checked |
| R14144 | If all matter has the same hour x and both up and down quarks have mass, 4x = 0 for the hour to survive: a uniform clock of three is broken by our own masses, one of four is not; with one Higgs, no zero class and handed classes different from their opposites, no clock of three works and four is the first that does | symbolic, enumeration |
| R14145 | At level 1 with an unturned left side and whole free charges, colour, weak and Y supply at most 6/5 of the length squared 2 of a massless quark or lepton, so each one carries at least one more charge | symbolic |
| R14146 | An exact clock of four with one Higgs forbids the Majorana mass LLHH in all its four solutions and allows QQQL in two | symbolic, conditional |
| R14147 | The count of classes becomes a count of directions through the right spinors (three planes, 8 - 6 = 2), whatever the number of hours; on the left, D - 2 <= 24 / ways is only a ceiling (2 for sign and third, 4 for the clock of four) and no reason is known for filling it | symbolic, rests on R11161, R11285, R12280 |
| R14148 | Verdict: 'each step adds the smallest new distinction' is a mnemonic, not a law | verdict |

R14149 a R14159 quedan libres. **Mapa:** ningún modelo cambia de estado.

## 8. Comprobaciones y siguiente paso

- Corrido: `core_clocks.py` con sus cinco partes; `ruff` sobre ese archivo. Ni pytest ni Lean.
- Un resumen de arXiv, el de MICROSCOPE, lo abrió un agente auxiliar, en contra del encargo. No intervino en nada más.
- **Siguiente paso, uno:** en M1, ver si las clases de la izquierda girada se suman como horas, y de cuántas. Decide si su materia tiene un reloj o solo una clase distinta de la opuesta.
