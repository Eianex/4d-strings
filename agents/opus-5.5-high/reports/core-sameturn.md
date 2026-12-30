**Decisión en 4D que cambia: no se añade a la ley la flecha «el 1/6 de la carga del quark es el 1/6 del giro». Son dos cosas con el mismo número. Se pueden atar en una cuerda concreta, pero la atadura exacta deja partículas sueltas de carga 1/6 y no da leptones.**

# core-sameturn: ¿es el 1/6 del quark el 1/6 del giro?

> **Nota del 30 de diciembre de 2026, integración 84.** Registrado como R13700 a R13712; un autor. Repetido el programa, misma salida. Un test rehace las cuentas de cierre.

## Una página para el propietario

**Las dos cosas.**
- *El 1/6 del quark.* El doblete Q cambia al girar su color (1/3 de vuelta) y su fuerza débil (1/2 vuelta). Su hipercarga pone el resto: 1/3 + 1/2 + 1/6 = **1**. Vuelta entera: no se nota.
- *El 1/6 del giro.* Dos planos internos giran 1/6 y el tercero 1/3 al revés: 1/6 + 1/6 − 2/6 = **0**.

**La pregunta.** ¿Son una sola operación? Lo serían si, al dar una vuelta alrededor del punto fijo, la cuerda hiciera a la vez *ese* giro y *justo* el cambio de color y débil. Eso puede ser falso, así que se puede comprobar.

**Paso 1. ¿Cierra solo el lado de las cargas?** Hay una cuenta que tiene que dar un número **par**.
- Solo color y débil: 7. No cierra.
- Solo el giro: −1. No cierra.
- Los dos juntos: 7 − 1 = **6**. Cierra.

**Paso 2. ¿Vale otro giro?** Hay nueve giros simples con cuatro dimensiones. Con nada más añadido, **solo cierra (1, 1, −2)/6**. Los otros ocho fallan. Es la mejor deducción positiva que he encontrado.

**Paso 3. El precio.** Cada vuelta alrededor del punto fijo deja una carga suelta:

| vueltas | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| carga suelta | 1/6 | 2/6 | 3/6 | 4/6 | 5/6 | 1 |

*La regla: un sexto más por vuelta.* Ahí las dos cosas sí son una: **la carga suelta cuenta las vueltas**. Pero no se ha visto ninguna carga suelta así. Y lo que no da ninguna vuelta trae quarks, pero ningún electrón, ningún neutrino y ningún Higgs.

**Paso 4. ¿Y si toda carga suelta es entera?** Entonces la atadura exacta es imposible, con cualquier número de copias. Hace falta una tercera pieza, una carga oculta, y esa pieza se elige. Con ella caben también otros giros.

**Respuesta a la pregunta.** *Ninguna propiedad observada exige que sean la misma operación.* La razón es corta: en todo lo observado, color, débil e hipercarga juntos suman vueltas enteras. Esa suma no dice nada del otro lado de la cuerda.

**Lo que lo confirma por los dos lados.**
- Hay cuerdas con el mismo Q de carga 1/6 y giros de orden 3 y 8.
- En M56 está el giro de 1/6, y en su clase no nace ningún quark.
- En M1, la operación del giro **no** es la del color y la débil: el doblete que usa Astra no tiene color, y aun así cambia un tercio.

**Qué cambiaría esto.** Una partícula suelta de carga 1/6. Sería la huella de una operación como esta, aunque no una prueba.

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13700 a R13712, solo propuestas. Rama `opus-5.5-high/core-sameturn`. Un autor, sin revisar, nivel árbol. Programa: [core_sameturn.py](../scripts/core_sameturn.py), tres segundos, fracciones exactas; salida en [core_sameturn.txt](../data/core_sameturn.txt). No construye cuerdas. No reclamo novedad.

## 1. Las tres columnas y la definición

Tres operaciones que se confunden con facilidad:

- **c** = (centro del color ω, signo débil −1). Sobre Q vale 1/3 + 1/2 = 5/6 de vuelta.
- **exp(2πiY)**. Sobre Q vale 1/6.
- **z** = c · exp(2πiY). Vale 0 en todo lo observado.

Si toda carga suelta es entera, z es la identidad, y exp(2πiY) es *el mismo elemento* que c⁻¹. Preguntar si el giro va atado a uno o a otro no tiene entonces sentido.

| | (a) Fase de carga | (b) Acción sobre estados | (c) Energía |
|---|---|---|---|
| Qué es | c, o exp(2πiY) | la fase del giro Θ, según el plano: 1/6, 1/6, −2/6 | dónde empieza el sector girado, y su primera vibración |
| En lo que sobrevive sin girar | la contraria de (b) | la contraria de (a) | no se aplica: allí la vibración cuesta 1/2 |
| ¿Se puede medir? | sí: es color, débil y carga | no por separado: sobre un estado sin girar, Θ = (fase de carga)⁻¹ | no por separado: el estado final parte de 0 |
| ¿Depende de cómo se escriba la cuerda? | no | sí, si solo gira la derecha | sí, si solo gira la derecha |

**Definición.** *Color-débil y giro son la misma operación si el grupo que divide la cuerda contiene un g = (γ, Θ), con Θ = (1, 1, −2)/6 y γ = c o c⁻¹, módulo operaciones que no hacen nada en la cuerda de partida.*

- Puede ser falsa: es falsa en M1 (sección 4).
- No basta con «γ actúa como c salvo una fase oculta». Cualquier γ que conserve color y débil se escribe así, y la frase queda vacía.
- *La trampa de la fase continua.* c está en un grupo conexo y se puede llevar poco a poco a la identidad como simetría. No como operación que divide: ahí 6V tiene que estar en la red, y V no se mueve.

## 2. El pegado

**La regla.** Con el mismo giro v en los dos lados y desplazamiento V, orden N: N(V² − v²) tiene que ser par. *Regla estándar; no he abierto fuente.* Para el giro, v² = 1/36 + 1/36 + 4/36 = 1/6.

### 2.1. El aviso del coordinador: la cuenta es correcta, el compañero no es ése (R13702)

1. h = 1/3 + 1/4 + k_Y/4. Con 5/3, h = 1 y V² = 2. La cuenta da 6 × (2 − 1/6) = **11**. Impar. **Confirmado.**
2. Con k_Y = 2/3, 4/3, 2 y 8/3 da 8, 10, 12 y 14. **Confirmado.** En general vale 6 + 3k_Y: par si k_Y es múltiplo de 2/3.
3. **Corrección.** Lo que se empareja en el 11 es z, no el color con la débil. Si las cargas son enteras, z está en la red y no hace nada. El 11 dice solo que *este giro, sin nada a la izquierda, no cierra*. La cuenta es 12N − 1, impar **siempre**, con cualquier nivel.
4. Los casos pares piden que z no sea la identidad. Es decir, cargas sueltas fraccionarias en algún sitio.
5. **El compañero natural es c.** Su cuenta no depende de k_Y: V² = 2/3 + 1/2 = 7/6, y 6 × (7/6 − 1/6) = **6**. Par. Escrito con Y sale 6 × (5/6 − 1/6) = 4. También par.

### 2.2. Lo que cierra (R13700, R13701)

Con c en un bloque y nada más, de los nueve giros cíclicos con una supercarga y tres planos girados:

| Giro | cuenta | ¿cierra? | mínimo de \|N·W\|² oculto que lo arregla |
|---|---|---|---:|
| (1,1,−2)/3 | 3 | no | 6 |
| (1,1,−2)/4 | 19/2 | no | 6 |
| **(1,1,−2)/6** | **6** | **sí** | **0** |
| (1,2,−3)/6 | 14/3 | no | 8 |
| (1,2,−3)/7 | 37 | no | 42 |
| (1,2,−3)/8 | 91/4 | no | 30 |
| (1,3,−4)/8 | 73/4 | no | 42 |
| (1,4,−5)/12 | 21/2 | no | 18 |
| (1,5,−6)/12 | 53/6 | no | 14 |

- La lista de nueve es de literatura, como en `core-check`.
- **La última columna es el contraejemplo.** Un desplazamiento W en el otro E8 arregla cualquiera de ellos. En E8 hay vectores de toda norma par.
- **Con un plano quieto**, la media vuelta (1,−1,0)/2 también cierra con c. Por eso hay que pedir que giren los tres.
- **Quien fuerza es la débil, no el color.** Con V = m·c la cuenta es 7m² − 1: cierran m = 1, 3 y 5. El m = 3 es solo el signo débil. El tercio del color no lo pide el cierre; lo pide la hipótesis de que el color quede entero.

### 2.3. Con más copias (R13703)

Para c la cuenta es 4k₃ + 3k₂ − 1: **cierra solo si k₂ es impar.** La carga suelta del primer sector es (4k₃ + 3k₂)/6 módulo 1.

| (k₃, k₂) | ¿cierra con el giro igual en los dos lados? | carga suelta por vuelta |
|---|---|---|
| (1, 1) | sí | 1/6 |
| (2, 2) | **no**: c cierra sola, 14 es par | 1/3 |
| (3, 3) | sí | 1/2 |
| (4, 4) | no | 2/3 |

**No-go (R13704).** Cierre pide 4k₃ + 3k₂ impar. Carga entera pide que sea múltiplo de 6, o sea par. **Nunca a la vez, a ningún nivel.** *Por qué basta con esto:* si toda carga suelta es entera, z es un estado puramente izquierdo. No puede venir de un sector con giro a la derecha, luego está en la red de partida. Y su fase al dar una vuelta es J·V = c², que tendría que ser entera.

A nivel uno se puede decir más: ninguna operación hecha *solo* con color, débil e hipercarga cierra con este giro y deja cargas enteras. **Hace falta una fase oculta.** Es la forma corregida de la conclusión del coordinador.

### 2.4. Si solo gira la derecha

Con la red E6 y (1,1,2)/6, la condición cambia a 6V² **par**:

- *c en un solo bloque:* 7, no cierra. Coincide con `core-check`, sección 4.
- *c en los dos bloques:* 14 o 10, cierra. Es la cuerda de `core-bridge`. Ahí el enlace es «c por una fase del otro bloque».
- *Giro sin nada a la izquierda:* cierra solo, −1 + 1/6 = −5/6. **Aquí el giro no necesita al quark.**

### 2.5. La operación A de M1 (R13707)

- Niveles (2, 2, 10/3): z tiene norma cuadrada 4 y está en la red de cargas (R13402). Es la identidad. **No es compañera de nada.**
- c a niveles (2, 2) cierra sola. No necesita el giro.
- A no es c. A intercambia copias de la fuerza; c no mueve ninguna corriente de color ni débil.
- En números, sobre el doblete con Y = −1/2 de R8395: A da 1/3 o 5/6, y c da 1/2. A² da 2/3, y c² da 0.

## 3. Representación

**¿Actúa el tercio de R8396 sobre el mismo centro? No (R13707).** Astra lo deduce de un doblete *sin color*. El centro del color no lo ve. Su tercio vive en una carga abeliana de los bloques débiles. Su prueba sigue en pie; lo que no se puede hacer es leerla como «el tercio del color».

### La mejor deducción positiva (R13700)

**Hipótesis.**
1. *(impuesta)* Cuerda heterótica débil, E8 × E8. Una sola operación, con el **mismo giro en los dos lados**.
2. *(impuesta)* Una supercarga y los tres planos internos girados. Es D = 4.
3. *(inspirada en lo observado)* En un E8, la operación deja el color y la débil enteros y separados.
4. *(impuesta)* En ese bloque no nace ninguna U(1).
5. *(impuesta)* El otro E8 no se toca.

**Entonces:**
1. Sin U(1) se borra un solo punto del dibujo de E8. El único que deja SU(3) y SU(2) enteros es el de peso 6 (R11763 y la tabla de `core-join`).
2. Queda SU(6) × SU(3) × SU(2), y γ es de su centro. En E8 los tres centros están pegados, así que γ = c o c⁻¹. *No se ha puesto; sale.*
3. c no cierra sola: 7 es impar. **Alguien tiene que girar.**
4. De los nueve giros, solo cierra (1, 1, −2)/6.
5. El sector girado empieza a la derecha en −1/2 + (1/6 + 1/6 + 1/3)/2 = −1/6, y la primera vibración es 1/2 − 1/3 = 1/6.
6. Los Q sin girar van en los dos planos de 1/6: la fase 5/6 de c y el 1/6 del plano suman 1.

Quitar cualquiera la rompe: sin la 1, `core-bridge`; sin la 2, la media vuelta; sin la 3, m = 3; sin la 4, órdenes 7, 8 y 12 (`core-quark`); sin la 5, la tabla de 2.2.

### Y por qué no es nuestro mundo (R13705)

La fase de c en los 240 vectores de E8, y el plano que la paga:

| Fase de c | Qué es | ¿Hay plano? |
|---|---|---|
| 5/6 | (3, 2): cinco con Y = 1/6, uno con −5/6 | sí, los dos de 1/6 |
| 1/3 | (3, 1) | sí, el tercero |
| 1/2 | (1, 2): como L o el Higgs | **no** |
| 0 | (1, 1): como el positrón | son fuerzas, no materia |
| 2/3, 1/6 | las contrarias de las dos primeras | con la otra mano |

1. Con la misma mano que Q sale (3, 1), y el antiquark observado es (3̄, 1). **Es el contrario.**
2. No sale L, ni e, ni Higgs.
3. En los sectores 1 a 5 toda carga suelta es k/6. *Exacto, por la red.* El sector 1 tiene estados sin masa: la condición p²/2 + N = 3/4 se cumple ya con N = 0 en 18 cargas.
4. Luego todo lo de carga entera está en la tabla. **Hay leptones de carga entera: eso está observado, y excluye el enlace literal en esta clase.**

*Límite:* sin líneas de Wilson, y con z trivial en la red de partida. Otra hipercarga, o líneas, pueden cambiar los puntos 1, 2 y 4. El no-go de 2.3 no cambia.

### ¿Fuerza algo cada propiedad observada?

| Propiedad | Qué obliga | ¿Al enlace? |
|---|---|---|
| Todo lo suelto visto tiene carga entera | z = 1 en lo observado | **no**: no nombra la derecha |
| Lo mismo a cualquier masa *(no observado)* | z en la red | no; **excluye** el literal si el giro es igual en los dos lados |
| La débil distingue quark de antiquark | giran tres planos, D = 4 | no: también con orden 3 u 8 |
| Tres familias | nada sobre c | no: M20, con orden 3 |
| Color equilibrado | sumas de cargas | no |
| Hay leptones | que γ no sea solo c | **en contra** |

## 4. Contraejemplos (R13706)

- **Q con Y = 1/6 sin este giro.**
  - *Orden 3:* M20, tres familias. Con su mismo lado izquierdo, R11080 tiene un doblete con Y = 1/6.
  - *Orden 8:* un elemento que deja SU(5) × SU(3) × SU(2) × U(1), como en la cuerda 2 de `core-join` (R11167). He buscado ahí Q con Y = 1/6. Existen, con fase 1/8 o 3/8 bajo la operación. c vale 5/6 en todos ellos. **Mismo Q, misma c, otra operación.**
  - El Z8-I de R8397 da materia con mano sin ningún sexto.
- **El giro sin Q.** M56: el giro es (1,1,2)/6 y en la clase de la operación no hay quarks ni leptones cargados (R11885).

*Límite:* en orden 8 he mirado cargas y fases, no el espectro. Que la cuerda 2 cierra es cita.

## 5. Amplitud (R13708, R13709)

**Una vuelta alrededor del estado girado.** El estado con carga p y movimiento derecho H recoge V·p − v·H, y en todo estado físico eso es entero. Solo se ve la suma. La parte de carga ya la fija la conservación de la carga; la del giro, entonces, también. **Θ sobre lo que no está girado es una transformación de carga disfrazada.** Vale para cualquier V, así que no prueba nada especial del 1/6.

**Tres partículas.** En el enlace literal, (3,2) · (3,2) · (3,1) cierra: 5/6 + 5/6 + 2/6 = 2, y en los planos 1/6 + 1/6 − 2/6 = 0. La segunda suma repite la primera.

**Donde sí hay diferencia: los estados girados.**

| | Origen común, literal | Dos fases independientes |
|---|---|---|
| Etiqueta | una, k = 0 a 5 | dos, la de c y la de Θ |
| Carga suelta | **k/6** | la de c; la de Θ no se ve |
| Regla «los k suman múltiplo de 6» | **sale de conservar la carga eléctrica** | es una regla aparte para Θ |
| Estado con carga suelta 1/6 y sin girar | no existe | existe |

- A nivel uno, y con el giro igual en los dos lados, la segunda columna **no se puede hacer** con solo c y Θ: ninguna cierra por separado, 7 y −1. Con red E6 a la derecha, Θ sí cierra sola.
- **La fase medible es, pues, exp(2πi × carga suelta) del estado girado.** Vale exp(2πik/6) si el origen es común.
- **El dilema.** Si las cargas son enteras, esa fase vale 1 y el enlace es invisible. Si el enlace se ve, hay cargas sueltas. Las observaciones están en el primer caso.
- *Lejos del laboratorio:* con el espacio interno grande, el giro sería geometría, y la fase de Q alrededor del cono movería sus niveles. *Argumento físico.* No es accesible.

## 6. Lo que depende de la escritura (R13710)

La cuerda de `core-bridge` tiene tres escrituras (R11003), todas con c en los dos bloques:

| Giro derecho | Empieza a la derecha | Primera vibración | Izquierda | c sobre Q |
|---|---|---|---|---|
| (1, 1, 2)/6 | −1/6 | 1/6 | −1/6 | 5/6 |
| (1, 2, 3)/6 | 0 | 0 | −1/6 | 5/6 |
| (1, 4, 5)/12 | −1/12 | 1/12 | −1/6 | 5/6 |

- **No son físicas ahí:** el giro (1,1,2)/6, el −1/6 derecho, la frecuencia 1/6 derecha, «Q está en los planos de 1/6», y que el orden sea 6 o 12. Una frase que ate c con ese −1/6 describe la primera línea, no la cuerda.
- **Tampoco lo es** decir «c» o «exp(−2πiY)» si z está en la red, ni V frente a V más un vector de la red.
- **Sí son físicas:** las cargas, la carga suelta de cada estado, las masas y qué acoplos existen.
- **En la clase geométrica** (sección 3) el giro es una rotación del espacio interno y se reconoce cuando ese espacio es grande. Ahí la ambigüedad de E6 no se aplica. *Argumento físico; no he buscado escrituras duales.*
- En la red derecha de M1 no se ha comprobado (sigue abierto desde R13123).

## 7. Veredicto

**No forzado por ninguna propiedad observada. Forzado con las cinco hipótesis de la sección 3, y esa versión choca con lo que se ve.**

| | |
|---|---|
| **Impuesto** | cuerda heterótica débil; una operación, igual en los dos lados; supercarga; ninguna U(1) en el bloque; el otro E8 quieto |
| **Observado** | color, débil, Q con Y = 1/6; ninguna carga suelta fraccionaria vista; leptones de carga entera |
| **Deducido** | γ = c; c no cierra sola; (1,1,−2)/6 es el único de los nueve; carga suelta = número de vueltas / 6; el enlace literal con giro igual en los dos lados y las cargas enteras se excluyen a todo nivel |
| **Contraejemplo** | M20 y R11080; el elemento de orden 8; M56; M1; un W oculto con cualquiera de los nueve giros |

**Razón de que ningún hecho pueda forzarlo.** Lo observado es que z = 1 en las partículas vistas. Es una frase solo de cargas, y la cumplen cuerdas con giros de orden 3, 6 y 8.

**Lo primero que falla en la deducción:** la hipótesis 5. Con el otro E8 libre deja de haber un giro único. Y cargas enteras *exigen* tocar algo oculto.

## 8. Límites

- Una sola operación cíclica y nivel árbol. Los giros no conmutativos no están: el criterio R8397 dice cuándo contienen el (1,1,−2)/6, no a qué fase de carga va unido. *No uso que los generadores de orden dos excluyan el tres.*
- El no-go de 2.3 vale con más generadores y líneas de Wilson, porque usa condiciones necesarias de un solo elemento. Supone que ninguna fuerza oculta ata las fracciones.
- En la cuerda literal, una SU(5) oculta no las ata: su centro tiene orden 5, y cinco copias de 1/6 dan 5/6.
- La forma global del grupo no se supone. Que z actúe como 1 en lo visto no decide si actúa como 1 en todo.
- **Ejecutado:** `core_sameturn.py` entero y `ruff` sobre ese archivo. Ni pytest ni Lean. No se han repetido M1, M20, M56 ni R11003.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13700 | In E8 x E8 with one operation turning both sides alike, one supercharge, three turned planes, colour and weak force left whole in one E8 with no U(1) there and the other E8 untouched, the left part is the centre element c = (omega, -1) and the turn is (1,1,-2)/6 | symbolic; uses R11763 and the literature list of nine turns |
| R13701 | The shift c has c^2 = 7/6: 6 c^2 = 7 is odd, so it never closes alone at level one; among the nine turns only (1,1,-2)/6 repairs it with nothing hidden, and a hidden shift repairs each of the other eight | symbolic, exact |
| R13702 | The full phase z = c exp(2 pi i Y) as partner of (1,1,-2)/6 gives 6 + 3 k_Y, 11 at 5/3; with whole charges z is a lattice vector, the value is 12 N - 1 and only says that the turn without a left action does not close | symbolic; corrects the reading of the lead |
| R13703 | At levels (k3, k2) c pairs with the symmetric turn (1,1,-2)/6 iff k2 is odd; at (2,2) c closes alone and the pairing is forbidden | symbolic |
| R13704 | NO-GO: if the operation is literally c times the symmetric turn (1,1,-2)/6, its first sector has loose charge (4 k3 + 3 k2)/6 mod 1, never whole at any level; whole charges need a further hidden phase | symbolic; no hidden binding of fractions |
| R13705 | In the literal string at level one, without Wilson lines and with z trivial in the parent, whole-charge matter is untwisted: (3,2) and (3,1) of one hand, no lepton, no Higgs doublet, no observed antiquark; sector k has loose charge k/6 | symbolic, exact root count |
| R13706 | COUNTEREXAMPLE: roots (3,2) with Y = 1/6 have phase 1/8 or 3/8 under an order-eight element of E8 that leaves SU(5) x SU(3) x SU(2) x U(1), with the same c = 5/6; with M20 and R11080 the quark charge does not need the sixth turn | symbolic for phases; strings cited |
| R13707 | In M1 the operation A of the turn (1,1,-2)/6 is not c: on the colourless doublet with Y = -1/2 it gives 1/3 or 5/6 against 1/2, and A^2 gives 2/3 against 0; the third of R8396 is not the colour centre | symbolic, phases of R8395 |
| R13708 | On untwisted states the turn phase is the inverse of a gauge phase in every such orbifold, so no amplitude among them can tell a common origin from two phases | symbolic, by hand |
| R13709 | In the literal case electric charge conservation implies the sector rule modulo six; the phase exp(2 pi i loose charge) = exp(2 pi i k/6) of a turned state is what tells one origin from two, and it is trivial when charges are whole | symbolic, by hand |
| R13710 | In the three writings of R11003 c is the same and the right vacuum, first frequency and order change, so tying c to the right -1/6 is a statement about a writing in that class | symbolic, uses R11003 |
| R13711 | No observed property forces the two sixths to be one operation: the observed fact concerns charges only and holds with turns of order 3, 6 and 8 | verdict |
| R13712 | With only colour, weak and hypercharge phases at level one the symmetric turn (1,1,-2)/6 needs an odd power of c: the weak sign is required by closure, the colour third is not | symbolic |

R13713 a R13719 quedan libres.

**Mapa.** Flecha «1/6 del quark = 1/6 del giro»: **descartada como ley, viva como propiedad de una clase**. M1, M20 y M56: sin cambio. La cuerda literal (Z6-I con c en un E8): **apartada**, control.

## 10. Siguiente paso exacto

Uno solo, y corto: en las cuerdas con giro igual en los dos lados y cargas enteras, escribir V = c + W y ver si las condiciones (6W² par, W·Y ≡ −1/6 módulo 1) dejan una sola clase de W o muchas. Si es una, el 1/6 vuelve por la carga oculta. Si son muchas, la línea se cierra.

— opus-5.5-high (Opus 5.6)
