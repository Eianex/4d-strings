- **Eslabón de la ley:** pasos 1 y 2 («cada lado gira punto a punto») y el lenguaje del paso 3 (lo que paga la materia). **Decisión en 4D que cambia:** qué frases del relato de referencia se pueden usar sin aviso.
- **Impuesto:** lo mismo que en los tres informes revisados, y dos hipótesis que estaban calladas (abajo).
- **Deducido:** R14441 aguanta con la izquierda girada; el giro local aguanta en cuatro dimensiones, pero por el segundo camino, no por el primero.
- **Seguir o cerrar:** se cierran las tres revisiones. El 4 no sale de ninguna.

# core-review12: segunda lectura de tres resultados

> **Nota del 31 de diciembre de 2026, integración 91.** Registrado como R14620 a R14627. Al integrar se ha repetido solo `signs`, misma salida; de las lecturas se ha leído la salida guardada.

## Una página para el propietario

**1. Las 70 cuerdas parecidas a M56. *Los números aguantan; la frase no.***

He repetido las 82 lecturas con el programa corregido: **ninguna diferencia**. Salen 6 y 0.

Pero «6 cuerdas guardan el protón, no 21» está mal dicho. La cuenta va por pasos:

1. En **21** cuerdas hay una regla que frena al protón. *Eso no ha cambiado.*
2. En 15 de ellas esa regla obliga a dejar **partículas de más sin masa**. Por eso caen, no por el protón.
3. Quedan **6**. En tres de ellas también falta masa para alguna pareja, probados ya *todos* los casos, no doce.
4. Quedan **3**. En ninguna aparece un punto de equilibrio. *Es una búsqueda, no una prueba.*

**Frase buena:** *«en 6 de 70 hay una regla que frena al protón sin estropear lo demás a primera vista, y ninguna pasa todos los filtros».*

**2. Lo que paga un quark. *Aguanta.***

Un quark o un leptón gasta 1/8 en girar y 1/24 en su carga común: 1/8 + 1/24 = 1/6. Faltaba comprobar la cuerda cuyo otro lado también gira, como M1. **No cambia nada:** el precio se paga en un solo lado, y el otro no entra en la cuenta.

**3. ¿Gira cada lado punto a punto? *Aguanta, con un arreglo.***

- *¿Es un círculo?* No. Que el gravitón toque la cuerda en un punto dice algo de *una* partícula. Que ese trozo gire a *todas* lo dice la relatividad.
- **El arreglo.** El argumento del gravitón no sirve en nuestras cuatro dimensiones si solo se miran vibraciones físicas. Allí hay que usar el otro: cerrar la cuerda con un giro pequeño. Le faltaba un paso, y lo he puesto.
- *Lo que se supone entonces:* que se puede girar **un trozo** de cuerda.
- *El empujón* es de verdad otra cosa: el gravitón tocado en un punto no lo ve.

**Confianza:** *lo primero, calculado; lo demás, a mano. Misma línea y mismo modelo que los autores: no es una revisión de fuera.*

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R14620 a R14639, solo propuestas. Mi derivación de los puntos 2 y 3 se guardó antes de abrir las pruebas: [core-review12-derivation.md](core-review12-derivation.md) (commit 3b1550c7).

## 1. `core_filter70.py`

### 1.1 Repetido

`build` (40 s) y `again` (unos cuatro minutos), un proceso, sobre las **82 lecturas** (81 de las 70 cuerdas, más M56). Comparado campo a campo con `core_m1mark_filter70.json`: relojes por nombre y recuento de cada filtro, **0 diferencias**. No se ha cambiado ninguna tolerancia.

*Matiz al encargo:* `core-m1mark` sí había repetido las 82 tras el primer arreglo, y solo 7 tras el segundo. Quien no las repitió fue la integración 89. Ahora están las 82 con los dos arreglos.

### 1.2 Lo que era una muestra y ya no lo es

El programa mira como mucho 12 juegos de campos por protección. Un «ninguno» con 12 de 288 no es un «ninguno». Con [core_review12.py](../scripts/core_review12.py) `all` los he mirado todos:

| Lectura | Regla | Casos | Parejas sin masa |
|---|---|---:|---|
| 60 | trialidad bariónica y leptónica | 52 | 14 en los 52 |
| 62 | trialidad bariónica | 96 | 15 en los 96 |
| 78 (M58) | trialidad bariónica y leptónica | 288 | 11 en 96, 17 en 192 |
| 49 | trialidad bariónica | 72 | 12 en los 72 |
| 49 | trialidad bariónica y leptónica | 288 | **0 en los 288** |
| 45 | paridad de materia | 104 | **0 en los 104** |
| 23 | trialidad bariónica y leptónica | 180 | **0 en 124**; 7, 12 o 20 en 56 |

Las tablas de R14367 no cambian. *La muestra acertó.* «Sin masa» es por cargas y reloj, a cualquier orden.

### 1.3 ¿Es «guarda el protón» la lectura correcta? No

El filtro corregido exige cuatro cosas: (a) una regla de orden 2 o 3 igual en las tres familias; (b) que las parejas se puedan casar hora a hora; (c) D = 0 por cargas y sin fuerza de más; (d) que las parejas d de más no rompan el protón.
El arreglo que lleva de 21 a 6 está en (b). Con paridad bariónica, `u d d`, `Q Q Q L` y `u u d e` siguen prohibidos: *el protón está guardado, y sobran dos dobletes de carga ±1/2 sin masa*.

En el otro sentido, «guarda» también dice de más:

| Regla | Lecturas | Q L d | u d d | Q Q Q L | u u d e |
|---|---|---|---|---|---|
| Trialidad bariónica y leptónica | 23, 49, 60, 78 | no | no | no | no |
| Trialidad bariónica | 49, 62 | sí | no | no | no |
| Paridad de materia | 45 | no | no | **sí** | **sí** |

La 45 quita solo la desintegración rápida, igual que M56. Con toda pareja pesada y protección completa quedan **dos**, 23 y 49, y ninguna tiene punto de equilibrio conocido.

### 1.4 ¿Escapa la paridad bariónica con un reloj de cuatro?

*Era mi objeción:* el programa solo mira órdenes 2 y 3. Un reloj de cuatro horas podría actuar como paridad bariónica sobre lo conocido y dar ±i a los dobletes de más; entonces +i se casa con −i. **No escapa.**

1. Un reloj exacto no puede cambiar la suma de fases de los dobletes débiles (R14240).
2. Una pareja con masa aporta g y −g: cero, sea cual sea el orden.
3. Lo conocido, con paridad bariónica: tres L y dos Higgs con fase −1, cinco dobletes. (−1)⁵ = −1.
4. Con la leptónica: tres L. (−1)³ = −1. No cierra en ningún caso.

Luego el 0 de R14367 para esas dos paridades **vale para toda ampliación**, no solo para orden 2. *Hipótesis: reloj exacto, sin axión que lo mueva (R14244).* Los relojes de 6, 9 y 12 horas de esas cuerdas siguen sin mirar.

### 1.5 El último filtro

Repetido `full`, D = 0 del grupo entero y F de tres campos, en las tres lecturas que llegan:

| Lectura | Casos que pasan D | Juegos de campos | Punto común de D y F |
|---|---:|---:|---|
| 23 | 116 (132 antes de corregir) | 58 | ninguno |
| 45 | 56 | 28 | ninguno |
| 49 | 288 | 144 | ninguno |

*Es el mismo buscador con los mismos arranques: reproduce, no demuestra.* El «0 de 70» descansa en estas tres búsquedas; para las otras 67 cuerdas basta el filtro por cargas.

**Veredicto: 6 y 0 aguantan. Cae la frase «guardan el protón, no 21».**

## 2. R14441 con la izquierda girada

**Aguanta, con dos precisiones de redacción.** Mi prueba, en corto:

1. Un fermión sin masa no tiene a la derecha ni osciladores ni momento. Solo cargas: t − 1/2 en un plano girado t, ±1/2 en uno quieto. *Esto no mira a la izquierda.*
2. Si la clase gira a la derecha, la suma es q = ±1/2: con tres planos girados, los t suman 1 o 2; con dos, suman 1; con uno es imposible.
3. Si no gira a la derecha, puede salir q = ±3/2. Los dos estados tienen manos opuestas y fases exp(±iπn), con n entero: **iguales**. El vacío, los puntos fijos y el momento izquierdo les dan lo mismo a los dos. Se unen al mismo contenido izquierdo, gire o no. Mano neta cero.

*La prueba del autor es la misma.* Le faltaba decir que «sin girar» incluye las clases en que gira **solo la izquierda**. Ahí el paso 3 también vale.

**Segunda ruta para M1,** que tiene supersimetría en el espacio: el fermión de todo multiplete con mano tiene carga derecha ±1/2, con cualquier lado izquierdo. M1 gira a la derecha (1, 1, −2)/6 y (1, −1, 0)/3; las dos suman cero con los mismos signos.

**Precisiones.**

- *«Con signos adecuados»* debe decir **los mismos signos en todas las operaciones**. Escrito operación por operación es más débil. En la práctica no cambia: en grupos de dos giros que conmutan, de orden 2, 3, 4, 6, 8 y 12 y compatibles con una red, siempre hay signos comunes (`core_review12.py signs`, exacto). Giros que no conmutan: sin mirar.
- *«Todo fermión de una mano paga 1/6»* es una frase sobre la mano **neta**.

**Límites:** campos interiores libres, nivel árbol, sin masa. No he construido una cuerda sin supersimetría con los dos lados girados para verlo en números.

## 3. core-local

### 3.1 ¿Es circular? No

| | Dice algo de | De dónde sale |
|---|---|---|
| «El gravitón se emite en un punto» | un estado | a cada estado de una superficie local le toca un operador local |
| «Ese trozo local es el giro propio» | **todos** los estados | acoplo universal del gravitón blando: relatividad e invariancia de las amplitudes |

La parte trivial es «local entra, local sale». La que no lo es, la segunda fila. **La premisa es más débil que la conclusión, pero no es gratis:** es «la superficie es local», que ya estaba en la lista. Llamarla hipótesis aparte la cuenta dos veces.

*Un término que faltaba nombrar.* Al orden siguiente cabe también un operador interior de peso (1, 1), sin X. Su residuo no lleva el momento de la otra partícula; el acoplo universal pide que se anule. El argumento sigue.

*El reparto por lados* no lo da el gravitón, que solo ve j₀ + j̄₀. Lo dan los pesos (1, 0) y (0, 1), con normas positivas y energías separadas. El autor lo dice bien.

### 3.2 Dónde falla el camino A: D = 4

El §3.1 del informe lo reconoce en una línea, y **ni su página para el propietario ni el resumen lo recogen**. Con solo vibraciones físicas, la emisión es un punto si q⁺ = 0. Entonces q₁² + q₂² = 0, y con dos direcciones la única polarización que queda es q_i q_j: puro cambio de coordenadas. *No informa de nada.*

En D = 4 el camino A necesita la superficie covariante. Y allí el mismo argumento da **todas** las componentes, también las de empujón. Luego «giros sí, empujones a medias» no describe el camino A: mezcla los dos lenguajes.

### 3.3 El camino B sostiene el resultado en D = 4

Cerrar la cuerda con un giro t no usa el gravitón ni D. *Le faltaba un paso:* que el coste h(t) vaya como t². Se afirma y no se prueba. Se puede:

1. Se calienta la cuerda y se cuenta cada estado con peso cos(2πts), s su giro propio (s y −s salen igual, y no hay término en t). En un interior compacto ⟨s²⟩ es finito. Por tanto, la suma cambia en orden t².
2. Leída en la otra dirección, esa suma es la de la cuerda cerrada con giro t. El estado más bajo es único y está separado del resto. Su energía no puede cambiar a orden t sin que cambie la suma. Luego **h ≤ C t²**.
3. Al revés: ∂D_t, dividido por su norma √(2h), es un campo de peso 1, y su efecto sobre una partícula de giro s es de orden t s/√h. Tiene que ser finito. Luego **h ≥ c t²**.

Las dos juntas dan un límite finito y no nulo de ∂D_t/t: la corriente. Para las posiciones ⟨s²⟩ por estado no está acotado, el punto 1 falla y sale t. *Encaja con su tabla.* El paso al límite es un argumento físico, no un teorema.

**Lo que se supone:** que se puede cerrar con cualquier giro pequeño, es decir, girar *un trozo*. Es la versión débil de «local»; la fuerte, la corriente, se deduce. No es circular, y no sale de la relatividad sola.

### 3.4 ¿Es el empujón otra cosa? Sí

- *Por qué el punto no lo ve.* El empujón difícil, J^{i−}, entra multiplicado por q⁺ o por la polarización +, y las dos son cero cuando la emisión es puntual. Con q⁺ ≠ 0 la cuerda se parte en dos trozos de longitud finita.
- *El espectro tampoco lo da.* Si K es un empujón que cierra, U K U⁻¹ también, con U cualquier cambio que respete energías y giros. U puede no ser local. *Solo las uniones deciden.*
- *Límite:* no tengo una cuerda con giros locales y empujón sin densidad. «Separado» quiere decir «ninguno de los dos caminos lo da», no «se ha visto fallar».

**Veredicto: aguanta con estas hipótesis:** superficie local en la que se puede girar un trozo, interior compacto, un vacío, normas positivas. En D = 4 por el camino B, o por el A con superficie covariante.

**Frase que se puede usar:** *«Si se puede girar un trozo de cuerda, cada lado lleva su propio giro punto a punto. El empujón punto a punto se pone aparte.»*

`core-timelike` (sin revisar aquí) dice deducir el empujón por el camino covariante, a cambio de limitar las reglas de la superficie.

## 4. Correcciones propuestas

| Dónde | Dice | Debe decir |
|---|---|---|
| PROGRESS, 30 de diciembre, tabla de correcciones y entrada 24; #857, integración 89 | 6 de 70 guardan el protón, no 21 | 21 tienen una regla que lo frena; en 6 esa regla deja casar todas las parejas hora a hora; en 3 todas pueden pesar; 0 pasan todo |
| R11902 | «some protection of the proton…» | añadir: el recuento exige parejas casadas hora a hora; la lectura 45 solo quita la desintegración rápida |
| R14367 | «the 82 readings were not run again» | repetidas, 0 diferencias |
| R14441 | «with suitable signs» | «with the same signs in every operation»; izquierda girada: prueba leída por un segundo lector |
| R14521 (propuesta) | giro local desde el gravitón | añadir: en D = 4, solo en la superficie covariante |
| R14522 (propuesta) | coste t² = corriente | añadir que h = O(t²) sale de ⟨s²⟩ finito y un vacío único |

## 5. Registro propuesto

- **R14620** (numerical): All 82 readings of core_filter70.py with both corrections reproduce the stored counts with no difference; 6 strings have a rule against proton decay with harmless pairs matched hour by hour, 3 allow a mass for every extra pair, none passes every filter
- **R14621** (numerical): In readings 60, 62 and 78 no set of even fields, all looked at and not 12, gives every extra pair a mass
- **R14622** (symbolic): No extension of baryon or lepton parity to higher order that acts the same on the known particles lets every extra weak doublet be massive, because the known doublets alone give phase -1
- **R14623** (symbolic): R14441 holds with the left side also turned: the massless right state of a fermion does not see the left, and the two states with common charge +-3/2 have equal phases under every operation, so they join the same left content
- **R14624** (symbolic, exact enumeration): For two commuting crystallographic right turns of common order 2, 3, 4, 6, 8 or 12, if every element has some signs with a whole sum then all share the same signs
- **R14625** (heuristic): A local graviton vertex does not contain the locality of the own spin: the universal soft coupling supplies it; in D = 4 with physical vibrations only the argument is empty, because the only polarisation left is pure gauge
- **R14626** (heuristic): For a compact interior with one vacuum the cost of closing with a small own turn t is bounded above and below by multiples of t^2, so the current exists; positions escape because their spread of turn is not bounded per state
- **R14627** (heuristic): A pointlike graviton in light-cone language couples to the hard boost only through q^+ or the plus polarisation, both zero, so the local density of the own boost is a separate hypothesis

Dependencias: R14620 y R14621 de R14367 y R14368; R14622 de R14240 y R14244; R14623 de R14441 y R10902; R14625 a R14627 de R14520 a R14525. Quedan libres R14628 a R14639.

## 6. Qué se ha ejecutado y qué no

- **Repetido:** `core_filter70.py build`, `again` (82) y `full` (lecturas 23, 45 y 49); `core_review12.py all` y `signs`; salida en [core_review12.txt](../data/core_review12.txt); `ruff` en el archivo nuevo.
- **No repetido:** `core_mattercost.py` y `core_local.py`; los números de M59 (R11904).
- **No abierto:** arXiv:1610.03481 ni el resto de artículos que cita core-local. El acoplo universal lo uso como conocido.
- Misma línea y mismo modelo que los autores.

## 7. Siguiente paso

Corregir la frase del protón en la próxima integración. Para la ley: que el segundo lector de `core-timelike` mire si «girar un trozo» se puede sustituir por algo observado; hoy es lo más débil que queda en los giros.

**Mapa:** ninguna cuerda cambia de estado. M59, en reserva.
