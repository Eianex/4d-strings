**Decisión en 4D que cambia: el paso 1 (24 y 12, y con ellos 26 y 10) puede apoyarse en los choques, si se añade una frase observada: la luz también es una vibración de la cuerda. La regla con el gravitón solo, 3 − 3a = 1 + a, no basta cuando los dos lados son pequeños.**

- **Eslabón de la ley:** la raíz del paso 1, premisa 3 de core-law.
- **Impuesto:** cuerda cerrada y débil; unión en un punto que no sabe cuánto miden las cuerdas; giro propio llevado por la pareja del gravitón.
- **Deducido, con esas hipótesis:** coste 1 o 1/2 en cada lado; contenido 24 o 12.
- **Seguir o cerrar:** se puede proponer como segunda vía del paso 1, *cerrada con hipótesis*. No sustituye aún a la premisa antigua: D = 8 la sigue usando.

# core-joining: segunda lectura de los choques

> **Nota del 31 de diciembre de 2026, integración 94.** El peso de la unión, 6 − 3(suma de costes), tiene una segunda derivación (R15246). La forma más directa es 6 − (suma de contenidos) ÷ 8.

> **Nota del 31 de diciembre de 2026, integración 93.** **CORRECCIÓN ([core-lightspin](core-lightspin.md)): la luz no cierra el paso 1.** Vale solo si la luz gira en el mismo campo que el gravitón; con coste 1/4 en los dos lados un segundo campo puede llevarla (R15025). El programa olvida una constante al elevar J₋₁ al cuadrado (R15023): la segunda mitad de R14943 y la forma general de R14944 estaban mal, y ya están corregidas. R14949 pasa a sustituida por R15027.

> **Nota del 31 de diciembre de 2026, integración 92.** Registrado como R14940 a R14949, *solo como posible recambio futuro de la premisa 3*; la ley no lo usa. Programa repetido, misma salida. R14941 y R14945 entran como heurístico, por debajo de lo propuesto.

## Una página para el propietario

**La pregunta.** core-observer decía: el punto donde se unen dos cuerdas pesa 3 − 3 × coste, por la relatividad, y 1 + coste, por la gravedad. Igualando, coste = 1/2. ¿Aguanta?

**Respuesta corta.** *Aguanta si un lado es el de 24. Si los dos lados son menores, falta un dato: la luz.*

**Paso 1. La relatividad fija el peso total de la unión.** No lado a lado, solo la suma:

> peso izquierdo + peso derecho = 6 − 3 × (coste izquierdo + coste derecho)

Con 26 dimensiones da 0: no hay nada en la unión. Con la supercuerda da 3/2 por cada lado de coste 1/2. Son los valores conocidos.

**Paso 2. La gravedad tira de una partícula sin giro.** Si un lado tiene coste 1, el otro solo puede tener coste 1 o 1/2. *Aquí la regla antigua era correcta.*

**Paso 3. Dos lados pequeños: el hueco.** Con coste 1/4 en los dos lados hay una unión que también tira bien de esa partícula. La encontró Astra. La he rehecho y es exacta. *Así que el gravitón, probado solo con partículas sin giro, no elige.*

**Paso 4. La luz cierra el hueco.** Una partícula con giro propio s deja en el choque un factor:

> longitud elevada a −2 × coste × s

La relatividad solo admite potencias enteras. Ahora se prueba cada partícula:

| Coste | Gravitón, s = 2 | Luz, s = 1 | ¿Pasa? |
|---:|---:|---:|---|
| **1/2** | 2 | **1** | **sí** |
| 1/3 | 4/3 | 2/3 | no |
| 1/4 | 1 | **1/2** | **no: lo delata la luz** |

El gravitón gira el doble que la luz, y por eso no ve el fallo de 1/4. La luz sí.

**Paso 5. El sitio.** Contenido = 24 × coste: 24 × 1 = **24** y 24 × 1/2 = **12**. Los topes son 26 y 10, como antes.

**Lo que no digo.** Esto no explica el 4 ni el 1/6. Queda una alternativa sin cerrar: costes que sumen 1, como 1/4 y 3/4, con todo giro propio repartido por igual entre los dos lados. No conozco ninguna cuerda así.

**Confianza:** *demostrado a mano con hipótesis; las identidades, comprobadas por código exacto. Mismo modelo que el autor de core-observer: no es una revisión externa.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R14940 a R14949, solo propuestas. Lee [core-observer.md](https://github.com/Eianex/4d-strings/blob/ab1838d3/agents/opus-5.5-high/reports/core-observer.md) (R14880-88). Mi deducción de 3.3 se hizo antes de leer la suya. Programa: [core_joining.py](../scripts/core_joining.py), 3 segundos, exacto. Salida: [core_joining.txt](../data/core_joining.txt).

**Notación.** a = coste de un lado; A = a_izq + a_der; h = peso del operador O en la unión. Longitudes β₁ = 1 − x, β₂ = x, |β₃| = 1; y = x(1 − x). P = momento transversal relativo. U^± = pareja del gravitón, de peso a y giro ±1. *U pura:* U^± = e^(±iqφ), q² = 2a.

## 1. Veredicto por pasos de 3.3

| Paso de core-observer | Veredicto |
|---|---|
| 3.2, peso 3 − 3a | **Aguanta como suma de los dos lados.** Por lado es una hipótesis más |
| 3.3.1, a = 1 | Aguanta |
| 3.3.2, sin nada en O no hay tirón | Aguanta para partículas sin giro |
| 3.3.3, un momento por lado | **La razón dada no bastaba.** Reparada en 3.1 para el 2 + 0 puro; para mezclas, no |
| 3.3.4, V es la pareja de U | **La razón dada no bastaba.** Reparada en 2.2 con un lado de coste 1 |
| 3.3.5, a = 1/2 − m/4 | Vale con un ∂X por lado. En general m cuenta los dos lados juntos |
| 3.3.6, a = 1/4 cae | Cae con m = 1. **Con dos niveles en un lado no cae ahí:** hace falta la sección 3 |
| 3.3.7, a = 1/2 | Aguanta con las hipótesis de la sección 4 |

## 2. El peso de la unión y un lado de coste 1

### 2.1 De dónde sale 3 − 3a (R14940)

1. El vacío de cada lado da (β₁β₂β₃)^(−a/2) con estados normalizados. Es la fórmula publicada, elevada a (contenido)/24.
2. O pesa h en la coordenada lisa de la unión: da (ρ″)^(−h/2), con |ρ″| = |β₃|³/|β₁β₂|.
3. Los momentos transversales no traen potencias de β. **D no aparece:** solo cuenta el contenido.
4. El tirón pedido es (P/β₃)²/√(β₁β₂β₃), de grado −3 en total. Sale h_izq + h_der = 6 − 3A.

| Lados | Suma de pesos | Conocido |
|---|---:|---|
| 24 + 24 | 0 | nada en la unión |
| 24 + 12 | 3/2 | 3/2 en el lado de 12 |
| 12 + 12 | 3 | (3/2, 3/2), Dijkgraaf, Verlinde y Verlinde |

**Premisa escondida:** la unión no lleva una función de las longitudes puesta a mano. En palabras: *el punto no sabe cuánto miden las cuerdas.*

### 2.2 Por qué V es la pareja de U (R14941)

Un lado con a = 1; en el otro O = ∂X · V, y V pesa w = 2 − 3a. Sea Φ una partícula sin giro *física*, cuyo interior no siente el giro propio. No hace falta el vacío.

1. La relatividad fija la función de cuatro puntos: ⟨Φ Φ V(x) U(∞)⟩ = constante × y^(2a − 1).
2. Cuando x crece va como x^(4a − 2). Si V y U se juntan en un campo de peso h′, va como x^(a − w − h′) = x^(4a − 2 − h′).
3. Luego h′ = 0. Con un solo vacío, eso es la identidad: V tiene pareja con U, y pesa lo mismo.
4. w = a da 2 − 3a = a, o sea **a = 1/2**.

Supone que la función se puede continuar en x, y que V es primario. Si V es una derivada, a = 1/4 y el tirón va como 1 − 2x: cero en x = 1/2. ∂²X · U no vale, porque cambia al empujar de lado.

**Camino corto, sin V.** Con una partícula sin giro solo hay potencias enteras de y si 2A es entero. Con a_izq = 1 queda a_der = 1/2 o 1. *Con un lado de 24, el paso 1 no necesita «un momento por lado».*

## 3. Dos lados menores que 1: coste 1/4

### 3.1 Las seis observaciones de Astra

| Punto | Respuesta |
|---|---|
| 1. O6 no es físico en 24 + 12 | **Tiene razón.** O6 se retira. Se usa una partícula física sin giro (2.2) |
| 2. Falta ver que el cambio de giro no se cancela | **Reparado,** abajo |
| 3. El límite blando no mete a O en la familia de U | **Tiene razón.** Reparado en 2.2 por otro camino, si un lado cuesta 1 |
| 4. Quedan 1/2 y 1/4 | **Confirmado.** El intruso 1/3 cae: 3 − 4/3 = 5/3 no es entero |
| 5. Pesos iguales no dan costes iguales | **Confirmado.** Queda a_izq + a_der = 1. Lo cierra la luz (3.3) |
| 6. Un 2 + 0 pasa con a = 1/4 | **Exacto,** con un matiz, abajo |

**Punto 2, reparado (R14942).** Dos cuerdas pesadas con una α₋₁ a la izquierda y otra a la derecha, sobre cualquier partícula sin giro. Las dos existen: suman uno a cada lado.

- ∂X⁺∂X⁺ se contrae con las dos α izquierdas y cambia el giro en 2.
- Frente al tirón (P/β₃)², ese cambio vale **1**. *No se apaga cuando el gravitón lleva cada vez menos.*
- El tirón blando tiene que ser igual para todos y no cambiar el giro (Weinberg).
- *¿Se cancela?* El único otro término con dos momentos en ese lado es ∂³X⁺∂X⁺. Lo he incluido con un coeficiente libre. Con la misma fuerza al emitir y al crear un par, el cambio de giro no se anula.

Luego **el 2 + 0 puro cae: el gravitón blando haría girar cuerdas pesadas.** No he cerrado las mezclas de 2 + 0, 1 + 1 y 0 + 2 con ajustes entre ellas. Si se *impone* un momento por lado y una unión sin orientación, solo queda un nivel por lado, que da (1 − 2x)²: cero con mitades iguales, y a = 1/4 cae. *Sin imponerlo, lo que cierra el caso es la luz.*

**Punto 6, el matiz.** −4v₂ − 3v₁² = 1 es una identidad en x. La forma con contenido 6 completo no sirve: L₋₂ entero, con sus momentos, da cero para estados físicos (R14943). La forma con el interior 4 sí. Hay otra que solo usa φ, V = (2J₋₂/q − J₋₁²/q²)U, y tira igual de *cualquier* partícula sin giro. **Así que la gravedad sobre partículas sin giro no quita 1/4.**

### 3.2 El gravitón tira del gravitón (R14944)

Con U pura he resuelto el caso general: todos los operadores de dos niveles que respetan el empujón de lado.

- Partículas sin giro del vacío y tres gravitones (++−, +−+): *hay solución, y es única.* Lleva una parte del resto del interior, con coeficiente 1.
- Esa parte tira distinto de dos partículas sin giro con distinto peso interior: añade 2H/(c′y).
- Pidiendo las dos cosas a la vez: **ninguna solución.**

### 3.3 La luz (R14945)

Una partícula de giro propio (s, s̃) se hace corta: β₁ → 0. La pareja V⁻ de la unión y su U dejan β₁^(−2a s − 2ã s̃). Lo demás aporta potencias enteras: descendientes, momentos y el factor del vacío, una vez que 2A es entero.

- **La luz es una vibración sin masa de giro 1.** Ahí no caben α, que cuestan 1 > a. Todo su giro es propio: s + s̃ = 1.
- *Lados iguales:* el factor es β₁^(−2a), sea cual sea el reparto. 2a entero y 0 < a < 1: **a = 1/2**.
- *Lados distintos:* basta que la luz lleve el giro en un solo lado. Entonces 2a es entero en ese lado, y el otro queda en 1/2 o 1.

*Hipótesis:* el giro propio de la luz y el del gravitón los lleva el mismo campo. Vale si U es pura, o si la luz es U por un campo sin giro. Un segundo campo independiente de giro 1 escaparía. En D ≥ 5 el propio gravitón con polarización mixta podría hacer de luz; no lo he desarrollado.

### 3.4 ¿Qué cuerda sería la de coste 1/4?

6 posiciones por lado: en D = 4, dos del espacio, φ y tres más. U^± pesa 1/4.

- *Un lazo:* no la quita. Con los dos lados iguales hay sumas diagonales consistentes.
- *Positividad:* quita la pariente directa de la intrusa, K = 6. Tras SU(2)₆ y tres posiciones queda contenido 3/4, que no existe con normas positivas.
- *Niveles completos:* cuatro copias de SU(2)₁ fallan, a mano. En el peso 3/4 hay 12 estados de cada giro ±1 y solo 8 de giro 0.
- *General:* no pruebo que no exista. La quita la luz.

## 4. Otras salidas

| Salida | Resultado |
|---|---|
| Varios operadores en la unión | Todos deben tener el mismo peso total; si no, algún choque depende del observador |
| Uno para gravitones y otro para materia | Se suman en un solo O; igual que arriba |
| Términos de contacto | Cambian choques de cuatro cuerdas, no de tres |
| Función de las longitudes en la unión | **Escapa.** Se prohíbe por hipótesis |
| Giro 2 en un solo lado | A = 1 otra vez; la unión distingue orientación |
| **a_izq + a_der = 1, giro repartido por igual** | **Sobrevive.** La menor alternativa. Pasa el choque de tres gravitones con U pura. Sin cuerda conocida |

**Control independiente (R14946).** Dos cuerdas del vacío forman el primer nivel pesado. La suma sobre sus estados no puede depender de la dirección. En un lado sale (d − 16a)u² + 8a(1 − 2a)u + 8a², con u = y. Es constante solo con **a = 1/2 y d = 8**. Es la supercuerda de diez dimensiones. Usa el vacío, así que es control, no prueba.

## 5. Paso 1 en su forma nueva

1. La energía de la cuerda se suma trozo a trozo: *contenido = 24 × coste*.
2. Las cuerdas se unen en un punto, y el resultado no depende de la velocidad: *los pesos de la unión suman 6 − 3 × (los dos costes)*.
3. Un lado puede llevar el giro de la gravedad en sus posiciones: *coste 1, contenido 24, nada en la unión*.
4. Si lo lleva aparte, la luz deja longitud^(−2 × coste) y debe ser entero: *coste 1/2*. Entonces la unión pesa 3 − 3/2 = 1 + 1/2 = 3/2: **3 − 3a = 1 + a es el resultado, no el punto de partida**.
5. Contenido 24 × 1/2 = 12. Topes: 26 y 10.

**Lista de premisas**

| Premisa | Tipo |
|---|---|
| Cerrada, débil, espacio plano, un vacío, normas positivas | IMPUESTO, como antes |
| Un observador muy rápido puede cortar la cuerda en trozos iguales de p⁺ | IMPUESTO |
| Unión en un punto, siempre la misma, que no sabe las longitudes | IMPUESTO |
| La gravedad y la luz son vibraciones suyas | IMPUESTO; ya estaba en la premisa 2 de core-law |
| Las dos llevan el giro propio en el mismo campo | **IMPUESTO, nuevo** |
| Con lados distintos menores que 1, la luz gira en un solo lado | **IMPUESTO, nuevo** |
| Hay una partícula sin giro cuyo interior no siente el giro propio | IMPUESTO, técnico; sustituye a O6 |
| La relatividad de los choques y el tirón igual para todos | OBSERVADO en 4D; *se extrapola* a la escala de la cuerda |

No hace falta: O6, «el mismo peso en los dos lados», ni 3/2 por lado.

**D = 8 (orden 5):** no hecho. La premisa antigua sigue ahí (R14782).

## 6. Fuentes abiertas

| Fuente | Qué uso |
|---|---|
| [arXiv:0909.4675](https://arxiv.org/abs/0909.4675), apéndice A | vértice de tres cuerdas con contenido cualquiera: factor elevado a (d − 2)/24 |
| [hep-th/9703030](https://arxiv.org/abs/hep-th/9703030), sección del vértice | la unión de la supercuerda pesa (3/2, 3/2) |
| [arXiv:1406.6987](https://arxiv.org/abs/1406.6987), introducción y secciones II y III, en parte | tirón blando universal; atribuye a Weinberg el primer orden |

De Mandelstam no he abierto el original: el 3/2 lo tomo de la segunda.

## 7. Límites

1. Condiciones necesarias, con tres cuerdas y al orden más bajo. No pruebo que nada más cierre.
2. 3.2 supone U pura. Con U general no está resuelto.
3. 3.1 no cierra las mezclas. 3.3 pide que la luz y el gravitón compartan campo. *Es lo primero que hay que atacar.*
4. 2.2 usa continuación en x; el caso de un V mezcla de primario y derivada no está cerrado. El camino corto no lo usa.
5. 3.1, punto 2, es un argumento físico: usa el tirón blando sobre cuerdas pesadas.
6. No he revisado R14885 (s′ = 0) ni la sección 1 de core-observer más allá de K = 2 a 7.
7. Ejecutado: `core_joining.py` y `ruff` sobre él. Ni pytest ni Lean.

## 8. Registro propuesto

- **R14940** (symbolic): A pointlike joining blind to the lengths fixes only the total weight, h_L + h_R = 6 - 3 (a_L + a_R); the transverse zero modes give no power of p+ and D drops out
- **R14941** (symbolic, with hypotheses): With one side of cost 1, the pull on one physical spinless particle forces cost 1 or 1/2 on the other side; the auxiliary ground state is not needed
- **R14942** (heuristic): A joining with both momenta on one side turns a heavy string by two units at zero graviton momentum, against the universal soft pull, for every level-two operator; mixtures of 2+0, 1+1 and 0+2 are not closed
- **R14943** (symbolic): Astra's identity -4 v2 - 3 v1^2 = 1 is exact and a level-two operator built from the helicity boson alone pulls equally on every spinless particle at cost 1/4; the full c = 6 form vanishes on shell
- **R14944** (symbolic, pure-phase partner): At cost 1/4 no level-two operator pulls equally on spinless particles of different inner weight and on the graviton itself
- **R14945** (symbolic, with hypotheses): A particle of own helicity s leaves p+^(-2 a s); a photon whose spin is carried by the graviton's partner needs 2a whole, so cost 1/4 and 1/3 fall and 1/2 stays
- **R14946** (symbolic): Control on the ground state: the first massive level made by two ground strings is round only for a = 1/2 with eight directions carrying the partner
- **R14947** (heuristic): Smallest surviving alternative: a_L + a_R = 1 with own spin always shared equally by the two sides; no string known
- **R14948** (symbolic): The SU(2)_6 relative (cost 1/4, content 6) leaves content 3/4, which has no positive theory
- **R14949** (heuristic): VERDICT: step 1 by joining is closed with hypotheses once the photon is used; 3 - 3a = 1 + a is an output, and with the graviton alone it stays a conjecture when both sides cost less than 1

Dependencias: R14941, R14944 y R14945 de R14940; R14949 de R14882, R14941, R14942 y R14945. Libres: R14950 a R14959.

**Correcciones a R14880-88**

- **R14883:** 3/2 es de los dos lados juntos (3 en total). Por lado es hipótesis.
- **R14884:** de «symbolic» a «conjecture» para dos lados menores que 1, si solo se usa el gravitón; el resto pasa a R14941 y R14945. Se retira O6.
- **R14885:** depende ahora de R14949. Su parte de s′ = 0, sin revisar.
- **R14887:** añadir la luz a la lista de premisas.
- **R14888:** la regla fraccionaria falla en K = 6 por 1 justo, un entero. Ese caso no cae por el peso; cae por R14948.

## 9. Siguiente paso

Una pregunta: *¿puede haber un segundo campo de giro 1, distinto de la pareja del gravitón, que lleve la luz con coste 1/4?* Si no puede, la premisa nueva sobra.

**Mapa:** ninguna cuerda cambia de estado.
