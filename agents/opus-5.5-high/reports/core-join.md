**Decisión en 4D que cambia: la ley sigue teniendo dos piezas. Un solo hecho observado da D = 4 y pide una operación de orden 3 o más. No da el 3, ni el escalón 1/3, ni el elemento exp(2πiY). El 3 entra con una segunda frase, «la operación más corta que sirve», que es impuesta.**

> **Nota del 30 de diciembre de 2026, integración 68.** «Orden» quiere decir aquí orden **sobre los espinores**. Media vuelta en los tres planos tiene orden 2 sobre las posiciones y 4 sobre los espinores, y separa las dos manos sin conservar ninguna supercarga (R11825).

> **Nota del 30 de diciembre de 2026, integración 72.** «El 3 es la operación más corta que sirve» vale si se pide *una sola* operación. Dos medias vueltas que conmutan también separan materia de antimateria (R12189, R12190, `core-halves`; [revisión independiente de Astra, R8391](https://github.com/Eianex/4d-strings/issues/1118)).

# core-join: ¿un solo hecho observado da el 4 y el 3?

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11160 a R11171, solo propuestas. Rama `opus-5.5-high/core-join`. Un autor, sin revisar, a nivel árbol. Programa: [core_join.py](../scripts/core_join.py), once segundos; salida en [core_join.txt](../data/core_join.txt).

## 1. En una página

**El hecho.** Lo llamo (B): *a igual mano, la fuerza débil distingue el quark del antiquark.* Ya se sabía que (B) deja D = 4 con cualquier lado izquierdo, con las hipótesis de R11086. La idea a probar era que también trajera el 3.

**Lo que sale bien: por qué dos no basta.** La operación de la cuerda multiplica cada estado por una fase. Por pasos:

1. **Orden 1.** La fase es 1. No distingue nada.
2. **Orden 2.** La fase es −1. Distingue bosón de fermión. Pero −1 es su propio inverso, y la antipartícula lleva la fase inversa: 1/(−1) = −1. **No puede distinguir una partícula de su antipartícula.**
3. **Orden 3.** La fase es un tercio de vuelta. Su inversa es dos tercios de vuelta, que es otra. **Es el primer orden que puede.**

**Y al orden 3 el resto sale solo.** A la derecha, cada mano lleva cuatro estados internos, con cuatro fases. Pido que las cuatro de una mano no sean las cuatro de la otra. Con orden 3 hay una sola solución:

        0, 1/3, 1/3, 1/3

- Los tres planos internos giran por igual, un tercio de vuelta.
- Una de las cuatro fases es 0, así que una supersimetría sobrevive sin pedirla.
- Son 4 = 1 + 3 estados: uno se une a las fuerzas y tres a la materia.

**Lo que sale mal: el orden 3 no está obligado.** El orden 4 también sirve, y usa solo el primo 2. He construido dos cuerdas de D = 4 que lo muestran:

| | Fuerzas en juego | Orden | Materia que distingue de su antimateria | Primer escalón izquierdo |
|---|---|---|---|---|
| Cuerda 1 | SO(10) × SU(4), en cada E8 | 4 | 16 familias netas de SO(10), en cada bloque | **1/4** |
| Cuerda 2 | SU(3) y SU(2) **separados** | 8 | 10 dobletes de quarks netos | **1/4** |

En la primera el color y la débil van juntos dentro de SO(10). En la segunda ya están separados. En ninguna hay un 3 en la operación. Hay además cuerdas publicadas con **tres** familias, SU(3) × SU(2) separados y solo giros de orden 2 y 4 (Z2 × Z2 × Z4, [Faraggi, hep-ph/9210256](https://arxiv.org/abs/hep-ph/9210256)).

**Respuesta en una frase.** (B) da D = 4 y «orden mayor que 2»; que sea 3 pide además «la operación más corta».

## 2. Qué pide (B) al lado izquierdo

**Casi nada que no estuviera ya en la palabra «quark».**

1. Una clase de cargas es distinta de su opuesta si alguna fuerza la distingue. Sirve cualquiera de estas: una carga U(1), SU(n) con n ≥ 3, SO(10) o E6. Un doblete de SU(2) solo no sirve: es igual a su opuesto.
2. El color ya lo hace. Un triplete no es un antitriplete.
3. Las dos cuerdas de D = 6 de `core-anyleft` tienen color y tienen quarks. **La condición izquierda se cumple allí, y (B) falla.** Lo que falla es que la lista de una mano contiene también la clase opuesta.

Por eso (B) no es una condición sobre la izquierda. Es una condición sobre **cómo se pegan las dos manos de la derecha a las clases de la izquierda**.

**¿Qué fuerzas pueden llevar un doblete de quarks así?** Coste de su clase, a nivel 1:

| Fuerzas | Rango | Coste | ¿Distinta de su opuesta? |
|---|---|---|---|
| SU(2) × SU(2) | 2 | 1/2 | no |
| **SU(3) × SU(2)** | **3** | **1/3 + 1/4 = 7/12** | **sí** |
| SU(5), el 10 | 4 | 3/5 | sí |
| SU(4) × SU(2) | 4 | 5/8 | sí |
| SO(10), el 16 | 5 | 5/8 | sí |
| E6, el 27 | 6 | 2/3 | sí |

*Simbólico.* **SU(3) × SU(2) es la más pequeña y la más barata de la tabla**, y es la observada. Es una coincidencia sugerente. No es una deducción: nada obliga a la naturaleza a elegir la más pequeña. Si se admite una carga U(1), SU(2) × U(1) es menor todavía; así se distinguen los leptones.

**El 2 × 3 de la observación.** El doblete de quarks tiene clase 1 para el 3 del color y 1 para el 2 de la débil. Juntas forman una clase de orden 6, y su opuesta es la 5. Eso está medido y no depende de la cuerda. Lo que no está medido es que la **operación** de la cuerda tenga ese orden.

## 3. El enlace entre los dos lados

**Una frase con prueba.** *Las fases de los dos lados tienen que compensarse; una clase izquierda con fase x se une a la mano + si allí está la fase x, y a la mano − si allí está; y las fases de la mano − son las inversas de las de la mano +.*

Consecuencias, para D = 4 y **un solo giro** que actúa sobre una cuerda de partida enrollada en un toro:

1. **Lema.** Las cuatro fases de una mano son las mismas que las de la otra **si y solo si** algún plano interno está quieto.
   - *Prueba.* Las cuatro fases a, b, c, d suman 0. Los giros de los planos son a + b, a + c y a + d, salvo signo. Si un plano está quieto, a + b = 0 y c + d = 0: la lista es a, −a, c, −c, igual a su opuesta. Al revés, si la lista es igual a su opuesta, sus elementos se emparejan en opuestos, o son 0 o media vuelta. Como suman 0, los de media vuelta van en número par. Entonces siempre hay dos que suman 0, y un plano quieto.
   - *Control.* 48 664 giros, sin excepción.
2. **Orden 2 no sirve.** Con fases 1 y −1 la lista es igual a su opuesta. Queda un plano quieto, y con un plano quieto cada estado tiene su gemelo de la otra mano, también en los sectores girados (R2451, de Astra, ampliado en R10729).
3. **Luego (B) obliga a la vez a dos cosas:** los tres planos internos giran, y el orden sobre los espinores es 3 o más. *Simbólico.*
4. **Izquierda y derecha, el mismo número.** Una clase izquierda sin girar que entra con una sola mano tiene fase distinta de su inversa. No puede ser la clase «mitad» de la operación. Con el giro (1, 1, 2)/6 las clases 1 y 4 van con una mano y las 5 y 2 con la otra; la clase 3 no aparece y la 0 va con las dos.

**Lo que no dice el lema.** Que la materia exista. La izquierda tiene que ofrecer un estado sin masa con esa fase. En A₂¹¹ sin desplazar el giro es correcto y la materia no se distingue (R7922).

**¿Solo con dos direcciones transversales?** No del todo. En D = 10 y 6 la inversión de cargas no cambia la mano, y (B) es imposible. En D = 8 sí la cambia. Ahí hace falta lo de siempre: supersimetría (R10729) o anomalías (R8220).

**Con varias operaciones de orden 2.** Dos giros de orden 2 distintos sí dan materia de una mano. No contradice el punto 2: en el sector girado por uno, el otro actúa con fases ±i, que son de orden 4. La regla general es: *si todas las fases son 1 o −1, y cada sector es su propio opuesto, las dos manos llevan las mismas cargas.* Hace falta una fase que no sea real. *Simbólico, a mano: la antipartícula de un estado está en el mismo sector y lleva la fase inversa.*

**Las opciones más cortas,** contando fases sobre los espinores y salvo cambio de mano:

| Orden | Listas posibles | Con supersimetría |
|---|---|---|
| 1 | ninguna | – |
| 2 | ninguna | – |
| 3 | (0, 1, 1, 1) | sí, siempre |
| 4 | (0, 1, 1, 2) y (1, 1, 1, 1) | la primera |
| 6 | cinco, entre ellas (0, 1, 1, 4), que es (0, 1/6, 1/6, 1/3) en giros, y (0, 1, 2, 3) | esas dos |

Son listas de fases. Que exista una red que admita cada una es otra condición. El orden 5 da cuatro listas, pero un giro de orden 5 de una red de seis dimensiones siempre deja un plano quieto. La lista (1, 1, 1, 1) de orden 4 es media vuelta en los tres planos: orden 2 sobre los vectores y 4 sobre los espinores.

## 4. Los contraejemplos

**Cuerda 1.** Izquierda E8 × E8 × D6, derecha D6. Un generador de orden 4, giro (1, 1, 2)/4 solo a la derecha. En cada E8 deja SO(10) × SU(4), sin U(1).

- Fuerzas: [SO(10) × SU(4)]² × SO(12). 888 campos, 512 sin opuesto. Sin anomalía.
- Vacíos izquierdos de g y g²: −1/4 y 0. A la derecha no hay ningún vacío por debajo de cero.
- Por bloque: 2 copias de (16, 4) sin girar y 2 de 16 con el SU(4) del otro bloque. Son 16 familias de SO(10) y ninguna de la mano opuesta.
- En torres, según `core-match` (R11120 y siguientes): 8 de paso 1, −8 de 1/2 y 8 de 1/4. (8 − 4 + 2) ÷ 24 = 1/4. **No hay torre de paso 1/3.**

**Cuerda 2.** Misma red. Un generador de orden 8, giro (1, 2, 3)/8. En el primer E8, el elemento deja SU(5) × SU(3) × SU(2) × U(1).

- 574 campos, 520 sin opuesto. La única anomalía es la de una U(1), con la proporción que un campo B compensa.
- Dobletes de quarks: 11 de una mano y 1 de la otra. **Neto, 10.**
- Vacíos izquierdos de g a g⁴: −1/4, −1/4, −3/8 y −1/2.
- Hay 22 parejas de elementos así. No he quitado las equivalentes.
- No he buscado hipercarga ni familias completas. Es un control, no un candidato.

*Numérico, fases exactas.* Controles que no se usan para construir: cada estado tiene su antipartícula, hay una sola supersimetría y la anomalía se cancela.

**¿Se puede salvar exigiendo color y débil separados a la escala de la cuerda?** No basta: la cuerda 2 los tiene. Y esa exigencia **no está observada**. Se ven separados a las energías medidas; podrían unirse más arriba.

## 5. Qué fija el elemento exp(2πiY)

Los nueve elementos de un E8 que no dejan ninguna U(1), y tres preguntas:

| Orden | Fuerzas | ¿Clase distinta de su opuesta? | ¿SU(3) propio? | ¿SU(2) propio? |
|---|---|---|---|---|
| 1 | E8 | no | no | no |
| 2 | SO(16) | no | no | no |
| 2 | E7 × SU(2) | no | no | sí |
| 3 | SU(9) | sí | no | no |
| 3 | E6 × SU(3) | sí | sí | no |
| 4 | SO(10) × SU(4) | sí | no | no |
| 4 | SU(8) × SU(2) | sí | no | sí |
| 5 | SU(5) × SU(5) | sí | no | no |
| **2 × 3** | **SU(6) × SU(3) × SU(2)** | **sí** | **sí** | **sí** |

La tabla se lee sola, porque las clases de cada fila forman un reloj de tantas horas como el orden:

1. La hora 1 y su opuesta son distintas si el orden es **mayor que 2**. Eso es lo que añade (B).
2. SU(3) propio pide un orden **múltiplo de 3**.
3. SU(2) propio pide un orden **múltiplo de 2**.
4. Las dos últimas juntas dan 6 y una sola fila. **La primera ya sobra.**

Así que en exp(2πiY) la parte de (B) es nula. Todo viene de tres frases: color propio, débil propia y **ninguna U(1) a la vista**. La tercera es la más delicada, porque en la naturaleza sí hay una U(1). Se puede cambiar por «el menor orden posible» (R10885), que también es impuesta.

La observación «una torre de paso 1/n por cada SU(n)» no sirve de puente: `core-match` ya mostró que SU(9) y SU(8) × SU(2) la refutan. Las torres cuentan ciclos, no fuerzas.

## 6. La ley otra vez, en cuatro pasos

| Paso | Impuesto | Observado | Deducido | Contraejemplo si se quita algo |
|---|---|---|---|---|
| 1. Fase 1: 2 + 24 ÷ 1 = 26 | cuerda cerrada | – | 26 | – |
| 2. Fase −1: 2 + 24 ÷ (1 + 2) = 10 | el espín viene de compañeros en un lado | hay electrones | 10; los quarks van en el otro lado | – |
| 3. Una fase distinta de su inversa | un solo giro; y para D = 8, supersimetría o las hipótesis de R8220 | **la débil distingue quark y antiquark** | **D = 4**; giran los tres planos internos; orden 3 o más | D = 6 de `core-anyleft`, sin el hecho |
| 4. La más corta: un tercio de vuelta | **«la más corta»** | – | giro (0, 1, 1, 1)/3, una supersimetría, una dirección quieta por cada tres giradas: 8 ÷ (1 + 3) = 2 | cuerda 1: orden 4. Cuerda 2: orden 8 |

**La regla que lleva de un paso al siguiente:** *añade la fase más corta que distinga algo que antes era igual.* Primero nada. Luego bosón de fermión. Luego materia de antimateria. El siguiente par que habría que separar no se me ocurre, y eso concuerda con que la escalera pare aquí. *Lectura, no demostración.*

**Lo que el paso 4 no da.** Los escalones 1/3 y 1/6 a la izquierda, ni 1/72 y 1/144. Para la lista 1, 1/2, 1/3 y 1/6 sigue haciendo falta exp(2πiY) en los dos E8. La lectura 8 ÷ (1 + 3) es la de `core-top`: aquí se añade de dónde sale su giro, que allí era impuesto.

**Dónde falla la unión, en una frase.** El hecho (B) habla de una fase y su inversa, y para eso el 4 vale igual que el 3.

## 7. Correcciones y límites

- **A la idea del encargo.** «(B) necesita a la izquierda un centro de orden mayor que 2»: cierto si no hay ninguna U(1), pero el color ya lo da en toda cuerda con quarks, también donde (B) falla. No añade nada.
- **«Conjugar cargas cambia la mano solo con dos direcciones transversales»:** también con seis, D = 8.
- **`core-anyleft`, sección 3, punto 2:** no cambia. Encaja con la sección 2 de aquí.
- Un solo generador en el lema. Con giros a la izquierda, el lema de la derecha sigue valiendo; no he revisado R2451 en ese caso y lo cito.
- No cubre D-branas, orientifolds ni acoplo fuerte.
- La cuerda de tres familias de Faraggi se cita por su texto, leído en parte. No la he reconstruido.
- (B) se midió en cuatro dimensiones. Encaja con D = 4; no explica por qué hay cuatro.
- `core_join.py` usa las funciones de red E8 de `core_check.py`. No es un programa independiente de aquel.
- Ejecutado: `core_join.py` con sus cinco opciones y `ruff check` sobre ese archivo. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11160 | For one turn of the three inner planes in D = 4, the four spinor phases of one helicity equal those of the other if and only if an inner plane is still | symbolic; 48 664 turns without exception |
| R11161 | One operation whose phases on the right spinors are only +1 and -1 leaves an inner plane still, so matter and antimatter have equal charges at equal handedness; the observed difference needs order at least three and all three inner planes turned | symbolic, uses R2451 |
| R11162 | At order three on the spinors the only solution is (0,1,1,1)/3: three equal planes and one supersymmetry that is not asked for | symbolic, complete list |
| R11163 | For several commuting operations: if every sector is its own opposite and all phases on massless right states are real, the two helicities carry equal left charges; Z2 x Z2 escapes through phases of order four in its twisted sectors | symbolic, by hand |
| R11164 | The left side of the observed fact is already contained in the word quark: the D = 6 strings R11080 and R11081 have colour triality and fail it; the fact restricts how helicities are glued to left classes | symbolic |
| R11165 | Among SU(3) x SU(2), SU(4) x SU(2), SU(5), SO(10) and E6 at level 1, the quark doublet costs least (7/12) and needs the least rank in SU(3) x SU(2) | symbolic |
| R11166 | COUNTEREXAMPLE: one operation of order four with SO(10) x SU(4) in both E8 and the turn (1,1,2)/4 on D6 is a consistent D = 4 string with 16 net families of each SO(10), first left step 1/4 and no tower of step 1/3 | numerical |
| R11167 | COUNTEREXAMPLE: one operation of order eight with the turn (1,2,3)/8 on D6 gives a D = 4 string with SU(3) and SU(2) as separate forces and ten net quark doublets: the prime 3 is not needed | numerical |
| R11168 | Of the nine E8 elements without U(1), a class different from its opposite needs order above two, an own SU(3) a multiple of three, an own SU(2) an even order; the last two already single out exp(2 pi i Y) | symbolic, complete list |
| R11169 | The observed fact does not give the left step 1/3 nor the element exp(2 pi i Y); the law keeps two pieces | symbolic, by R11166 and R11167 |
| R11170 | With the extra sentence 'the shortest operation that works' the same fact gives the turn (0,1,1,1)/3 and the count 8/(1+3) = 2, D = 4 | symbolic; the sentence is imposed |
| R11171 | Heterotic strings with three families and separate SU(3) x SU(2) built only from orders two and four are published (Z2 x Z2 x Z4) | literature, hep-ph/9210256 |

R11172 a R11179 quedan libres.

**Siguiente paso.** Atacar la única frase impuesta que queda en el paso 4, «la más corta». Pregunta concreta: ¿hay un hecho medido, no una preferencia, que separe el orden 3 del 4? El primero que mirar es la relación de mezcla de los tres planos: con (1, 1, 1)/3 los tres son iguales y con (1, 1, 2)/4 son dos y uno, y `core-pairs` ya tiene la regla de masas de cada caso. Si los datos prefieren 2 + 1, van contra el orden 3 solo y a favor de 2 × 3 o de 4.

**Mapa.** Cuerda 1 (SO(10) × SU(4), orden 4) y cuerda 2 (orden 8): apartadas, controles. Ningún modelo cambia de estado.

## Nota al integrar (29 de diciembre, integración 62)

- Precisión de `core-short` (sección 7 de aquel informe): sí hay más parejas de cosas que separar, las familias entre sí y el color de la débil, y las dos piden un 2 (R11208, R11210). «La más corta» queda como regla para ordenar los pasos, no como ley (R11212).
- Con un solo giro de cuartos en la red D₆ el número de familias es par (R11204): allí el 4 no vale igual que el 3.
