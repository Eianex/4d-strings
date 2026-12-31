> **Nota del 31 de diciembre de 2026, integración 104.** Registrado como R17087 a R17097. Un autor, sin lector.

**Qué se ha construido:** (a) la cuerda pedida, con h = exp(2πi(B − L)) atada al tercio de vuelta de los tres planos; (b) una cuerda nueva de tres familias que sale de ella al añadir una segunda operación: SU(18) × SU(6), con 18 = 7 + 7 + 4 y 6 = 3 + 3.
**Qué cambia en la elección de modelo:** la unión literal «tres planos = tres colores» se abandona. Deja una partícula sin masa de diez colores y una sola mano, que no existe. La cuerda (b) entra como **abierta**, no como candidata: tiene cargas enteras, k_Y/k₂ = 5/3 y ningún espejo de Q, u ni e, pero su top nace demasiado débil.
**Qué es nuevo y qué es comprobación:** nuevo, la cadena de tres pasos que excluye la unión, la tabla de «cuál de las cuatro SU(3) gira» y la cuerda (b). Conocido: h es el elemento de E8 que deja E6 × SU(3), y con él cierra la cuerda de Z3 de los años ochenta.

# build-one31: ¿una sola operación para los dos 3 + 1?

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17087 a R17097, solo propuestas. Un autor, sin revisar, nivel árbol, con supersimetría. Programa: [build_one31.py](../scripts/build_one31.py). Salida: [build_one31.txt](../data/build_one31.txt).

## 1. Una página para el propietario

**La idea.** Hay cuatro planos: tres giran un tercio de vuelta y uno, el espacio, no. Hay cuatro «colores» de materia: rojo, verde, azul y el leptón. La carga B − L (bariones menos leptones) vale 1/3 en un quark y −1 en un leptón. Una vuelta de tamaño B − L gira un tercio al quark y deja quieto al leptón. Son los mismos números. ¿Y si es la misma operación?

**Paso 1. Cierra.** La cuerda es consistente con esa operación en uno, dos o tres de sus bloques de fuerzas.

**Paso 2. El leptón quieto no tiene mano.** El electrón distingue izquierda de derecha. En esta cuerda, un campo sin girar solo tiene mano si la operación le da un tercio de vuelta. Al leptón le da cero. Por tanto:
- sin girar hay quarks con mano y ningún leptón con mano;
- los leptones tendrían que nacer en los puntos fijos, donde la cuerda sí gira.

**Paso 3. Allí las cargas salen en tercios.** Con una sola copia de la fuerza de color, los leptones de los puntos fijos llevan un tercio de carga suelta. No se ha visto ninguno. La cuenta es: carga suelta = 2 × (número de copias del color) / 3.
- 1 copia: 2/3. No es entera.
- 2 copias: 4/3. No es entera.
- 3 copias: 6/3 = 2. **Entera.**

**Paso 4. Con tres copias aparece un intruso.** En el punto fijo hay siempre un estado formado por un color de cada copia. Tres colores juntos incluyen una pieza de diez. Esa pieza no tiene masa, tiene una sola mano y carga eléctrica cero. Nadie la ha visto, y nada puede darle masa mientras el color siga entero.

**Conclusión.** *Los dos 3 + 1 no pueden ser literalmente la misma operación.* El fallo está en el paso 2: lo que separa al quark del leptón es una carga que no distingue izquierda de derecha, y el giro solo da mano a lo que él mismo toca.

**Paso 5. ¿Qué sí puede ir atado a los planos?** En cada bloque E8 caben cuatro fuerzas SU(3): color, izquierda (contiene la débil), derecha y familia. La operación siempre gira una de las cuatro. Otra vez «una marcada entre cuatro». Solo si marca la de **familia** salen familias completas sin girar. *El tres de los planos puede ser el tres de las familias; no el de los colores.*

**Paso 6. Lo que se construye al soltar la unión.** La misma cuerda admite marcar la izquierda en un bloque y la derecha en otro. Da nueve familias exactas con cargas enteras. Una segunda operación baja el nueve a tres. De las 38 cuerdas distintas que salen, en una sola pueden juntarse las dos copias de nuestras fuerzas. Es muy sencilla de contar:
- una fuerza SU(18) se parte en 7 + 7 + 4;
- las dos partes de 7 son dos copias de nuestras fuerzas, y se funden en una;
- otra fuerza SU(6) se parte en 3 + 3;
- las tres familias son los tres ejemplares del campo de 21 componentes, 7 × 6 / 2 = 21.

**Qué le falla.** El top recibe masa solo con tres valores encendidos. Debería nacer fuerte y nace débil. Abajo y leptones no reciben nada hasta tres valores.

**Confianza.** Pasos 1, 3 y 5: comprobado por código, cuentas exactas. Paso 2: cuenta a mano corta. Paso 4: a mano para toda la clase, comprobado por código en el ejemplo. Paso 6: comprobado con dos programas.

## 2. La cuerda de la unión

**Datos.** Izquierda E8 × E8 × E6, que son tres E8 menos el SU(3) cuyas dos direcciones son el espacio (24 = 22 + 2). Derecha: red E6 con el giro (0, 1, 1, 1)/3. Desplazamiento V = B − L en cada bloque elegido.

**h dentro de E8.** *symbolic; en parte conocido.*
- |B − L|² = 4/3. El vector más corto de su clase tiene norma 2/3: es el mismo elemento que (1, 1, −2)/3.
- Quedan E6 × SU(3) en E8, y SU(3)³ en E6. La SU(3) suelta **es el color**.
- Sobre todo estado de la red, h es el centro del color. No es una coincidencia: B − L y el color difieren en una raíz.

| Campo sin girar | vuelta de h | ¿mano? |
|---|---|---|
| Q | 1/3 | sí |
| u, d (escritos como antiquarks) | 2/3 | sí, la contraria a la que hace falta |
| L, e, Higgs | 0 | **no**: van con las fuerzas |

**Cierre.** Con giro solo a la derecha cierran uno, dos y tres bloques.

| Bloques con h | Campos sin girar | Campos girados | Carga suelta de los girados | Color neto exótico |
|---|---|---|---|---|
| 1 | 243 | 729 | tercios | – |
| 2 | 486 | 486 | tercios | – |
| 3 | 567 | 243 | **entera** | 3 de diez, y 18 de seis |

La anomalía cúbica del color se anula en los tres casos. *numerical, enteros exactos.*

**¿Quién vive dónde?** Con tres bloques y el color de los tres, todos los quarks con mano sin girar son tripletes y ninguno es antitriplete. No hay leptones con mano ni sin girar ni girados.

## 3. Lo que fuerza la unión

**R17088. Copias del color.** *symbolic.* Sea la carga eléctrica más los pesos de color y débil un vector W de la red. Si V es el centro del color módulo la red, W·V = 2k₃/3 módulo 1. Las cargas de los estados girados son enteras solo si el nivel k₃ del color es múltiplo de 3. Vale con cualquier giro derecho. Vale también para B − L entera en vez de carga eléctrica.

**R17089. El intruso.** *symbolic.* Con k₃ = 3, hecho de tres SU(3) independientes, el vector λ₁ + λ₂ + λ₃ (un peso de cada copia) está en la clase girada. Su norma es 3 × 2/3 = 2: sin masa. Con el giro solo a la derecha la fase es la correcta, así que está siempre. Contiene el (10, 1) con Y = 0. Sin girar no hay ningún diez con mano. Vale para **cualquier** red de partida de esta clase, porque un segundo desplazamiento puro solo cambia la red.
- *Si el giro actúa igual en los dos lados* (la Z3 geométrica): ese estado pesa, pero sin girar queda un sexteto de color con una mano. A mano, en E8 × E8 (los dos repartos de las copias) y en Spin(32)/Z2.
- *Límite:* k₃ = 6 o más no se ha mirado.

**R17090. Suma nula.** *symbolic, y 180 casos por código.* Una sola copia, hipercarga de tipo SU(5) (5/3), cargas enteras antes de operar. Toda operación de orden tres que separe el color de la débil da a (Q, u, e) las vueltas (a + 1/3, a + 2/3, a): es decir, **h por una fase ciega a** que no distingue miembros de SU(5). De cada juego (Q, u, e) uno queda con mano, otro con la contraria y otro sin ella. Por tanto, sin girar,

  neto de Q + neto de u + neto de e = 0.

Y los girados llevan tercios. *Con una sola operación de orden tres no hay tres familias en esa clase.* Se ha visto en los 162 desplazamientos de E8 y los 18 de E6 que separan las fuerzas.
- Las cuerdas guardadas de orden tres con 5/3 (M60 y las otras) lo evitan porque su red ya trae cargas ±1/2 sueltas antes de la operación. Es la hipótesis que no cumplen.

**Protón y neutrino.** No hay predicción: la unión cae antes. En la cuerda de tres bloques B − L es una fuerza, pero sin leptones con mano no hay nada que comparar.

## 4. Una marcada entre cuatro

E8 contiene cuatro SU(3): C (color), L (contiene la débil), R (solo carga) y F (familia). El elemento de h gira una. Neto sin girar por plano y bloque, salvo cambiar todos los signos: *numerical, 62 desplazamientos.*

| Gira | Q | u | d | L | e | ¿Familias completas? |
|---|---:|---:|---:|---:|---:|---|
| C (la unión literal) | 5 | −5 | −10 | 0 | 0 | no: quarks de las dos manos, sin leptones |
| L | 1 | 2 | −2 | −3 | −3 | no |
| R | 2 | 1 | 5 | −3 | −3 | no |
| **F** | **3** | **3** | **3** | **3** | **3** | **sí** |

La razón cabe en una línea. Un giro que da mano debe tocar igual a Q y a u. B − L los toca al revés. La carga de familia los toca igual.

**Consecuencia medible.** Si el 3 de los planos se atara a F, Q, u y el Higgs podrían vivir los tres sin girar y el top nacería con la fuerza de las cargas. Atado a C no puede: sin girar hay Q con mano pero no u, así que u iría girado, y el producto Q u H no se cierra con tres campos. *symbolic: el número de campos girados debe ser múltiplo de tres.* Solo quedaría la salida de que Q, u y el Higgs nacieran girados los tres. **Un top pesado a primer orden con Q sin girar separa, pues, los dos casos: habla en contra del color.**

## 5. La cuerda de tres familias

**Cómo se llega.**
1. La cuerda con h en los tres bloques, leída con la marca L en el primer E8 y R en el segundo. Fuerzas nuestras: la suma de las dos copias, niveles (2, 2, 10/3).
2. h actúa al revés en las dos copias: 1/3 + 2/3 = 1. Cargas enteras. **Nueve familias y nada más neto.** Hay seis lecturas así, con pares de marcas (L, R), (L, C) y (R, C). Pero ningún campo sin masa junta las dos copias.
3. Se añade una segunda operación de orden tres, ciega a SU(5) en cada copia. Tabla completa dentro de esa condición, tres pares de marcas: 38 contenidos distintos con tres familias (23 + 7 + 8; distintos por fuerzas y número de campos).
4. En **uno** el color y la débil pueden juntarse con D = 0.

**Qué es.** Reescrita, es una sola operación sobre la red A17 E7 menos el SU(3) del espacio. Antes de operar: SU(18) × SU(6). Rehecha así con `core_direct.py`, da 108 raíces, 114 + 90 campos y la misma tabla de pesos. *numerical, dos programas.*

Fuerzas: SU(7) × SU(7)′ × SU(4) × SU(3) × SU(3)′ × U(1)³. Todo va tres veces.

| Campo | Clase | Qué trae |
|---|---|---|
| (7, 7′), de tipo bifundamental | sin girar | junta las dos copias |
| (7̄, 4̄) y (7̄′, 4) | sin girar | parejas de d y de L |
| (3̄, 3̄′) | sin girar | neutros |
| **21** de una sola SU(7) | girado | **Q, u y e de una familia**, y una pareja de dobletes y tripletes |
| (7̄, 4), 7 | girado | d y L |
| (4̄, 3), 4̄, 3̄ | girado | neutros |

*Las barras son orientativas; las etiquetas exactas están en la salida.*

| Prueba | Resultado |
|---|---|
| Tres familias, neto y nada más | sí |
| Espejos de Q, u y e | **ninguno** |
| Parejas de más | 27 de tripletes d y 27 de dobletes; además un octeto, un triplete débil y un (3, 2) con su contrario, por tres |
| Cargas sueltas | todas enteras, también las masivas |
| k_Y/k₂ | 5/3 |
| Anomalías | una U(1) anómala, con la proporción correcta |
| D = 0 (cargas conmutantes) | sí, con 79 clases de neutros; rompe 18 de 22 y quedan solo SU(3) × SU(2) × U(1) |
| D = 0 con los generadores no abelianos, F = 0 | **sin comprobar** |
| Masa a primer orden | ninguna |
| Up | con tres valores encendidos (seis campos) |
| Down y leptón | nada con hasta tres valores |

**¿Sigue siendo una sola operación para planos y materia?** En parte. Hay una operación, y mueve a la vez los tres planos y las dos copias. Pero su efecto sobre la suma de las dos copias es nulo. **Al fundirse las copias, la relación entre el giro y el color desaparece.** Lo que la operación marca es *qué copia*, no *qué color*. De ella queda el número tres: tres ejemplares del 21.

## 6. Comparación: cómo se distinguen

| Observable | Unión literal con el color | Cuerda 7 + 7 + 4 | M60 |
|---|---|---|---|
| Quarks de diez colores | sí, sin masa: **excluida** | no | no |
| Carga suelta más pequeña | 1/3 con 1 o 2 copias; entera con 3 | **entera** | 1/2 |
| Dónde nacen Q y u | Q sin girar, u girado | los dos girados | Q sin girar, u girado |
| Masa de up | con Q sin girar, imposible con tres campos | seis campos | cuatro campos |
| Leptones con mano | no hay | girados | girados |

Los datos de M60 son los de `core-third`. **La diferencia más limpia es la carga suelta:** ver una partícula libre de carga 1/2 descartaría 7 + 7 + 4 y no M60.

## 7. Límites

- Un autor. Las partes a mano de R17089 no tienen lector.
- La lista de la sección 5 es completa solo con las condiciones escritas: nivel 2, h con marcas opuestas, segunda operación de orden tres ciega a SU(5). «Distintas» es por contenido, no por equivalencia demostrada.
- También se miraron los niveles 1, 2 y 3 con **una** operación en E8 × E8 × E6: familias completas solo de 9 en 9 o de 12; nunca tres.
- «Seis campos» es que ninguna regla lo prohíbe. El coeficiente no está calculado.
- No se ha hecho búsqueda bibliográfica de la cuerda 7 + 7 + 4: *nueva en este repositorio*, no más.
- Los grupos SU(7) × SU(7) de R924 son otras cuerdas, de otro giro.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R17087 | exp(2 pi i (B - L)) is the colour centre on the lattice and the E8 element with fixed group E6 x SU(3); paired with the right-only turn (1,1,1)/3 it closes in one, two or three blocks of E8 x E8 x E6 | symbolic + numerical; the element is literature |
| R17088 | If the order-three operation is the colour centre, electric charges (or B - L) of turned singlets are whole only when the colour level is a multiple of three | symbolic |
| R17089 | With three independent level-one copies of colour and a right-only turn (1,1,1)/3, the turned class always holds a massless one-handed colour decuplet with Y = 0: the literal union of the two 3 + 1 is excluded | symbolic; checked in one string |
| R17090 | At level one with an SU(5) hypercharge and whole charges in the parent, every order-three shift that separates colour from weak is exp(+-2 pi i (B - L)) times an SU(5)-blind phase, and unturned net Q + u + e = 0: no three families with one such operation | symbolic; 180 shifts |
| R17091 | Of the four SU(3) of E8 only the family one, when tied to the three planes, leaves whole families unturned; colour leaves quarks of both hands and no leptons | numerical, 62 shifts |
| R17092 | A lepton blind to the turn has no hand in the unturned class; with Q unturned and u turned no three-field quark mass exists for the turn (1,1,1)/3 | symbolic |
| R17093 | The string with exp(2 pi i (B - L)) in the three blocks has six level-two readings with nine whole families, whole charges and k_Y/k_2 = 5/3, but no massless field joins the two copies | numerical |
| R17094 | With one order-three operation of this kind in E8 x E8 x E6, whole-family content at levels 1 to 3 comes only as 9 or 12 | numerical |
| R17095 | A second order-three operation blind to SU(5) gives 38 different three-family contents; in exactly one can both copies of colour and weak force join with D = 0 | numerical |
| R17096 | That string is N(A17 E7) minus an A2 of E7 with SU(18) x SU(6) -> SU(7)^2 x SU(4) x SU(3)^2 x U(1)^3: three families from three copies of the 21, no mirror Q, u, e, whole charges, k_Y/k_2 = 5/3, D = 0 | numerical, two programs |
| R17097 | In it no quark or lepton has a three-field mass; the first allowed up mass has six fields and down and lepton none up to three values | numerical, selection rules only |

R17098 a R17106 quedan libres. **Mapa:** unión literal de los dos 3 + 1, *descartada* (diez de color sin masa, o cargas en tercios). Cuerda 7 + 7 + 4, *abierta* (top débil; F = 0 sin comprobar). M60, sin cambio.

## 9. Siguiente paso

Uno, y concreto: **atar los planos a la SU(3) de familia (F) con una operación, y separar color y débil con otra**, en la misma red de tres E8. Es el único de los cuatro casos donde Q, u y el Higgs caben juntos sin girar, y por tanto el único donde el top nace fuerte. La pregunta que decide: ¿pueden quedar tres familias con cargas enteras y un solo quark pesado? Aparte, en 7 + 7 + 4 basta calcular el coeficiente de seis campos del top: si es menor que una centésima, se aparta.
