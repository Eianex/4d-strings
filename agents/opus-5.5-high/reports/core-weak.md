**Decisión en 4D que cambia: la fuerza débil NO sale de la lista de lo observado. Con las hipótesis del encargo existe un mundo de cuatro dimensiones con color, dos cargas y ninguna fuerza débil, con un quark que no es el espejo de su antiquark. Lo que sí se deduce es menos: además del fotón hace falta otra fuerza neutra, con portador pesado.**

**Y una frase de la ley necesita un arreglo.** «Un quark que no es el espejo de su antiquark» no quita ocho dimensiones si lo que los distingue es una carga. Hay que decir: *un quark siente una fuerza que ningún antiquark de la misma mano siente*.

# core-weak: ¿pide el quark una fuerza débil?

> **Nota del 30 de diciembre de 2026, integración 79.** Registrado como R12980 a R12991; un autor. Repetido al integrar, con la misma salida, y la suma de 24 piezas con código aparte de la misma línea. **CORRECCIÓN** (`core-sentence`): la frase de recambio de la sección 7 tampoco basta. Falla con sextetes de color (R13003) y con una carga cuyo portador pesa a primer orden (R13005). La que vale es R13000, y R12990 queda limitado a portadores sin masa a primer orden.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12980 a R12991, solo propuestas. Rama `opus-5.5-high/core-weak`. Un autor, sin revisar. Programa: [core_weak.py](../scripts/core_weak.py), un segundo, fracciones exactas; salida en [core_weak.txt](../data/core_weak.txt). No construye cuerdas. Buena parte es física conocida puesta en orden; no reclamo novedad.

## 1. Una página para el propietario

«Pieza» es una partícula zurda, contando cada color por separado. Las antipartículas zurdas también cuentan.

**Paso 1. El fotón solo no basta.** El fotón no distingue la mano: si la distinguiera, las partículas cargadas no podrían tener masa. Y el color está equilibrado. Luego lo que separa al quark de su antiquark es *otra* fuerza, y esa fuerza tiene que romperse para que el quark pese. **Deducido.**

**Paso 2. Un tipo de quark solo no basta.** La suma color² × (fuerza nueva) debe dar cero. Si un quark aporta +1, otro tiene que aportar −1. Hacen falta dos tipos, como u y d. **Este 2 se deduce.** Son dos quarks por tres colores, más sus antiquarks: 2 × 3 × 2 = 12 piezas.

**Paso 3. Con esas 12 ya hay un mundo.** Color, fotón y una segunda carga. Las sumas dan cero, y un solo campo da masa a todo. No hay fuerza débil. No hay electrón.

**Paso 4. Pido un electrón cuya masa salga del mismo campo.** Hacen falta 3 piezas más: electrón, positrón y una neutra. Son 12 + 3 = **15**. Pido además que las cargas libres sean enteras, en unidades del electrón. Entonces solo queda una solución: **u = 2/3 y d = −1/3**. *Son las 15 piezas de nuestra familia, y no hay fuerza débil.*

**Paso 5. Ahora sí pongo la fuerza débil.** Junta u y d como dos caras de lo mismo.

| Mundo | Sin fuerza débil | Con fuerza débil |
|---|---:|---:|
| El menor | **12**, solo quarks | **14**, quarks y un doblete de leptones |
| Con electrón de masa directa | **15** | **15** |

La fuerza débil no ahorra piezas. Lo que añade es una obligación: el número de dobletes debe ser par, y tres colores dan tres. *Con fuerza débil tiene que haber leptones; sin ella, no.*

**¿Qué dato quita el mundo sin fuerza débil?** Que el neutrón se desintegra, que el muón también, que se ha visto el W. En ese mundo un d nunca se hace u, y el neutrón y el muón serían eternos. **Pero eso es la propia fuerza débil: sería circular.** No he encontrado un dato que no lo sea.

**¿Y el «2» de sus dos caras?** Que haya dos tipos de quark se deduce. Que sean dos caras de una fuerza se observa.

**Qué añade a 26 → 10 → 4.** Con una carga en lugar de la fuerza débil, el paso 3 puede dar **4 u 8**: tengo un ejemplo de D = 8 en el que todas las sumas salen. El 8 cae si *ningún* antiquark zurdo siente esa fuerza, sea carga o fuerza de dos caras. Eso es lo que observamos.

## 2. Impuesto, observado, deducido, contraejemplo

| Enunciado | Tipo |
|---|---|
| Teoría débilmente acoplada; lo que distingue quark de antiquark es una fuerza; en 4D, ningún campo paga las sumas; masas directas de un solo campo | IMPUESTO |
| Color sin mano neta; fotón sin masa; nada cargado sin masa; cargas libres enteras; quark que no es espejo | OBSERVADO |
| Segunda fuerza neutra, rota | **DEDUCIDO** |
| Al menos dos tipos de quark, empujados al revés | **DEDUCIDO**, sin pagador |
| u = 2/3, d = −1/3 con 15 piezas | **DEDUCIDO** si el electrón toma masa del mismo campo, *sin fuerza débil* |
| Leptones obligados | DEDUCIDO **solo si** se pone la fuerza débil |
| Que u y d sean dos caras de una fuerza; el W | **OBSERVADO** |
| Color + dos cargas, 12 y 15 piezas | **CONTRAEJEMPLO** a «el quark pide la débil» |
| Color + dos cargas en D = 8, 24 piezas | **CONTRAEJEMPLO** a «no es el espejo, luego D = 4» |

**Lo primero que falla:** no he mostrado ninguna *cuerda* sin fuerza débil ni en D = 4 ni en D = 8. Los contraejemplos son de sumas y costes.

---

## 3. El mundo de 12 piezas (*simbólico*)

Q es el fotón y X la segunda carga. El campo φ tiene Q = 0 y X = 1.

| Pieza zurda | Q | X |
|---|---:|---:|
| u (3 colores) | +1 | +1/2 |
| anti-u | −1 | +1/2 |
| d | −1 | −1/2 |
| anti-d | +1 | −1/2 |

- **Sumas.** Color³: 2 − 2. Color² X: 1/2 + 1/2 − 1/2 − 1/2 = 0. Las de gravedad, Q² X, Q X² y X³ también dan cero.
- **Masas.** u con anti-u suma X = +1; d con anti-d, −1. Un solo φ y su conjugado bastan.
- **Cargas libres.** Los bariones llevan ±1 y ±3; los mesones, 0 y ±2. La unidad es la carga de uud.
- **Átomos.** Con quarks solos hay núcleos neutros, no átomos con una partícula ligera. Añadir un electrón que es espejo de sí mismo (+2 piezas, **14**) da átomos, pero nada mantiene ligera su masa.

**Por qué 12 es el mínimo.** Sean a₁, a₂ las cargas de los tripletes y b₁, b₂ las de los antitripletes.

1. Con un triplete y un antitriplete, color² X pide a + b = 0: espejo.
2. Con dos y dos, la suma es cero. Entonces la suma de cubos vale −3 (a₁ + a₂)(a₁ + b₁)(a₂ + b₁).
3. Si es cero, un factor es cero. Los dos últimos dan espejo. El primero da la forma (a, −a; b, −b).
4. Vale para cualquier número de cargas a la vez: un producto de formas lineales solo es cero si una lo es.

Un octete o un sextete de color cuesta más: 14 o más piezas. Con *una sola* carga las sumas también salen, pero entonces, al romperla, no queda fotón.

## 4. El mundo de 15 piezas (*simbólico*)

**Cuántos singletes.** Uno solo tendría carga cero. Dos son espejo uno del otro. Con tres, su suma de cubos es 3 c₁c₂c₃, y tiene que compensar la de los quarks. Por factorización única, los tres son múltiplos de u + d, de u + anti-u y de d + anti-u. El segundo es neutro para el fotón: *el neutrino sale solo*.

**Las cargas.** Sea a = 3 × carga de u, b = 3 × carga de d.

1. Q² X = 0 da (carga del electrón)² = (a² − b²)/3.
2. Llamo m = (a − b)/3 y s = a + b. Entonces la carga del electrón es √(m s), la de uud es (m + s)/2 y la de udd es (s − m)/2.
3. Sea r = √(m/s). En unidades del electrón, uud vale (r + 1/r)/2. Con r racional solo es entero si r = 1 (o −1).
4. r = 1 da protón = 1, neutrón = 0, u = 2/3 y d = −1/3.

El barrido hasta |a|, |b| ≤ 60 encuentra lo mismo. La mezcla de X con el fotón queda libre y no cambia nada físico aquí.

**De dónde sale, dicho simple.** Es nuestra familia si se guarda de la fuerza débil solo su parte neutra. Las sumas de una familia dan cero para esa parte igual que para el todo, y el mismo Higgs da las mismas masas. Los costes son los conocidos: Q 3/5, u 3/5, d 2/5, L 2/5, e 3/5, todos por debajo de 1.

**Diferencia medible.** El número de cada clase de partícula se conserva por separado. Con tres familias, hasta la partícula extraña más ligera y el muón serían estables.

## 5. Con fuerza débil (*simbólico*)

Un doblete Q de hipercarga y pide dos antitripletes, por color³. Tres dobletes son impares (condición de Witten, conocida), luego hace falta otro: 6 + 6 + 2 = 14. Con un singlete más, 15. Las sumas lineales dejan un solo número libre, z, y la última queda

        18 y (3y − z)(3y + z) = 0

- **z = ±3y:** nuestra familia, 15 piezas.
- **y = 0:** 14 piezas, sin singlete. Quarks de carga ±1/2 y un doblete ±1/2, en unidades del W. En unidades del leptón, las cargas libres son enteras: uud = 1. **«Cargas enteras» no la quita** si la unidad es el leptón. La quita que el W tenga la misma carga que el electrón, o que la masa directa del electrón exista: aquí solo sale con dos φ, y es muy pequeña.

Las 12 piezas de la sección 3 son los quarks de este mundo sin la fuerza débil.

**Una matización a «15 es lo mínimo con las tres fuerzas».** Es cierto con masas directas de todo lo cargado. Sin esa condición, el mínimo es 14.

**Más de dos caras.** Con M caras, SU(M) distingue sus propias manos y necesita M antitripletes de color y 3 antimultipletes: 9 M piezas. Con M = 3 son 27. La de dos caras es la más barata porque un doblete es su propio espejo. *Que sea la más barata no obliga a nada.*

**Cómo se llega al W.** Si se observa un portador *cargado* de espín 1 que convierte d en u y nada más, dos pasos seguidos dan cero y el portador, su contrario y su cruce cierran en SU(2). Ahí el 2 sale. Pero el portador es el dato.

## 6. Qué añade la cuerda

**El coste** no prohíbe nada: cada pieza cuesta menos de 1.

**El campo que paga** baja el mínimo. *Simbólico, solo sumas.* En D = 4 puede pagar una mano neta de X. Basta un quark (6 piezas) y un neutro con X = 9: **7 piezas**. Las cuatro razones coinciden, con k_X = 973/2 y k_Q = 6 × (carga del quark)². Entonces ya no hacen falta dos tipos de quark. Sigue haciendo falta la segunda fuerza, ahora pesada por el propio pagador.

**Fuerzas ocultas.** Una fuerza oculta de dos caras puede hacer el papel de la débil. No cambia la respuesta.

**Cargas enteras a toda masa.** Con nivel 1 piden que la fuerza del fotón mida 8/3 o 20/3. Son los mismos valores con débil (1 + 5/3 y 1 + 17/3). No distingue.

## 7. Ocho dimensiones sin fuerza débil (*simbólico*)

**El contraejemplo.** Sea A = Q + X/2 y B = −Q + X/2, luego A + B = X.

| Piezas | Cargas |
|---|---|
| dos tripletes | A y B |
| dos antitripletes | A y B |
| doce singletes | −A seis veces, −B seis veces |

Son 24 piezas. La suma entera de D = 8 queda, con t = tr C² y p₁ la curvatura,

        (t + X² + 12 Q² − p₁) × t × X / 24

- Es justo lo que paga *un* campo, con nivel 1 para el color y tamaños positivos.
- El color está equilibrado. Los términos con color³ dan cero.
- Lo que se paga lleva X y no Q: **el fotón sigue sin masa**.
- Todo toma masa del mismo φ. Quarks ±1, leptones ±1, cargas libres enteras.
- Costes: quark 1/2, leptón 1/6.
- En D = 4 este contenido no sirve, ni con pagador.

Más corto aún, con una sola carga y sin fotón: un triplete A, un antitriplete A y seis singletes −A, 12 piezas.

**Por qué escapa.** El quark tiene carga A y su antiquark zurdo también A, en vez de −A. No es un espejo. Pero los dos sienten la fuerza *con la misma intensidad*, y la suma color³ × fuerza² solo ve intensidades.

**El arreglo.** Supongo color equilibrado, solo tripletes y cuerda cerrada débil. Si alguna fuerza la siente un quark zurdo y ningún antiquark zurdo, color³ × fuerza² es una suma de cuadrados. No puede ser cero y nadie la paga. **D = 8 cae, sea esa fuerza una carga o la débil.** Con D = 6 y 10 cae por la mano, como siempre. En D = 4 cabe: 12 y 15 piezas cumplen la frase.

**Consecuencias:**

- R8220, R8300, R12522 y R12780 **siguen en pie**: ya hablan de un quark zurdo que siente la débil.
- La **frase corta** de `core-trunk` (integración 77) no basta. Un mundo como este, con materia débil que sea espejo, cumple sus tres condiciones y tiene D = 8.
- Frase propuesta: *«…si en su mundo un quark siente una fuerza que ningún antiquark de la misma mano siente, y el color está equilibrado, ese mundo tiene 4 dimensiones»*. Es más corta, no nombra la débil y ya incluye «nada más con mano lleva color y débil» para los antiquarks. Para sextetes de color hay que excluirlos aparte.

## 8. Correcciones y límites

- **Al encargo:** la cuenta «una carga» no basta por el fotón, no por las sumas. Hacen falta dos.
- **Al encargo:** «15 es el mínimo» también vale *sin* la fuerza débil.
- No sé si existe una cuerda con el contenido de D = 8. En D = 8 tendría que ser sin supersimetría. No he comprobado los estados con masa ni las anomalías globales.
- No sé si existe una cuerda de D = 4 sin fuerza débil. No la he buscado.
- «Una fuerza» quiere decir una fuerza local. Una regla de selección sin portador no entra en el paso 1.
- El mínimo de 9 M piezas supone fuerzas SU(M) y multipletes de M caras.
- **Literatura abierta (solo los resúmenes):** [Foot, Lew y Volkas, hep-ph/9209259](https://arxiv.org/abs/hep-ph/9209259), cargas eléctricas fijadas por las sumas y las masas; [Costa, Dobrescu y Fox, 2001.11991](https://arxiv.org/abs/2001.11991), con cargas solas y sin color, el menor conjunto con mano tiene 5 piezas para una carga y 6 para dos; [Bär y Wiese, hep-ph/0105258](https://arxiv.org/abs/hep-ph/0105258), la condición de Witten y el número de colores. No he abierto el original de Witten ni una prueba publicada de las 15 piezas: la de aquí es propia.
- **Ejecutado:** `core_weak.py` entero (18 comprobaciones) y `ruff`. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12980 | Verdict: the weak force is observed, not deduced from a handed quark; colour with two charges and no weak force passes every test asked in D = 4 | verdict, uses R12982, R12983 |
| R12981 | A massless photon and no massless charged piece imply that the force that tells quark from antiquark is a second one, and broken: a heavy neutral carrier is deduced, a charged one is not | symbolic; a force is assumed |
| R12982 | With colour and any number of charges, no payer, the smallest handed quark set has 12 pieces, charges (a, -a; b, -b): two kinds of quark pushed oppositely; one broken field makes all heavy and keeps a photon | symbolic |
| R12983 | With an electron that takes mass from the same field the minimum is 15 without a weak force, a neutral piece is forced, and whole free charges in electron units leave only u = 2/3, d = -1/3 | symbolic; first-order masses |
| R12984 | With SU(3) x SU(2) x U(1) at most 15 pieces allow two sets: one family (15), or 14 with y = 0, half charges in units of the W and no first-order lepton mass | symbolic; Witten condition from literature |
| R12985 | The weak force forces leptons (three colour doublets are odd); without it quarks alone are consistent | symbolic; literature for the parity |
| R12986 | Every fact found that removes the world without weak force (neutron and muon decay, the W) is the weak force itself | observation, list not proved complete |
| R12987 | With M faces the least set is 9 M pieces for SU(M), M from 3 on, against 14 for two faces; least is not forced | symbolic, fundamentals only |
| R12988 | With the two-form paying in D = 4 the sums allow 7 pieces: one kind of quark and a neutral singlet of charge 9; two kinds of quark are then not needed | symbolic, sums and costs, no string |
| R12989 | In D = 8 colour and two charges without weak force have a 24-piece handed set whose ten-form is (t + X^2 + 12 Q^2 - p1) t X / 24: one two-form pays, the photon stays massless, every piece gets mass | symbolic, sums and costs, no string |
| R12990 | With balanced colour and triplets only, a force felt by a left quark and by no left antiquark excludes D = 8, whether it is a charge or non-abelian | symbolic; extends R12780 |
| R12991 | The short sentence 'a quark that is not the mirror of its antiquark' does not exclude D = 8; it must say 'a force that no antiquark of the same hand feels' | correction to the wording of integration 77, uses R12989, R12990 |

R12992 a R12999 quedan libres.

**Mapa.** Fuerza débil: **observada**. Segunda fuerza neutra: **deducida**. Ley, paso 3: **viva**, con la frase corta por corregir. Ninguna cuerda cambia de estado.

## 10. Siguiente paso

Cambiar la frase corta de la ley por la de la sección 7. Después, una sola pregunta merece trabajo: que otra persona o modelo rehaga la suma de D = 8 de la sección 7 (cinco líneas a mano), porque de ella depende la corrección.
