**Decisión en 4D que cambia: M55 no pasa a candidata, se aparta. Le sobra una fuerza de largo alcance que actúa sobre protones y neutrones, y ninguno de sus campos sin masa puede apagarla. La masa a un lazo del campo que junta las dos débiles ya no decide nada, y no la he calculado.**

# core-m55: ¿junta M55 sus dos fuerzas débiles por sí sola?

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R11680 a R11686, solo propuestas. Rama `opus-5.5-high/core-m55`. Un autor, sin revisar, a nivel árbol. Programa: [core_m55.py](../scripts/core_m55.py), un minuto; salida: [core_m55.txt](../data/core_m55.txt).

## 1. En una página

**De dónde venimos.** M55 es la hija 171 de M50. Cumple las cinco frases de la ley en su versión A. Tiene tres familias netas y cargas enteras. Su color y su fuerza débil son la parte común de dos copias cada una, y así la hipercarga pesa lo debido: k_Y ÷ k_2 = 5/3. Faltaba saber si el campo que junta las dos débiles se enciende solo.

**Por qué no he empezado por ahí.** `core-m53` acaba de enseñar un filtro más rápido: mirar si queda alguna fuerza de más. M55 no lo pasa.

**Paso 1. Cuántas fuerzas hay que apagar.** En M55 caben 16 cargas independientes. El color gasta 2, la débil 1 y la hipercarga 1. Las otras 12 hay que apagarlas. Una fuerza se apaga encendiendo un campo que la note.

**Paso 2. Lo que se apaga.** Enciendo todos los campos neutros de la cuerda, incluidos los que juntan las copias. Se apagan 11. **Queda una.**

**Paso 3. Qué nota esa fuerza.** Le resto un múltiplo de la hipercarga y sale una carga muy simple, que llamo B′:

| Campo | Copias − espejos = netas | B′ |
|---|---|---|
| Q | 7 − 4 = 3 | 1/3 |
| u y d (antiquarks) | 3 netas de cada uno | −1/3 |
| L | 10 − 4 = 6 | **0** |
| e (antielectrón) | 9 − 3 = 6 | **0** |
| Imagen de L, la de carga contraria | 13 − 10 = 3 | −1 |
| Imagen de e | 6 − 3 = 3 | 1 |
| Neutro | 12 − 9 = 3 | 1 |
| Los dobletes de Higgs | todos | 0 |

En los quarks, B′ es el número bariónico. El protón y el neutrón tienen B′ = 1. El electrón, 0.

**Paso 4. Por qué no se puede apagar.** Haría falta un escalar sin color, sin carga eléctrica y con B′ distinto de cero. La cuerda tiene 282 estados escalares sin color y sin carga, antipartículas y Higgs incluidos. **Los 282 tienen B′ = 0.** Los únicos escalares sin masa que notan B′ llevan color.

**Paso 5. Qué se vería.** Un fotón de B′ sin masa haría que dos trozos de materia neutra se repelieran por sus protones y neutrones. La fuerza sería unas 10³⁶ veces su gravedad. *Estimación a mano.* Eso no ocurre.

**Paso 6. Y las tres familias eran una resta.** De leptones hay 6 − 3, no 3. Las tres imágenes tienen otra B′, así que ningún campo neutro puede darles masa junto a las que sobran. Solo se la da el Higgs. Quedarían a la escala débil seis familias de leptones y tres imágenes.

**Veredicto: M55, apartada.** Lo primero que falla es el fotón de B′.

**Qué añade a la ley 26 → 10 → 4.** Nada a la cuenta. Quita la segunda salida que tenía la frase Cero para llegar a k_Y ÷ k_2 = 5/3. La primera, M53, cayó por lo mismo.

| | Qué |
|---|---|
| **Impuesto** | las cinco frases; la línea de Wilson; qué copias son color y débil y cuál es la hipercarga; todos los campos neutros encendidos, sin comprobar que sea un mínimo |
| **Observado y usado** | cargas de las partículas; no hay otra fuerza de largo alcance sobre la materia |
| **Deducido** | queda exactamente una fuerza de más, B′, sin anomalía; 6 − 3 familias de leptones; 3 parejas L y 3 parejas e sin masa a cualquier orden mientras B′ viva |
| **Contraejemplo que lo tumbaría** | un escalar sin masa de M55, sin color ni carga eléctrica, con B′ ≠ 0. La lista es completa: no lo hay |

## 2. La cuenta, para repetirla a mano

En las 16 coordenadas de E₈ × E₈:

        3 B′ = (0, 0, 0, 0, 0, 0, 0, 0 ; −1, −1, −1, −1, 1, 1, 3, 3)
        6 Y  = (0, 0, −3, 3, 3, −3, 0, 0 ; −1, −1, −1, −1, 1, 1, −3, −3)

1. **B′ vive entera en el segundo E₈.** Las dos débiles y el campo que las junta están en el primero: no la notan.
2. Los dos colores están en el segundo. Sus raíces, como (0⁴, −1, 1, 0, 0) y (0, 1, −1, 0⁵), dan producto cero con B′. El color queda limpio, y el campo que junta los colores tampoco la nota. *Los productos, a mano y por programa.*
3. Los 72 campos neutros de los puntos fijos (144 estados con sus antipartículas) dan cero también. *Lista completa, por programa.*
4. Ninguno de los 26 bosones de fuerza cargados la nota: es una fuerza de tipo U(1), suelta.
5. **No es anómala.** Sobre todos los fermiones suman cero B′, B′³, B′Y², B′²Y, B′ por color² y B′ por débil². Su producto con la dirección anómala también es cero. El mecanismo que da masa a una fuerza anómala no actúa aquí.
6. Su peso es 2 × |B′|² = 16/3. Con 1/α = 15,9 por unidad de k, el valor de `core-diag`, sale α ≈ 1/85. La gravedad entre dos neutrones equivale a 6 × 10⁻³⁹. El cociente es 2 × 10³⁶.

**Las cuatro lecturas** de M55 con (2, 2) dan lo mismo, salvo el signo. **Control:** la misma cuenta en M50 con cuatro débiles da cero fuerzas de más, como decía `core-diag`.

**¿Puede apagarla el Higgs?** No: todos sus dobletes tienen B′ = 0. Por eso, con todo encendido, quedan dos fuerzas de largo alcance: la eléctrica y B′.

**Lo que no excluyo.** Que la rompa una partícula compuesta o un campo con masa de cuerda. Los escalares con B′ que hay son tripletes con la carga del antiquark u y B′ = 2/3. Encenderlos rompe el color y el electromagnetismo.

## 3. Las preguntas del encargo

1. **¿De dónde sale el campo que junta las débiles?** Del sector sin girar, uno por plano (`core-diag`). **Su masa a un lazo no está calculada:** paré al fallar el filtro, como pedía el coordinador.
2. **¿Qué escalares son negativos?** Sin calcular.
3. **¿Qué materia ligera queda?** `core-diag` encontró sin masa a primer orden 13 parejas d, 6 L y 6 e. B′ da ahora la cota a cualquier orden: **al menos 3 L y 3 e se quedan.** Para las demás, B′ no lo prohíbe. No he mirado otras reglas ni el segundo quark up.
4. **¿Dónde hay taquión?** Dato guardado en `core-m50`: el toro es seguro con L² mayor que 2 en el plano de la línea, para cualquier campo B; L² = 1 es el punto SU(3). No está estudiado qué pasa con los campos cargados encendidos.

**Apunte por si otra cuerda pasa el filtro.** La fórmula de `core-min` no basta en las hijas de M50.

- Allí todas las piezas que cuentan giran los tres planos, y sale un número fijo. Aquí hay además cuatro piezas sin giro, que son la cuerda SO(16) × SO(16) sobre el toro. Su parte **depende del tamaño del toro**.
- *Indicio a mano, sin integrar:* con el toro grande y en un plano sin línea, esa parte empuja hacia masa² negativa. Los fermiones sin masa de D = 10 pesan 64 y los bosones de fuerza 28.
- *A mano:* la normalización y el signo de R11506 salen igual contando en teoría de campos las masas que da el campo encendido. Es una segunda deducción, no un cálculo de M55.

## 4. Comparación

| | M55 | M53 | M43 |
|---|---|---|---|
| Frase Cero | sí | sí | no |
| Supersimetría en D = 4 | no | no | sí |
| Familias netas | 3; leptones 6 − 3 | 3 | 3 |
| k_Y ÷ k_2 | 5/3 | 5/3 | 5/3 |
| Cargas fraccionarias sueltas | **no** | 116 fermiones de carga 1/2 | sin recomprobar aquí |
| Fuerza de más que no se apaga | **B′, bariónica** | **B − L** | B − L se rompe; quedan 5 cargas si solo se cuentan los 22 valores grandes |
| Quarks up a primer orden, un Higgs | dos iguales o ninguno | m_c ≈ m_t si m_b ≪ m_t | dos iguales |
| Estado | **apartada** | apartada | candidata, versión B |

*M53: `core-m53`. M43: `m43-proton`, `m43-shift` y `core-depths`, sin repetir nada.*

## 5. Correcciones y límites

- **R11589 (`core-diag`):** «SU(3) × SU(2) × U(1)²» es correcto. El segundo U(1) es B′. No es anómalo y actúa sobre los quarks: es el fallo que decide.
- **R11588:** el campo débil con masa² negativa es necesario, pero ya no suficiente.
- **R11584, «tres familias netas»:** cierto frente a color, débil e hipercarga. Contando B′, los leptones son 6 y −3.
- `core-diag` ponía primero el campo sin dirección gratis. El primer fallo es B′, aunque ese campo se encendiera.
- Todo es a nivel árbol y con escalares sin masa. No digo nada de otras cuerdas.
- Sin segunda vía independiente para el espectro: uso el de `core_m50.py`, comprobado allí por anomalías.
- La estimación de la fuerza usa el α de la escala de la cuerda, sin bajarlo a baja energía.
- No he abierto literatura. No presento nada como nuevo.
- Ejecutado: `core_m55.py left | baryon | control` y `ruff`. Ni pytest ni Lean.

## 6. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11680 | M55 (daughter 171 of M50) with both pairs of copies joined: when every massless neutral scalar is on, exactly one charge beyond colour, weak force and Y survives, in its four (2, 2) readings | numerical, complete list |
| R11681 | That charge plus a multiple of Y is B' = (0^8; -1,-1,-1,-1,1,1,3,3)/3: 1/3 on Q, -1/3 on u and d, 0 on the net L and e and on all Higgs doublets; free of anomalies | numerical, whole numbers |
| R11682 | All 282 colourless and electrically neutral massless scalar states of M55 have B' = 0; every massless scalar with B' is coloured | numerical, complete list |
| R11683 | With B' the net leptons of M55 are 6 copies with B' = 0 and 3 mirrors with B' = -1 (L) and +1 (e); at least 3 L and 3 e pairs get no mass from neutral fields at any order while B' is unbroken | numerical count, symbolic consequence |
| R11684 | The massless photon of B' would repel nucleons about 2e36 times more than gravity attracts them, at string-scale coupling | estimate by hand |
| R11685 | M55 is set aside: first failure is B', not the scalar that joins the weak copies | verdict |
| R11686 | In daughters of M50 the one-loop mass of an untwisted scalar has, besides the turned pieces of R11506, a part from four unturned pieces that depends on the torus | symbolic, not evaluated |

R11687 a R11699 quedan libres.

**Mapa.** M55: **apartada**, le queda un fotón sin masa que actúa sobre protones y neutrones.

**Siguiente paso.** Pasar este filtro a las otras lecturas de `core-diag` con copias juntadas, antes de mirar energías: las 67 cuerdas de (1, 2) y las 14 de (1, 3). Sus listas no están guardadas; hay que repetir `core_diag.py wide daughters`. M50 con (1, 4) lo pasa, pero no tiene Higgs y su color es demasiado fuerte.

## Nota al integrar (30 de diciembre, integración 67)

- Repetido entero: misma salida, salvo la redacción de una línea. La prueba rehace el nivel 16/3, las netas y las sumas de anomalía.
- Los 106 escalares de la última línea de la salida cuentan una sola vez las copias de puntos fijos iguales; los 282, todas.
