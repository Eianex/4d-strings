**Lean comprueba lógica y aritmética, no física. LA ECUACIÓN DEL PASO 1 YA NO ES UNA HIPÓTESIS: sale, comprobada por máquina, de los conmutadores y de la forma del empujón.** *Lo que sigue a mano es por qué la gravedad empuja así.*

- **Eslabón de la ley:** 24 y 12, luego 26 y 10; y la cadena entera hasta el 4.
- **Impuesto en Lean:** doce hipótesis; cinco son pasos hechos a mano (antes eran trece y seis).
- **Deducido por máquina:** contenido = 24 × coste; 2 × coste + niveles = 2; los costes 1 y 1/2; 26, 10; «4 u 8»; y 4.
- **Seguir o cerrar:** se cierra. El puente 1 baja un piso: de una ecuación a conmutadores y normas. *Lo que queda debajo, los lemas 1 a 6, no es trabajo para Lean hoy.*

> **Nota del 31 de diciembre de 2026, integración 99.** Registrado como R16220 a R16227. Compilados otra vez los cuatro archivos, uno a uno; sin `sorry`; axiomas habituales en siete teoremas. No el proyecto entero ni la línea de importación. **`law_four` da el 4 porque recibe como hipótesis que un solo campo puede pagar,** y ese es el punto abierto (R16192). Programa repetido, misma salida.

# core-lean3: de dónde sale la ecuación del 24, por máquina

## Una página para el propietario

**La pregunta.** La máquina recibía hecha la cuenta de la que sale el 24. ¿Puede hacerla ella?

**Sí.** Le doy las reglas de las vibraciones, y ella hace los pasos:

1. Empujar hacia un lado y luego hacia otro no da igual que al revés. Miro la vibración n.
2. Salen dos sumas iguales. Cada una vale n² × (n − 1). Juntas empiezan por **2** n³.
3. La energía de la cuerda resta (contenido ÷ 12) × n³. La relatividad no pide nada con n³.
4. Luego contenido ÷ 12 = 2, y **contenido = 2 × 12 = 24**, con coste 1.
5. Si la cuerda gira por dentro, el giro ocupa parte del 2: queda coste 1/2 y contenido 24 × 1/2 = **12**.

**¿Por qué bastan dos vibraciones?** La cuenta dice «A × n² = B» para cada n. Con dos n distintas, el mismo B solo cabe si A = 0. Y entonces B = 0.

**Los topes.** 24 ÷ 1 + 2 = 26. Y 12 ÷ (1 + 1/2) + 2 = 10.

**Lo que sigue a mano, cinco pasos:** la forma del empujón, el reparto del sitio, la antipartícula, dónde vive el color y quién paga las cuentas en 8 dimensiones.

**Confianza:** *la lógica, comprobada en Lean, en local. La física, a mano. Astra ha leído parte de esa prueba y aún no la da por cerrada.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16220 a R16227, solo propuestas. Archivos nuevos: [CorePush.lean](../../../lean/FourDStrings/CorePush.lean), [CoreNorms.lean](../../../lean/FourDStrings/CoreNorms.lean), [CoreLawFinal.lean](../../../lean/FourDStrings/CoreLawFinal.lean). *`CoreLaw.lean` no se ha tocado:* sigue la cuarta edición y el registro cita sus nombres. Base: core-final @ 4f1c4a22, la segunda versión; core-review26 @ ac3b8f4f, core-review30 @ bdee4028, core-review31 @ 209f9258.

## 1. Las doce hipótesis de `CoreLawFinal.law_four`

| Hipótesis en Lean | En palabras | Fila o lema de core-final | Clase |
|---|---|---|---|
| `Graviton` | el gravitón tiene alguna polarización: (D−2)(D−1)/2 − 1 > 0 | 7, 9 | fila |
| **`Push`** | en cada lado hay operadores con estos conmutadores, el empujón tiene esta forma, y dos empujones dan un giro por la energía | lemas 1 a 6; 9 | **puente** |
| `Halves` | el gravitón son dos mitades sin masa que giran 2 en total, en un espacio de normas positivas y energía con suelo | 5, 7, lema 1 | fila |
| **`Fit`** | quitadas las posiciones y el giro propio, lo que queda es una energía local con normas positivas | 5, 9, lema 1 y Sugawara | **puente** |
| `F1` | una cuerda gira 1/2 | F1, 8 | hecho |
| **`Lemma10`** | con cada quark que siente la débil hay un antiquark con todos los giros al revés, y la débil lo siente | lema 10 | **puente** |
| `Rotations` | las rotaciones dan la vuelta a dos planos a la vez; con D impar, también a uno | 9 | fila |
| `F2` | hay giros con los que la débil siente a un quark y a ningún antiquark | F2 | hecho |
| **`Gluon`** (D = 8) | un gluón es vector × escalar, escalar × vector o espinor × espinor, y es un octeto | 7, 8, F3, lemas 3 y 4 | **puente** |
| **`OneField`** (D = 8, 24 + 12) | un solo campo puede pagar, y se une a dos gluones con fuerza no nula | lema 4, (A0), 4.3 pasos 2 a 5 | **puente** |
| `Row13` (D = 8) | las cuentas de cargas cierran | 13 con (U) | fila |
| `F3` (D = 8) | toda la materia de color con mano pesa, con el color entero | F3 | hecho |

**Frases que van en los tipos o en las definiciones,** no en la lista:
- color con mano solo 3 y 3̄;
- un solo nivel de giro propio por lado;
- las fórmulas de manual: sitio k·dim/(k + h); peso de un color C/(k + 3), con C ≥ 4/3 si no es neutro; peso de un vector y de un espinor de so(6).

## 2. Los seis puentes de antes, uno a uno

| Puente de core-lean2 | Ahora | Qué prueba Lean | Qué queda a mano |
|---|---|---|---|
| 1. `BridgeClosure`, la ecuación | **demostrada** (`Pushed.equation`) | los conmutadores ⟹ la ecuación para toda n grande ⟹ las dos igualdades | `Push`: que el empujón tiene esa forma |
| 2. `BridgeAntiparticles` | **en parte** (`hand`) | giros al revés + rotaciones ⟹ solo D = 4, 8, 12… *La tabla de manos ya no se pone* | `Lemma10` |
| 3. `BridgeFit` | **en parte** (`leftover_nonneg`) | un contenido con normas positivas no es negativo | que el sitio se reparte así |
| 4 y 5. `BridgeGluons`, `BridgeNeutral` | **juntos en uno** | en un lado de 12, vector y espinor son neutros y ningún octeto es ligero (`no_colour_12`) | `Gluon`: la lista de mitades |
| 6. `BridgeOneField` | igual | – | `OneField`, con k₃ ≠ 0 dentro |

*De seis puentes quedan cinco, y más abajo.* Además salen de la lista «una dirección de espacio» (D ≥ 4 sale del gravitón: D = 3 no tiene) y «los niveles no son negativos» (sale de las normas).

## 3. Los teoremas

| Teorema | Qué dice |
|---|---|
| `CorePush.sum_down` | la suma finita n(n−1)/2, por inducción |
| `CorePush.first_order`, `second_order` | las dos mitades del cálculo; cada una da n²(n − 1) |
| **`CorePush.push_bracket`** | lo que valen los dos empujones en la vibración n: 2n²(n−1) − 2nw − (c/12)(n³−n) − (k+κ)n³ |
| **`CorePush.Pushed.equation`** | (c/12 + k + κ − 2) n³ = (c/12 − 2a) n para toda n grande |
| `CorePush.two_values` | bastan dos n distintas, sean las que sean |
| `CorePush.Pushed.solved` | c = 24a y 2a + k + κ = 2 |
| **`CoreNorms.Remainder.bounds`** | k ≥ 0, κ ≥ 0, peso ≥ 0 y s² ≤ 2k × peso, desde conmutadores, normas positivas y suelo de energía |
| `CoreNorms.leftover_nonneg` | un contenido no es negativo |
| **`CoreLawFinal.theorem_one`** | cada lado es (1, 24, nivel 0) o (1/2, 12, nivel 1) |
| `CoreLawFinal.le_twenty_six`, `le_ten` | 26 y 10 |
| `CoreLawFinal.hand`, `four_or_eight` | la mano; y «4 u 8» sin las cuatro hipótesis de D = 8 |
| `CoreLawFinal.no_colour_12`, `no_twelve_twelve` | el color y los lados de 12 |
| **`CoreLawFinal.law_four`** | las doce ⟹ D = 4 |

Sin `sorry` ni `native_decide`. Axiomas de los trece que he mirado, `law_four` incluido: `propext`, `Classical.choice`, `Quot.sound`, los habituales.

**La cuenta es con operadores, no solo con las sumas.** El empujón es la suma infinita de verdad: en cada estado se para, y así está escrito (`IsPush`). Vale con cualquier número de direcciones. El otro lado de la cuerda entra como operadores que conmutan con este, y no aporta.

## 4. Lo que ha salido al escribirla

1. **«Nivel entero» no hace falta en ningún sitio.** En el paso 1 ya se sabía. *En D = 8 tampoco:* el sitio 3 da nivel ≤ 9/5, y ahí un octeto pesa al menos 3 ÷ (9/5 + 3) = 5/8, más que 1/2. El texto usa «nivel 1, luego pesa 1»; basta con menos.
2. **El lema 7 usa menos conmutadores de los que parece.** No usa los del giro propio con la energía local, ni los del giro propio con la fase. Del giro propio solo pide el del plano 1-2 consigo mismo.
3. **El trozo sin vibraciones, R, sí pide algo:** que R aplicado al estado más bajo siga siendo de los más bajos. *Es verdad porque R no cambia el peso, pero el texto solo dice «no tiene α y se cae».* Texto propuesto para el lema 7: «R keeps the weight, so Rφ is again lowest; and it has no α: it drops out».
4. **El peso del estado se cancela solo.** Puede cambiar con n sin que pase nada.
5. **La cota s² ≤ 2k × peso sale de una norma:** la de (L₋₁ − x S₋₁)φ, que es 2·peso − 2xs + x²k para todo x. No hace falta citarla.

## 5. Qué trabaja, con números

*Números, no cuerdas. Aquí los lados se ponen de 24 o de 12 a mano, porque Lean no construye operadores.*

| Quito | D que vuelve | Teorema |
|---|---:|---|
| nada | 4 | `consistent_numbers` |
| `Lemma10` | 10 | `need_lemma10` |
| `Rotations` | 10 | `need_rotations` |
| `F2` | 10 | `need_hand` |
| `Gluon` | 8, con 12 + 12 | `need_gluon` |
| `OneField` | 8, si el campo no se une a los gluones | `need_one_field` |
| `Row13` | 8 | `need_sums` |

Para `F3`, y para quitar la ecuación, las normas, el gravitón, el sitio o F1, valen los ejemplos de `CoreLaw.lean` con la lista anterior. *No los he rehecho con la nueva.*

## 6. Lo que NO se ha comprobado

- **Que existan operadores con las propiedades de `Push`, `Halves` y `Fit`.** Si no existieran, el teorema sería cierto y vacío. Lean no lo descarta. Por programa ([core_lean3.py](../scripts/core_lean3.py), fracciones exactas, 5 segundos; [salida](../data/core_lean3.txt)) probé cada conmutador, la forma del empujón, los giros y el cierre en los estados bajos de tres lados: 24 bosones; 8 + 8; y 11 con una corriente neutra. **Ningún fallo.** *Son estados hasta nivel 2 (hasta 3/2 con fermiones), modos ±1 y ±2, y R = 0 en los tres: el trozo R no se ha probado ahí.*
- **Los cinco puentes.** El más cargado sigue siendo el primero, ahora como lemas 1 a 6, con (P), (W), (S′), (J) y (R) dentro. *Los huecos que encontró Astra están ahí y en `Lemma10` y `OneField`: Lean no los ve.*
- Que las fórmulas de manual de la sección 1 sean las correctas: entran como definiciones.
- **Compilado:** cada archivo por separado, en local, con Lean 4.37.0-rc2 y el Mathlib ya hecho, solo lectura; 5 a 12 segundos y 2,2 GB. *No el proyecto entero, ni las tres líneas nuevas de `FourDStrings.lean`.* GitHub no ejecuta Lean solo. Ni pytest.
- Un autor, sin segundo lector.

## 7. Registro propuesto

*Todos los «formal»: comprobado en local, archivo a archivo.*

| ID | Title | Status |
|---|---|---|
| R16220 | The equation of step 1, (c/12 + k + kappa - 2) n^3 = (c/12 - 2a) n for all large n, follows from the brackets of vibrations, local energy, own turn and neutral current, the form of the push and the bracket of two pushes, for any number of directions | formal: `CorePush.Pushed.equation`, `push_bracket`; the form of the push is a hypothesis (Lemmas 1 to 6, by hand) |
| R16221 | Two different vibrations are enough for c = 24a and 2a + k + kappa = 2 | formal: `CorePush.two_values`, `Pushed.solved` |
| R16222 | From brackets, positive norms and a floor of the energy: levels are not negative, a state of own turn s weighs at least s^2/2k, and a content is not negative | formal: `CoreNorms.Remainder.bounds`, `leftover_nonneg` |
| R16223 | Each side is (1, 24, level 0) or (1/2, 12, level 1), without assuming whole levels; ceilings 26 and 10 | formal: `CoreLawFinal.theorem_one`, `le_twenty_six`, `le_ten`; hypotheses `Push`, `Halves`, `Fit`, `F1` |
| R16224 | Reversed turns plus rotations leave D = 4, 8, 12, ...: the table of hands is a theorem and Lemma 10 a hypothesis | formal: `CoreLawFinal.hand` |
| R16225 | In D = 8 no massless half of a side of 12 is a colour octet, and vector and spinor halves are neutral, for every real level: level at most 9/5, octet at least 5/8 against 1/2 | formal: `CoreLawFinal.no_colour_12`, `no_twelve_twelve`; textbook weights enter as definitions |
| R16226 | The law of core-final closes by machine from twelve hypotheses, five of them steps by hand (before, thirteen and six); logic and arithmetic, no physics | formal: `CoreLawFinal.law_four`; operators with the brackets of `Push` are not built in Lean |
| R16227 | The hypotheses of `Push` hold on all tested low states of three known sides, 24 bosons, 8 + 8 and 11 with a neutral current, with R = 0 | symbolic, exact fractions, finite list of states: core_lean3.py |

**Dependencias:** R16221 de R16220; R16223 de R16221 y R16222; R16226 de R16223 a R16225, R15724 y R16180; R16227 de R15883.
**Notas propuestas:** R15720: «la edición final está en `CoreLawFinal.law_four`; esta sigue valiendo para la cuarta». R15728: «la ecuación del paso 1 ya no es hipótesis (R16220)». R15883: «el cálculo a mano para toda n, comprobado en Lean (R16220)». Libres: R16228 a R16239.

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 8. Siguiente paso

*Para que el teorema no pueda ser vacío:* construir en Lean los operadores de 24 bosones y probar `Push` para ellos. Es un trabajo aparte y no cambia la física. **Más útil para la ley:** el lema 6, la lista de campos, leído por otro modelo.
