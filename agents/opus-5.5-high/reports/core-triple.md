**Decisión en 4D que cambia: la ley en su versión A vuelve a tener una cuerda candidata. Con tres líneas de Wilson no cabe nuestro universo, pero con UNA sí queda una cuerda con tres familias, k_Y = 5/3 y sin fuerzas de más, siempre que un campo concreto se encienda. No hace falta pasar a la versión B por este motivo.**

> **Nota del 30 de diciembre de 2026, integración 68.** La cuerda que este informe llama **M56** es **M57** en todos los demás textos: M56 ya era la hija 51 de M43. Además, `core-m57` ha calculado lo que faltaba: el triplete oculto recibe masa² negativa, pero los tripletes de color la reciben más negativa en el mismo punto. **M57 queda en reserva** (R11851, que sustituye a R11714) y la versión A sola no tiene hoy candidata probada. Que 15 de los 18 campos «se enciendan gratis» vale para D = 0. Con D = 0 y F = 0 a la vez queda una fuerza más, y el triplete oculto no basta para apagarla (R11868, R11869).

# core-triple: ¿solo nuestras fuerzas?

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R11700 a R11714, solo propuestas. Rama `opus-5.5-high/core-triple`. Un autor, sin revisar, a nivel árbol. Programa: [core_triple.py](../scripts/core_triple.py), unos doce minutos. Salidas: [core_triple.txt](../data/core_triple.txt) y [core_triple.json](../data/core_triple.json).

## 1. En una página

**De dónde venimos.** La versión A de la ley lleva a la cuerda M50. Sus fuerzas son demasiado grandes y se cortan con *líneas de Wilson*: cambios de fase de las cargas al dar la vuelta a un plano. Hay tres planos, así que caben una, dos o tres líneas. `core-m53` encontró que las cuerdas con k_Y = 5/3 conservan siempre una fuerza de más, como B − L. Faltaba el caso de tres líneas.

**Paso 1. Cómo se apaga una fuerza.** Se enciende un campo neutro (sin color, sin carga débil, sin hipercarga) que la note. Si ningún campo neutro la nota, se queda para siempre.

**Paso 2. Un filtro que no necesita saber cuál es la hipercarga.** Hasta ahora había que elegir la hipercarga antes de preguntar. Se puede hacer al revés:

1. Tomo todos los escalares sin color ni fuerza débil, sean cuales sean sus otras cargas.
2. Busco las fuerzas que ninguno de ellos nota.
3. Si una de ellas actúa sobre los quarks y no puede ser la hipercarga, sobra. Da igual cómo se elija después la hipercarga.

**Paso 3. Tres líneas: lista completa, y no sirven.**

| Filtro | Quedan |
|---|---|
| Tríos de líneas que cumplen Cero en los 27 puntos (con repeticiones) | 184 490 |
| Con color y fuerza débil separados | 15 862, que son **17 clases** |
| Tres dobletes de quark netos | **3 clases** |
| k_Y / k_2 ≤ 5/3 | **0** |
| Sin fuerzas de más, para cualquier k_Y | **0** |

**Paso 4. ¿Qué fuerza sobra?** En dos de las tres clases vale 0 en los dobletes Q, +1 en un tipo de antiquark ligero y −1 en el otro. Es como una «carga débil derecha». En la tercera es el número bariónico de los quarks. **La primera es exactamente la misma que aparece en los 44 sitios con k_Y = 5/3 de dos líneas.** Ahí está la causa común de lo que vio `core-m53`: los escalares sin color ni fuerza débil no la notan.

**Paso 5. ¿Es una razón para cualquier número de líneas? No.** Al aplicar el filtro a todo, hay sitios con una línea donde no sobra nada. `core-m53` no los vio porque solo miró hipercargas hechas de fuerzas de tipo electromagnético. Si una parte de la hipercarga sale de una fuerza oculta mayor, que se rompe, aparecen **102 lecturas, en 7 clases de una línea, con k_Y = 5/3 y ninguna fuerza de más**.

**Paso 6. La mejor.** Propongo llamarla **M56**: clase 2 de una línea.

- Fuerzas de partida: SU(4) × SU(3) × SU(2)³ × U(1)⁸. Una parte del SU(4) y otra de un SU(2) entran en la hipercarga.
- Con todos sus campos neutros encendidos quedan SU(3) × SU(2) × U(1) y nada más.
- Las parejas de más de Q y de L ganan masa a primer orden.

**Lo primero que falla.** Encender *todos* los campos cuesta energía. De 18 campos neutros, 15 se encienden gratis. Dejan sin apagar un SU(3) oculto y una fuerza que toca a los quarks. Las apagan los otros tres, que son los tres colores de un triplete del SU(3) oculto. Los tres empujan esa carga hacia el mismo lado y nada los compensa. Hace falta que un lazo les dé masa² negativa, como al Higgs. **No está calculado.**

**Veredicto sobre la versión A.** Sola puede contener las tres familias, k_Y = 5/3 y solo nuestras fuerzas, con una línea y nunca con tres; que esa cuerda sea estable así está por ver.

**Qué añade a la ley 26 → 10 → 4.** Nada a la cuenta. Le devuelve una cuerda con la que seguir probándola.

| | Qué |
|---|---|
| **Impuesto** | las cinco frases de la versión A; la línea; el sitio de color, débil e hipercarga; los 18 campos encendidos |
| **Observado y usado** | cargas de las partículas; tres familias; ninguna otra fuerza de largo alcance sobre la materia |
| **Deducido** | ninguna cuerda de tres líneas con color y débil separados sirve, con ninguna hipercarga; M56 no conserva fuerzas de más si se encienden sus 18 campos; con solo los 15 gratis quedan dos |
| **Contraejemplo que lo tumbaría** | para M56: que la masa² a un lazo del triplete sea positiva. Para tres líneas: un escalar sin color ni fuerza débil que note la fuerza de la tabla; la lista es completa por clase |

## 2. La lista de tres líneas

*Numérico, exacto en tercios.*

1. Cada trío contiene un par, y todo par tiene que cumplir Cero. Parto de las 1829 clases de dos líneas de `core-m50`.
2. Para cada par, la tercera línea resuelve cuatro ecuaciones módulo 3. De las 3¹⁶ quedan 3¹². Se prueban todas en los 18 puntos nuevos.
3. Junto las repetidas con una etiqueta que no depende de la base. Cuenta cuántos vectores cortos de cada E₈ tienen cada juego de fases.
4. La etiqueta podría juntar dos cuerdas distintas. He comparado el espectro completo de 12 miembros de cada clase: **un solo espectro en las 17**. No he comparado los 15 862.

**Las tres clases con tres Q netos:**

| Fuerzas ocultas | Direcciones de carga que notan los escalares, de 13 | Fuerza que sobra sobre los quarks |
|---|---|---|
| un SU(2) (dos clases) | 10 | 0 en Q, + en un antiquark, − en el otro |
| dos SU(2) (una clase) | 10 | 1 en Q, −1 en todos los antiquarks |

Hay 13 porque son 16 cargas menos las tres de color y débil. Una de las 3 que faltan sería la hipercarga; las otras dos sobran. No son anómalas.

**Color o débil dentro de algo mayor.** Hay 7 clases más, con SU(4), SU(5) o SU(3)². Cinco no tienen tres Q netos y una está bloqueada. **Queda un caso abierto:** la clase con SU(4) × SU(2) y nada más no abeliano, con el color dentro del SU(4). Ahí el filtro no decide. La búsqueda de hipercargas agotó la memoria permitida. *No lo he seguido.*

## 3. El filtro en toda la lista

Un «sitio» es una clase con la elección de qué SU(3) es el color y qué SU(2) la débil.

| Líneas | Sitios con tres Q netos | Bloqueados para cualquier hipercarga | Abiertos |
|---|---|---|---|
| 1 | 70 | 22 | **48** |
| 2 | 202 | 162, entre ellos los 44 con k_Y = 5/3 | 40 |
| 3 | 3 | **3** | 0 |

**Lo que se puede decir a mano.** Un quark que viene en tres copias iguales, una por plano, tiene fase 1/3 bajo la operación en todos los puntos fijos. Por eso su producto con la carga de cualquier escalar de un punto fijo es −1/3 más un entero, o +1/3 según la orientación. Para Q, las longitudes solo dejan dos valores: −1/3 y 2/3. *Simbólico.* Eso explica por qué las cargas están tan atadas. **No basta para deducir la fuerza que sobra:** eso es un hecho de la lista, sin demostración.

## 4. Las 102 lecturas sin fuerzas de más

Todas con una línea y k_Y = 5/3 exacto.

| Clases | Lecturas | Q desde | Masa directa up / down / electrón | Fuerzas que quedan si solo se usan campos gratis |
|---|---|---|---|---|
| **2 y 6** | 64 | sin girar | sí / sí / no | **1** en 32 lecturas, 6 en las otras 32 |
| 27 | 6 | sin girar | sí / no / no | 3 |
| 10, 14, 25, 34 | 32 | sector del signo | sí / no / no | 5 o 9 |

«Fuerzas que quedan» no cuenta las ocultas de tipo SU(n). Las clases 2 y 6 dan las mismas tablas de partículas.

En las clases 27, 10, 14, 25 y 34 hay además una fuerza anómala que toca a los quarks. Las anómalas ganan masa solas, y no la cuento.

## 5. M56

- Tres veces la línea: (−1, 0, 0, 0, 0, 1, 0, 0) en el primer E₈; (−1, −1, 0, 0, 0, 1, 0, −1) en el segundo.
- 6Y = (−3, 3, −3, −3, −3, −3, −3, 3)/2 en el primero; (0, 0, −2, −2, −2, 0, 0, 0) en el segundo.
- **k_Y a mano:** 2 × (8 × 9/4 + 3 × 4) ÷ 36 = 2 × 30 ÷ 36 = 5/3.
- **Segunda vía.** El programa de `core-m53`, con números enteros y sin la fórmula habitual de las fases, prueba 4608 juegos de fases. Solo uno está libre de anomalías. Da los mismos 456 fermiones y 474 estados escalares, uno a uno.

**Fermiones:**

| Q | u | d | L | e | Dobletes de carga ±1/2 | Solteros de carga ±1/2 |
|---|---|---|---|---|---|---|
| 4 − 1 | 3 | 3 | 6 − 3 | 3 | 26 | 78 parejas |

**Escalares:** 6 dobletes de Higgs, 3 tripletes de color de carga entera, 15 fraccionarios y 63 solteros de carga 1/2.

**Masas a primer orden** *(rango máximo; coeficientes sin calcular):*

| | Todo encendido | Solo los campos gratis |
|---|---|---|
| Pareja extra de Q | pesada | pesada |
| Parejas extra de L | las **3** pesadas | ninguna |
| Dobletes de carga 1/2 | 14 de 26 | 14 de 26 |
| Solteros de carga 1/2 | 68 de 78 parejas | 68 de 78 parejas |

**Lo demás que se ve ya:**

1. **Carga 1/2.** Quedan 12 dobletes y 10 parejas de solteros. En M53 los que quedaban a primer orden ganaban masa con siete campos. *Aquí no lo he mirado.*
2. **Up y down.** Nueve términos de cada tipo, con el mismo dibujo que en M53. Allí m_b ≪ m_t obliga a m_c ≈ m_t (R11647). *Espero lo mismo aquí; no lo he repetido.*
3. **Electrón.** Sin masa a primer orden.
4. **Intensidad de las fuerzas,** con su propia materia y masas elegidas: admite k_Y hasta 2,0 a 2,3 si alguna pesa como 1 TeV, y hasta 1,45 a 1,65 si ninguna baja de 10¹⁰ GeV. El 5/3 cabe, pero pide materia extra por debajo de 10¹⁰ GeV.
5. **Taquión.** Como sus hermanas: el plano que lleva la línea tiene que medir más de 1,24 en L², con el punto SU(3) en 1.

**Contra las otras:**

| | **M56** | M53 | M55 | M43 |
|---|---|---|---|---|
| Versión de la ley | A | A | A | B |
| Líneas | 1 | 2 | 1 | – |
| k_Y / k_2 | 5/3 | 5/3 | 5/3 | 5/3 |
| Fuerza de más con todo encendido | **ninguna** | B − L | número bariónico | ninguna |
| ¿Se enciende gratis? | casi: falta un triplete | – | falta el de la débil | sí |
| Carga 1/2 suelta | sí | sí | no | ver su informe |
| Up pesados | 3 a primer orden con seis Higgs; con uno, espero 2 iguales | 2 iguales | 2 o ninguno | 2 iguales |
| Supersimetría | no | no | no | sí |
| Estado | candidata | apartada | apartada (`core-m55`) | candidata |

*La columna de M43 viene de `guarded-build` y `core-depths`; la de M55, de `core-diag` y `core-m55`.*

**M56 no es mejor que M43 como vacío.** Es la mejor de la versión A.

## 6. Correcciones y límites

- **R11645 (`core-m53`)** es cierto en su lista, las hipercargas hechas de U(1). No vale para toda la versión A: con la hipercarga en parte dentro de fuerzas ocultas hay 102 lecturas que la incumplen.
- **`core-m53`, «no tengo una razón a mano para que ocurra siempre con 5/3»:** ya se sabe qué fuerza es, la misma en los 44 sitios. Sigue sin haber demostración.
- **`core-hyper`, R11549:** decía «no seguidas» de estas lecturas. Están seguidas las de k_Y ≤ 5/3: de 11 120, 102 pasan.
- «Gratis» quiere decir D = 0 para las cargas no anómalas, en los pesos. No he mirado F, ni el signo de la parte anómala, ni un mínimo.
- El filtro usa escalares sin masa a nivel árbol. No excluye romper con campos compuestos o masivos.
- No he buscado fuerzas de color o débil dentro de otras mayores con una o dos líneas.
- No he mirado el protón ni las interacciones de más de tres campos en M56.
- No afirmo que M56 sea nueva: arXiv:1407.6362, citado en `core-m50`, tiene 128 modelos con k_Y = 5/3 y no los he comparado.
- Ejecutado: todos los mandatos de `core_triple.py` y `ruff`. Ni pytest ni Lean. La lista de k_Y ≤ 5/3 con fuerzas ocultas es la guardada por `core_hyper.py scan 5/3 hid`, no la he rehecho.

## 7. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11700 | Three order-3 Wilson lines on M50 with nothing turned below zero on the left at the 27 fixed points: 184490 triples (a two-line class and a third line); 15862 keep SU(3) and SU(2) as factors and fall in 17 classes | numerical, complete list; classes by a hash, checked on 12 members each |
| R11701 | Only 3 of the 17 classes have three net quark doublets and none has k_Y <= 5/3 with exact families, hypercharge allowed inside hidden forces | numerical, complete search |
| R11702 | In those 3 classes, for every choice of hypercharge, an extra non-anomalous U(1) acts on the net quarks and no massless scalar without colour and weak force feels it | numerical, complete lists of scalars |
| R11703 | Test that does not choose Y, one, two, three lines: 22 of 70, 162 of 202 and 3 of 3 places with three net quark doublets are blocked | numerical |
| R11704 | In all 44 two-line places with k_Y = 5/3 and Y in the U(1)s the unfelt charge is 0 on Q, + on one kind of light antiquark and - on the other; two of the three-line classes have the same one | numerical; no proof |
| R11705 | A quark that comes in three equal copies has product -1/3 modulo 1 (up to orientation) with the charge of every fixed-point scalar; for Q only -1/3 and 2/3 | symbolic |
| R11706 | One-line daughters of M50 with k_Y = 5/3, Y partly inside a hidden force: 102 readings in classes 2, 6, 10, 14, 25, 27, 34 keep no extra non-anomalous U(1) when every neutral scalar is on | numerical |
| R11707 | M56 (class 2, vectors given): three net families, k_Y = 5/3, SU(3) x SU(2) x U(1) only with its 18 neutral fields on; fractional charge 1/2 only | numerical |
| R11708 | Second route for M56 (whole numbers, one anomaly-free choice of 4608 vacuum phases): same 456 Weyl fermions and 474 scalar states | numerical, exact integers |
| R11709 | M56, first order, generic rank: the extra Q pair and the three extra L pairs are heavy; 12 doublets and 10 pairs of singlets of charge 1/2 are not | numerical upper bound |
| R11710 | M56: 15 of the 18 neutral fields take part in D = 0; they leave a hidden SU(3) and one U(1) that acts on quarks; the other three are one triplet of that SU(3) with equal U(1) charge | numerical |
| R11711 | One loop, own matter with chosen masses: M56 admits k_Y / k_2 up to 2.0 to 2.3 (masses from 1 TeV) and 1.45 to 1.65 (from 1e10 GeV) | numerical estimate |
| R11712 | Three lines with colour or weak force inside larger forces: 7 classes, one place undecided (SU(4) x SU(2), colour inside SU(4)) | numerical, open |
| R11713 | SCOPE of R11645: it holds for hypercharges in the U(1)s only | correction |
| R11714 | Version A alone can hold three families, k_Y = 5/3 and only our forces with one line, provided one hidden triplet is switched on at a cost at tree level | conclusion; vacuum not shown |

R11715 a R11719 quedan libres.

**Mapa.** M56: **candidato** de la versión A; falla que un triplete oculto se encienda pagando energía. Tres líneas de M50: **descartado** con color y débil separados. Clase de tres líneas con SU(4) × SU(2): **abierto**. Clases 27, 10, 14, 25, 34 de una línea: **en reserva**.

**Siguiente paso.** La masa² a un lazo del triplete oculto de M56. Es un campo sin girar, una copia por plano, así que se obtiene moviendo la energía de vacío de M50 con una línea continua en su dirección. Si es negativa, M56 pasa a ser el laboratorio principal de la versión A. Si es positiva, caen M56 y las otras 31 lecturas de su tipo.
