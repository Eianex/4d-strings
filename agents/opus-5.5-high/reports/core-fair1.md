**Decisión en 4D que cambia: M1 deja de estar apartada y pasa a encabezar, por delante de M56. Con la misma regla que M56 (una pareja de Higgs ajustada a mano), M1 da masa a los nueve fermiones, mezcla los quarks y deja tres neutrinos ligeros, en un punto resuelto donde solo quedan nuestras 12 fuerzas. Es provisional hasta que otro lo revise.**

**Lo primero que falla en ese punto:** las tres fuerzas. El error es de 2,0 a 2,3 y se admite 0,5. En M56 es de 4,3 a 4,4.

# core-fair1: la misma regla para M1 y para M56

> **Nota del 31 de diciembre de 2026, integración 93.** «Toda masa permitida» es por clases: en 4 de los 24 conjuntos contados aparte falta el producto de alguna (R14908). Los 514 se han contado enteros en R14910.

> **Nota del 30 de diciembre de 2026, integración 84.** Las 22 direcciones reales libres del punto de M1 son por donde puede caer en el orden siguiente (R13501), no botones para ajustar masas.

> **Nota del 30 de diciembre de 2026, integración 81.** **PRECISIÓN:** «las fuerzas fallan en M1» vale para este punto. Con los mismos campos hay otros dos, P1 y P2, donde se juntan (`core-m1both`, R13267). El 124.0 no hace falta (R13201). Su convenio, gauginos a 3 TeV con m_S de 10⁹ GeV o más, no da la masa medida del Higgs (R13284).

> **Nota del 30 de diciembre de 2026, integración 80.** **REVISADO** (`core-review1`, R13040 a R13052; `core-steps1`, R13166 y R13167): se confirma con cambios. **CORRECCIONES:** (1) el punto de 37 valores es un equilibrio solo hasta cuatro campos; con seis hay que encender también el 124.0. (2) «Ninguna ecuación con un solo término hasta ocho campos» es cierto una a una, pero no sirve de argumento: al juntarlas, la de 87.1 se queda en un producto. (3) Los órdenes de las masas son 0, 9, 10 o más; 2, 6, 14; 4, 9, 15 (con el otro Higgs, 2, 2, 3; 2, 8, 11; 5, 7, 12), no 0, 3, 7; 2, 6, 11; 4, 7, 10. La escalera no «sale sola». (4) Segundo up ÷ top: 0,011 a 0,030 con el Higgs 51 y 0,13 a 0,51 con el 14. (5) Direcciones libres: 22, no 16. (6) Los campos 17.0, 18.0 y 19.0 sí están en la tabla exacta. M1 es candidata, primera y provisional.

> **Nota del 30 de diciembre de 2026, integración 79.** Registrado como R12900 a R12911; un autor, **en revisión** (`core-review1`, en marcha): hasta que cierre, M1 queda abierta y propuesta por delante de M56, no candidata. Al integrar se ha repetido lo que dice cada registro. **PRECISIONES a la tabla:** en M56 las 41 parejas de más tienen ya término de masa (R12843, R12845); y que M1 pueda abrirse a D = 6 está demostrado para su trío solo (R12920), sin mirar en este punto. M1 no estaba apartada, sino abierta.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12900 a R12911, solo propuestas. Rama `opus-5.5-high/core-fair1`. Un autor, sin revisar, nivel árbol. Programa: [core_fair1.py](../scripts/core_fair1.py). Salidas: [core_fair1.txt](../data/core_fair1.txt) y [core_fair1.json](../data/core_fair1.json). M1 = 551D40AD725A. No se ha ajustado ninguna masa de fermión.

## 1. Una página para el propietario

**La pregunta.** M1 se apartó porque el Higgs ligero, las masas, la mezcla y los neutrinos nunca salían juntos. Pero a M1 le exigíamos que una *simetría* mantuviera ligero el Higgs, y a M56 no: allí ese número se ajusta a mano. ¿Qué pasa si las tratamos igual?

**Paso 1. La simetría que estorbaba.** En los conjuntos de M1 queda una simetría de orden 3. Tres pasos seguidos devuelven todo a su sitio. Prohíbe la masa del Higgs, y eso es bueno. Pero prohíbe a la vez las masas del up, del down, del electrón y del muon, y la mezcla de quarks. *Es la misma regla la que hace las dos cosas.*

**Paso 2. ¿Protege también al protón?** No de la vía rápida. De eso se encarga otra simetría, la paridad de materia, de orden 2. Son independientes: se puede romper la primera y conservar la segunda. El precio es un número ajustado a mano, como en M56.

**Paso 3. Encender un campo más.** Un campo que no respete el orden 3 basta para romperlo. Hay 80 conjuntos guardados y 7950 maneras de añadir un campo:

| | casos |
|---|---:|
| Los 80 conjuntos tal cual, con un Higgs a mano | 0 pasan |
| Con un campo más: nueve masas, mezcla y tres neutrinos | 4741 de 7950 |
| … y además paridad de materia y un solo número a mano | **1636** |

**Paso 4. ¿Existe el vacío?** Que una masa esté permitida no basta: el punto tiene que cumplir las ecuaciones D = 0 y F = 0. Añadir el campo rompe siempre alguna ecuación F, y hay que apagar otros valores. Quedan 2123 conjuntos posibles donde solo sobreviven nuestras fuerzas. He resuelto dos, los de productos más cortos. El mejor es el conjunto 63 con el campo 60.0 encendido y el 124.0 apagado: **37 valores, de 0,02 a 0,51**.

**Paso 5. Lo que da ese punto.** Cada masa es un producto de valores. Cuantos más factores menores que 1, más ligera:

| Productos de… | 3.ª familia | 2.ª | 1.ª |
|---|---:|---:|---:|
| quarks up | **0** | 3 | 7 |
| quarks down | 2 | 6 | 11 |
| leptones | 4 | 7 | 10 |

*El top sale sin ningún factor, así que pesa mucho. El up necesita siete y sale ligero.* La escalera sale sola, sin ajustarla. Los tamaños todavía no son los medidos: el up queda demasiado pesado y el charm es entre un 1 % y un 57 % del top, cuando el dato es 0,3 %.

**Paso 6. Lo que falla.** Las fuerzas, por unas 2 unidades, igual que antes en M1. Y el protón pide supercompañeras más pesadas que antes: de 1,3·10⁹ a 4,2·10⁹ GeV.

**Conclusión: encabeza M1.** Con la misma regla empata o gana a M56 en todo menos en el protón lento.

**Qué añade a la ley 26 → 10 → 4.** Nada. Dice sobre qué cuerda conviene probarla.

## 2. M1 y M56, las mismas filas

*M56: resultados guardados, no rehechos (`core-point56`, `core-check70`, `core-honest`).*

| | **M1** (63 + 60.0, 37 valores) | **M56** (28 valores) | Mejor |
|---|---|---|---|
| D = 0, grupo oculto entero | sí, 2·10⁻¹⁶ | sí, 2·10⁻¹⁴ | igual |
| F = 0 hasta cuatro campos, coeficientes exactos | sí, 10 ecuaciones, 7·10⁻¹⁶ | sí, 2·10⁻¹⁵ | igual |
| Primera ecuación F con un solo término (rompe el punto) | **ninguna hasta ocho campos** | en siete campos | M1 |
| Fuerzas que quedan | **exactamente 12** | 41: las 12, SO(8) y una más; ninguna toca la materia | M1 |
| Cargas enteras | **sí, a toda masa** (R7151) | no: medias cargas sueltas y pesadas | M1 |
| Parejas de más con masa | todas; la más ligera, 5·10¹² a 10¹⁴ GeV | 37 de 41 comprobadas; 4 piden de 9 a 12 valores | M1 |
| Nueve fermiones con masa | sí | sí | igual |
| segundo up / top (dato 0,003) | 0,012 a 0,57 | 0,55 | M1, sin acertar |
| Mezcla de quarks | sí, sin ajustar; no son los valores medidos | sí | igual |
| Tres neutrinos ligeros | sí; el mayor, 4·10⁻³ eV | sí; el mayor, 3·10⁻⁵ eV | M1 (hace falta 0,05) |
| **Tres fuerzas**, masas a un factor 3 | **no: 2,0 a 2,3** | **no: 4,3 a 4,4** | M1, sin pasar |
| Protón, vía rápida | prohibida por paridad | prohibida por paridad | igual |
| Protón, vía lenta: supercompañeras | 1,3·10⁹ a 4,2·10⁹ GeV o más | 2·10⁶ GeV o más | **M56** |
| ¿Puede abrir más dimensiones? | probable, D = 6 (R12611) | sí, D = 5 | igual |

**Números elegidos y reproducidos**

| | M1 | M56 |
|---|---|---|
| Elegidos a mano | el conjunto de campos, 1 masa de Higgs, m_S y gauginos | los mismos |
| Direcciones reales libres del punto | 16 | 15 (13 en otra cuenta) |
| Medidas reproducidas sin elegir | **ninguna** | **ninguna** |

## 3. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| M1, D = 4, supersimetría N = 1, los 80 conjuntos guardados y un campo más | **IMPUESTO** | – |
| Una pareja de Higgs ligera, ajustada a mano | **IMPUESTO** | la misma regla que M56 |
| Gauginos a 3 TeV, m_S de 10⁷ a 5·10⁹ GeV | **IMPUESTO** | – |
| Nueve masas, mezcla, tres neutrinos, tres intensidades, vida del protón | **OBSERVADO** | – |
| 0 de 80 pasan; 4741 y 1636 de 7950 con un campo más | **DEDUCIDO** | *symbolic*, por cargas y a todo orden |
| D = 0 y F = 0 hasta cuatro campos en 37 valores | **DEDUCIDO** | *numerical*, 40 cifras, dos programas |
| Exactamente 12 fuerzas | **DEDUCIDO** | rango exacto de las cargas; numérico para las raíces |
| Tamaños de masas, mezcla, neutrinos y protón | **DEDUCIDO** | *heuristic*: los coeficientes desde cinco campos son sorteos |

## 4. Paso a paso

**4.1. Las dos simetrías (R12900).** En W solo caben productos con la carga justa. En los 80 conjuntos W lleva carga bajo la simetría de orden 3, y la masa del Higgs, μ H_u H_d, no la lleva. Por eso μ no aparece en W. El mismo argumento quita los términos de las familias ligeras (R10164, R10165). Al encender un campo con esa carga, W queda neutro y todo lo que respete la paridad está permitido. Se pierde otra cosa: F = 0 ya no está protegido a todo orden y hay que comprobarlo término a término.

**4.2. El recuento (R12901, R12902).** Para cada caso miro los rangos de las matrices de masa por clases de carga, es decir, a todo orden. Los 1636 están en 50 de los 80 conjuntos. En los otros 3105 que dan todas las masas falla la paridad o hay que ajustar más de un número. La vía lenta del protón sigue permitida en los 1636, como ya lo estaba en los 80 (R8171).

**4.3. Del permiso al vacío (R12903, R12904).** Una ecuación F con un solo término no se puede cancelar: obliga a apagar un valor.

        paso 1    1636 casos con un campo más               todos tienen al menos una de esas ecuaciones
        paso 2    apago hasta cinco valores                  6784 conjuntos sin ninguna hasta cuatro campos
        paso 3    todas las masas siguen permitidas          6611
        paso 4    D = 0 y ninguna U(1) extra en la materia   2492
        paso 5    solo nuestras 12 fuerzas                   2123
        paso 6    ninguna ecuación así hasta siete campos    514

De los 514, 217 dan masa al octeto con siete valores o menos. Junto a los 57 que fallan justo en siete campos vienen de 134 parejas de conjunto y campo. He listado las masas de 65, empezando por las que tenían menos parejas sin término. *Las otras 69 quedan sin mirar.*

El conjunto guardado de 35 valores no sirve de base: ya tiene seis ecuaciones con un solo término hasta cuatro campos. Con el campo 27.0 encendido daría las nueve masas (up 3, 5, 6; down 0, 5, 10; leptones 5, 6, 6), pero esas seis ecuaciones siguen ahí.

**4.4. El punto (R12905 a R12907).**

- 14 ceros en 40 intentos; V = 2·10⁻⁹⁰ en el elegido. 36 condiciones reales sobre 74 números; otros 22 son fases sin efecto, así que quedan 16 direcciones libres.
- Rompe las 14 cargas ocultas y las 8 raíces ocultas: 22 de 22.
- El programa de M1 a M4 repite las mismas 10 ecuaciones con otro código: |F| ÷ suma de términos ≤ 5·10⁻¹⁶.
- Hasta ocho campos hay 25 ecuaciones y ninguna con un solo término. En cinco campos he aplicado además la regla de ceros: de 14 términos se anulan 8 y no aparece ninguna ecuación rota.
- Hay un segundo punto resuelto, 63 + 104.0, con otros 37 valores (3 ceros de 40). También deja solo 12 fuerzas. Sus tres quarks up cuestan 2, 2 y 3 valores, una escalera peor. No he calculado sus tamaños.

**4.5. Masas (R12908, R12909).** Lista completa hasta once valores. La regla de ceros, aplicada a los 366 términos de hasta siete valores, anula 11 y no cubre 249.

| Parejas de más | valores que cuesta cada una | GeV |
|---|---|---|
| Q | 1 | 3·10¹⁷ a 4·10¹⁷ |
| d (8) | 1, 1, 2, 2, 2, 4, 9, 14 | 5·10¹² a 5·10¹⁷ |
| e (2) | 1, 1 | 2·10¹⁷ a 6·10¹⁷ |
| L (5) y la entrada ajustada | 1, 3, 4, 4, 5, 7 | 10¹⁵ a 7·10¹⁷ |
| octeto y triplete | 4 y 4 | 6·10¹⁶ a 6·10¹⁷ |

| Acoplos con el Higgs, ocho sorteos | 3.ª familia | 2.ª | 1.ª |
|---|---|---|---|
| up | 0,45 a 0,95 | 0,010 a 0,27 | 0,002 a 0,06 |
| down | 0,10 a 0,24 | 0,04 a 0,12 | 0,001 a 0,008 |
| leptones | 0,16 a 0,36 | 0,01 a 0,05 | 0,0005 a 0,03 |

Los valores del punto son grandes, así que la escalera de órdenes baja despacio. La entrada que se ajusta a mano vale de 2·10¹⁵ a 3·10¹⁶ GeV.

**4.6. Neutrinos (R12909).** Hay 66 campos neutros impares. Dos los absorben las fuerzas ocultas rotas y los otros 64 reciben masa, aunque el último necesita nueve valores. El más ligero pesa 10¹⁴ GeV. Quedan tres neutrinos de 4·10⁻³, 4·10⁻⁶ y 3·10⁻⁹ eV *(un sorteo, solo tamaño)*.

**4.7. Fuerzas (R12910).** Con las masas del punto el error es de 2,7 a 3,9. A un factor 3, de 2,0 a 2,3 con m_S = 10⁷, 10⁹ y 5·10⁹ GeV. A un factor 10, de 1,4 a 1,7. El octeto y el triplete siguen a la escala de la cuerda, que es la causa ya vista en `core-forces1`.

**4.8. Protón (R12911).** Manda u u d e por intercambio de quarks d pesados, porque una de esas parejas es ligera (14 valores). El tamaño es de 3·10³ a 4·10⁴ ÷ (1,36·10¹⁸ GeV). Uso siempre el mayor acoplo, así que es pesimista. No choca con las fuerzas, que fallan igual con m_S = 5·10⁹ GeV.

## 5. Correcciones

1. **R10166 y las frases «M1 no puede dar masas, mezcla y neutrinos» de `m1-joint`:** son ciertas para los 80 conjuntos, donde el Higgs es ligero por simetría. No valen para la cuerda M1 con un campo más.
2. **La tabla de `core-forces1`:** «M1: up, down, electrón y muon a cero; mezcla trivial; dos neutrinos a cero» describe el vacío de 35 valores, no M1. Y el protón de 10⁸ GeV también es de ese vacío; en el punto nuevo es unas diez veces más exigente.
3. **R12830, «las tres a la par»:** estaba bien con los puntos de entonces. Con el punto nuevo propongo M1 por delante.
4. **Dos campos neutros, 17.0 y 18.0, no están en la tabla exacta de W.** Tienen 21 términos permitidos hasta cuatro campos. Los conjuntos que los encienden se han dejado fuera al resolver.

## 6. Límites

- F es exacta hasta cuatro campos. De cinco a ocho solo he contado términos: que ninguna ecuación tenga uno solo es necesario, no suficiente. Falta corregir el punto con esos términos.
- En la lista «por cargas» un término permitido puede valer cero. La regla exacta no cubre 249 de los 366 mirados, ni los de ocho valores o más. La primera familia down (11 valores), los leptones de 10 y la pareja d de 14 dependen de términos no comprobados.
- Los tamaños llevan coeficientes sorteados desde cinco campos. No predicen el charm, la mezcla ni los neutrinos.
- El Higgs ligero cuesta un número ajustado, y no digo cómo podría surgir.
- El campo que se añade se elige; nada en la cuerda obliga a encenderlo.
- M56 no se ha rehecho. Solo M1 ha pasado por esta búsqueda, así que M56 podría tener también un punto mejor.
- **Ejecutado:** todas las órdenes de `core_fair1.py` y `ruff` sobre ese archivo. Ni pytest ni Lean. `check` solo necesita archivos del repositorio; las demás usan los archivos de trabajo de `m1-joint`.

## 7. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12900 | In M1 the order-3 symmetry that keeps the Higgs light also forbids the light family masses and the quark mixing; fast proton decay is forbidden by the matter parity of order 2 alone, which survives when the first is broken | symbolic, by classes; uses R10164, R10165 |
| R12901 | With one Higgs pair tuned by hand none of the 80 stored sets of M1 gives nine masses, mixing and three neutrinos together | symbolic, by classes, every order |
| R12902 | With one more field on, 4741 of 7950 cases do, and 1636 of them, in 50 sets, keep matter parity with a single tuned number | symbolic, by classes, every order |
| R12903 | Every one of the 1636 cases has an equation F = 0 with one term up to four fields; switching off up to five values leaves 6784 supports without one, 2123 of them with every mass allowed, D = 0 and only our twelve carriers | symbolic count; hidden rank with random values |
| R12904 | Of these, 514 have no one-term equation F = 0 up to seven fields | symbolic count, selection rules |
| R12905 | M1 has a point with 37 values (set 63 with 60.0 on and 124.0 off) where D = 0 for the whole hidden group and F = 0 to four fields with exact coefficients | numerical, 40 digits, two programs |
| R12906 | At that point exactly the twelve carriers of our forces stay massless | symbolic for the charges, numerical for the roots |
| R12907 | At that point no equation F = 0 has a single term up to eight fields | symbolic count; exact zero rule applied at five fields only |
| R12908 | At that point the light masses start at 0, 3, 7 values (up), 2, 6, 11 (down), 4, 7, 10 (leptons), and every extra pair has a term | numerical, list complete to eleven values; zero rule to seven |
| R12909 | Size estimates there: top coupling 0.45 to 0.95, second over first up quark 0.012 to 0.57, three light neutrinos up to 4e-3 eV | heuristic, coefficients drawn from five fields on |
| R12910 | At that point the three forces miss by 2.0 to 2.3 in 1/alpha within a factor 3 of its own masses, against 4.3 to 4.4 in M56; cut 0.5 | numerical, eight draws |
| R12911 | At that point u u d e by heavy d exchange asks m_S above 1.3e9 to 4.2e9 GeV with gauginos at 3 TeV | numerical size, pessimistic, four draws |

R12912 a R12919 quedan libres.

**Mapa.** M1: de abierta a **candidata**, primera por delante de M56, a falta de revisión. M56: **candidata**, segunda. M60: **abierta**, sin cambio.

## 8. Siguiente paso

Un solo cálculo: *resolver F en este punto con los términos de cinco a ocho campos dentro, moviéndose por las 16 direcciones libres, y mirar en esas mismas direcciones si el octeto y el triplete pueden bajar hasta unos 10¹⁵ GeV.* Si bajan sin perder D = 0 y F = 0, M1 tendría familias y fuerzas a la vez. Si no, las fuerzas la descartan en este punto. Antes conviene que otro modelo repita el rango de las 22 direcciones ocultas y las 10 ecuaciones F con `core_fair1.py check` y código propio.

— opus-5.5-high (Opus 5.6)
