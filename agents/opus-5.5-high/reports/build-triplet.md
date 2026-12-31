> **Nota del 31 de diciembre de 2026, integración 104.** Registrado como R17177 a R17188. Un autor, sin lector. *Las ocho cuerdas de la sección 5 no sirven:* build-heavyone las ha mirado y ninguna junta sus copias (R17189).

**Construido:** las matrices de masa de quarks y electrones de la cuerda E8 × E8 × E6 con exp(2πiY), donde cada trío de familias cuelga de una SU(3) oculta, y lo que queda de ellas al romper esa fuerza con campos neutros de la propia cuerda.

**Qué cambia:** «familias = triplete oculto» se conserva **corregido**. Vale para Q. No vale si su compañero diestro cuelga de la *misma* SU(3) en el mismo sentido: entonces las masas a primer orden son (0, m, m), lo contrario de lo observado. La forma «una pesada» pide que Q y su compañero sean tripletes de fuerzas ocultas *distintas*, o que el compañero sea neutro. Ocho cuerdas guardadas con tres familias y k_Y/k₂ = 5/3 la permiten por cargas.

**Nuevo / comprobación.** *Nuevo en esta línea:* el patrón exacto de esta cuerda para los tres tipos de masa; el paso con cuatro valores iguales y lo que deja; que ninguna de las 2010 lecturas guardadas con Q en triplete tiene masa up a primer orden; la señal en K⁰–K̄⁰ que distingue los dos casos. *Comprobación de algo conocido:* (0, m, m) del tensor antisimétrico, la relación de Cabibbo y el fallo de V_cb en matrices de este tipo, y la forma «vector por vector», que `core-level2` ya vio en M49. No he hecho una búsqueda completa de bibliografía.

# build-triplet: ¿qué masas fuerza un triplete oculto de familias? (R17177 a R17188, propuestas)

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. Rama `opus-5.5-high/build-triplet`. Un autor, sin lector, nivel árbol, supersimetría sin romper. Programa: [build_triplet.py](../scripts/build_triplet.py), minuto y medio en total. Salida: [build_triplet.txt](../data/build_triplet.txt). Parte de `build-three` @ 61780364. Sin rastreos nuevos y sin ajustar masas.

## Para el propietario

**Paso 1. La idea.** En esta cuerda las tres copias de un quark son los tres «colores» de una fuerza oculta. Las llamo 1, 2 y 3. ¿Qué masas salen de ahí?

**Paso 2. La regla de los tres índices distintos.** Una masa une Q, d y Higgs. Aquí los tres llevan índice oculto, y la unión solo existe si los tres son distintos, como en un barión. Enciendo el Higgs número 3:

- Q número 1 se une con d número 2. Masa m.
- Q número 2 se une con d número 1. La misma masa m.
- Q número 3 repite el número del Higgs, y no se une con nadie. Masa 0.

Resultado: **0, m, m**. Girar el Higgs hacia otra dirección no lo cambia. En la naturaleza hay uno pesado y dos ligeros. Sale justo al revés.

**Paso 3. ¿Y los otros quarks?** En esta cuerda:

| Masa | Con un Higgs encendido, a primer orden |
|---|---|
| Quarks down | dos iguales, en un solo trío; el resto, cero |
| Electrones | dos iguales, iguales también a las de los down |
| Quarks up | dos iguales, y cada una une un quark del trío con uno que tiene espejo |

**Paso 4. ¿Es cosa del triplete o de esta cuerda?** Del triplete. La regla general depende de cómo cuelga el compañero diestro:

| Q | Compañero | Higgs | Masas a primer orden |
|---|---|---|---|
| triplete | triplete | triplete | 0, m, m |
| triplete | antitriplete | neutro | m, m, m |
| triplete | neutro | antitriplete | **0, 0, m** |
| triplete de una SU(3) | triplete de **otra** SU(3) | antitriplete de las dos | **0, 0, m** |

Las dos últimas filas dan una pesada y dos ligeras. No hace falta abandonar la idea: hace falta que las dos mitades del quark cuelguen de sitios distintos.

**Paso 5. Romper la fuerza oculta.** La cuerda tiene campos neutros con índice. Enciendo el número 3 y la fuerza pasa de SU(3) a SU(2). Hay una forma limpia: cuatro campos con el mismo valor, que no cuesta energía al orden mirado. Entonces:

- *Up.* Si el Higgs lleva también el índice 3, sale **una pesada y dos sin masa**. Es la forma buena. Pero su tamaño depende de otra masa que esta cuerda no da a los primeros órdenes, así que no sale un top pesado.
- *Down.* Siguen saliendo 0, m, m, con el cero en la familia del up pesado. La única dirección del Higgs que lo evitaría se la come la fuerza al romperse.

**Paso 6. Qué predice.** Si las dos mitades del quark down cuelgan de la misma SU(3), y solo hay además una masa directa para la tercera familia:

| | Predicción | Medido |
|---|---|---|
| Mezcla entre familias 1 y 2, parte de los down | √(m_d/m_s) ≈ 0,22 | 0,227 |
| Mezcla entre familias 2 y 3 | entre 0,073 y 0,194 | **0,041** |

La primera es una relación conocida y bonita. **La segunda falla.**

**Paso 7. Una fuerza entre familias.** Los bosones de la SU(3) oculta cambian una familia en otra. Un kaón se convertiría en su antipartícula. Lo medido obliga a que su masa entre su acoplo pase de 10⁷ GeV. Rota cerca de la escala de la cuerda, está miles de millones de veces por encima: ni se ve ni molesta.

**Paso 8. ¿Qué cuerdas guardadas sirven?** De las 31 cuerdas con lecturas de tres Q sin espejos, 23 tienen los tres Q como triplete oculto. **Ninguna da masa a un up a primer orden.** En ocho de ellas, con fuerzas que casan, encender un valor neutro da masa a un solo Q, si solo miro las cargas. M30, M43 y M51 no son de este tipo: su tres viene de otro sitio.

| | |
|---|---|
| **Impuesto** | la cuerda, la lectura de quarks y qué campos se encienden |
| **Deducido** | las masas de los pasos 2 a 5 |
| **Primer fallo** | los down y los electrones: dos iguales y el cero en la familia equivocada |

*Confianza: pasos 2, 3 y 8, comprobados por código; paso 4, a mano; paso 5, por código más argumento a mano; pasos 6 y 7, a mano con datos publicados.*

---

## 1. Primer orden en la cuerda (R17177, R17178)

*Numerical.* Enciendo **una** componente de un Higgs. Cada componente de quark encuentra como mucho un compañero, así que las masas son g·h o cero y los signos no importan. Copias por trío: T₀ = (1,1,1; 15b,3,1), T₄ = (1,3b,1; 15b,1,1) y X = (1,1,2; 20,1,1), que tiene espejo.

| Higgs encendido | Clase | Componentes | Quién pesa |
|---|---|---:|---|
| Hu en (15b,3) o (3b;15b) | 0 y 4 | 6 + 6 | nadie |
| Hu en (1,1,2; 6b,3b,1) | 3 | 12 | Q de T₀ con u de X; Q de X con u de T₀ |
| Hu en (1,3,2; 6b,1,1) | 5 | 12 | Q de T₄ con u de X; Q de X con u de T₄ |
| Hd en (1,1,1; 6,3,2) | 0 | 24 | 2 × Q de T₀ con d; 2 × e con L |
| Hd en (1,3b,1; 6,1,2) | 4 | 24 | 2 × Q de T₄ con d; 2 × e con L |

- En todos los términos con tres índices ocultos (Q d L, L L e, u d d) los tres son distintos. Ningún término mezcla los dos tríos.
- Ninguna masa up une dos quarks netos: siempre entra X.
- Up y down no comparten Higgs. Los down y los electrones usan un multiplete que también es el de L, de ahí que u d d y Q d L tengan fuerza g.
- Los neutros no sienten ninguna de las 20 raíces de un SU(5) que contiene color, débil e Y. **Encender neutros no parte ese SU(5).** Por eso electrón y down pesan igual a este orden, y los bosones X e Y no pesan. Es un fallo de esta cuerda, no del triplete.

**Corrección a la idea de partida.** El argumento del coordinador vale para down y electrones. Para los up el patrón (m, m) tiene otra causa: 15b·20·6b es simétrico al cambiar Q por u, y une dos multipletes distintos.

## 2. La regla general (R17179, R17180)

*Symbolic, a mano.* Una SU(3) de nivel 1 solo admite materia en 1, 3 y 3b. Faltan el 6 y el 8. Con eso:

1. **3 · 3 · 3.** M_ij = ε_ijk h_k. Una matriz antisimétrica de 3 × 3 tiene masas (|h|, |h|, 0) para cualquier h.
2. **3 · 3b · 1.** M_ij = δ_ij h.
3. **3 · 1 · 3b.** M_i = h_i para cada copia del compañero. Con una copia, una masa. Con varias copias y un solo vector h, también una.
4. **Compañero en varias copias de triplete y Higgs repartido entre ellas,** antes de hacer pesada ninguna. Con K la matriz (índice, copia) del Higgs, M M† = tr(KK†) − (KK†)ᵀ. Luego m₃² ≤ m₁² + m₂²: el más pesado no puede despegarse.
5. **A todo orden, mientras quede SU(2) de familias sin romper y Higgs neutro bajo ella:** dos dobletes solo dan un invariante, el antisimétrico. Con Q y compañero en 3 las masas son (a, a, B). Con el compañero neutro, dos quarks quedan exactamente sin masa.

Para una sola pesada con los dos en 3, hace falta a ≪ B. Pero a existe a primer orden y B no. **El orden natural es el contrario del observado.**

## 3. Romper SU(3) → SU(2) (R17181 a R17184)

**La dirección.** *Numerical.* Cuatro campos neutros, uno de cada tipo, con índice oculto 3 y el mismo valor n:

    (1,1,2; 6b,3b,1)   (1,1,1; 6,3,2)   (6b,3b,1; 1,1,2)   (6,3,2; 1,1,1)

- Las cargas suman cero, y ninguna raíz une dos de ellos. Luego D = 0 para el grupo completo. No hay U(1) anómala. Hay 96 elecciones de este tipo.
- Ningún término de tres campos lleva dos de ellos. El de los cuatro juntos está permitido por cargas y prohibido por los números derechos. F = 0 a tres y a cuatro campos. *Más arriba no está mirado.*
- Quedan SU(5)² × SU(2)² × U(1)³ (y E6), desde SU(6)² × SU(3)² × SU(2)². Las dos SU(2) que quedan son las de familias.
- Es la misma dirección en los dos bloques. Aquí sí hay **un paso natural**, pero no tiene escala propia: n es libre.

**Up.** *Numerical y a mano.* El valor une 10₃ con el espejo de X. Con una masa M para la pareja X:

1. Queda ligera una mezcla de 10₃ y X, con tan θ = g n / M.
2. Higgs con índice 3: masas (g h sen 2θ, 0, 0). **Una pesada**, como mucho g h, y dos que la SU(2) deja exactamente en cero.
3. Higgs con otro índice: (m, m, 0) otra vez.
4. Al integrar X sale M_ij ∝ h_i n_j + n_i h_j. Si el ángulo entre h y n es φ, las masas son 1 + cos φ y 1 − cos φ. Luego m_u = 0 y m_c/m_t = tan²(φ/2).

**Lo que falla en los up.** M no existe con uno ni con dos valores: 240 términos pasan las cargas y ninguno pasa los números derechos. Con cuatro valores lo permiten las cargas; no he mirado más. Si M es mucho menor que g n, el top pesa del orden de 2M/n veces h. **Esta cuerda tiene la forma, no el tamaño.** *El control: 132 de 132 términos Q u H N permitidos por carga sí pasan la regla derecha.*

**Down.** *Numerical.* Al romper, el segundo valor hace pesadas dos parejas d–d* y L–Hu, de índices 1 y 2. De los cuatro Hd con índice 3:

- Uno solo daría masa a esos d ya pesados, y dejaría sin masa a los ligeros. **Es justo el que se come la fuerza** al pasar de SU(6) a SU(5).
- Los otros tres dan (m, m, 0) a las familias 1 y 2. Cada uno mira a una de las tres copias de d que quedan. Qué copia acaba ligera lo deciden órdenes más altos: en 3 de los 9 cruces la masa está, y en 6 no.

Así que el choque con lo observado se puede evitar en 6 de 9 casos, pero no queda ninguna masa down a primer orden y nada predice la del bottom.

## 4. La comprobación con datos (R17185, R17186)

*A mano, con datos abiertos. No es un ajuste: tres masas fijan tres números y se miran las mezclas.* Supongo que los down tienen la parte antisimétrica completa más **una** masa directa B en la dirección del valor. Una rotación deja

    |  0   a   0 |
    | -a   0   c |
    |  0  -c   B |

y todas las fases se absorben. Con las masas a M_Z de [Antusch y Maurer](https://arxiv.org/abs/1306.6879): a/B = 0,0044 y c/B = 0,137.

- Mezcla 1–2 por los down: 0,220. Medida 0,227. *Es la relación de Gatto, Sartori y Tonin, conocida.* El triplete la da porque pone ceros en la diagonal y el mismo tamaño en (1,2) y (2,1). Los up añaden un ángulo libre, así que no es una predicción cerrada.
- Mezcla 2–3: 0,133 por los down y 0,060 por los up. V_cb queda entre 0,073 y 0,194 para cualquier fase. El [PDG](https://pdg.lbl.gov/2024/reviews/rpp2024-rev-ckm-matrix.pdf) da 0,0411 ± 0,0012. **Falla por un factor 1,8 en el mejor caso.** Los cocientes cambian poco con la energía; no los he corrido.
- Además a/B y c/B piden que lo de primer orden sea entre 7 y 230 veces menor que B, que es de orden alto.

[King y Ross](https://arxiv.org/abs/hep-ph/0108112) construyen un modelo de familias en SU(3) que funciona. Sus Higgs son **neutros** bajo SU(3), la masa sale de dos valores, y añaden simetrías discretas para prohibir términos. También necesitan SU(3) → SU(2) → nada. Aquí el Higgs lleva índice, y ahí está la diferencia.

**Bosones de familia.** Con los cuatro valores, los que cambian la familia 3 pesan g·n. Si un segundo juego de valores n′ rompe la SU(2), los que cambian 1 en 2 pesan g·n′.

- Si Q y d* son tripletes en el mismo sentido, un solo bosón une (d̄ s) zurdo con (d̄ s) diestro. Da K⁰ ↔ K̄⁰ a nivel árbol aunque los tres bosones pesen igual, con coeficiente g²/M² = 1/n′².
- El límite de [UTfit](https://arxiv.org/abs/0707.0636) para ese operador, |Re C₅| < 1,0·10⁻¹⁴ GeV⁻², da **n′ > 1,0·10⁷ GeV**. Con fase grande, 1,4·10⁸ GeV.
- Si d* es neutro o antitriplete, y los tres bosones pesan igual, ese término no aparece. Es una diferencia de física entre los dos casos.
- Con n′ a una centésima de la escala de la cuerda sobran más de ocho órdenes de magnitud.

*Supone que las masas observadas son casi diagonales en familias, como pide m_d ≪ m_s. En el límite exacto (m, m) la corriente es vectorial y no hay efecto.*

## 5. Las cuerdas guardadas (R17187, R17188)

*Numerical, sobre las 441 y las lecturas de `core-heavy`. Nada nuevo rastreado.* Lecturas con exactamente tres Q y sin espejos: 2151, en 31 cuerdas.

| | Lecturas | Con masa up a primer orden |
|---|---:|---:|
| Los tres Q son un triplete de una SU(3) oculta | 2010 (23 cuerdas) | **0** |
| No lo son | 141 (12 cuerdas) | 75 |

Los 75 coinciden con la tabla de `core-heavy`. Cuatro cuerdas están en las dos filas. Para los down, 129 de las 2010 tienen término, **siempre 3 · 3b · 1**: tres masas iguales. El caso (0, m, m) no aparece en ninguna. Es propio de la cuerda de seis familias.

**Con un valor neutro, solo por cargas.** Para cada componente de Higgs y cada valor cuento cuántos Q pesan:

| Q que pesan con un valor | Lecturas de 2010 |
|---|---:|
| siempre uno | **1286** |
| uno o tres, según el valor | 217 |
| siempre tres | 72 |
| ninguno | 435 |

En 1045 de las 1286, los u forman un triplete de *otra* SU(3) oculta: la última fila de la tabla del paso 4. Con niveles (2, 2), k_Y/k₂ = 5/3, quedan 184 lecturas en ocho cuerdas de la lista: **145, 146, 289, 344, 354, 355, 366 y 394**.

**Aviso.** Son condiciones de carga. Faltan los números derechos, que las copias de color y débil se unan, y D = 0. `core-level2` ya vio que en M49 la forma «vector de Q por vector de u» existe y se pierde porque un valor no se puede encender.

## 6. Veredicto

| Frase | Estado |
|---|---|
| «Las tres familias son los tres colores de una SU(3) oculta» como criterio | **corregido** |
| Q, d y Higgs en el mismo triplete, con esa fuerza rota por un solo camino | **apartado**: (0, m, m) y V_cb |
| Q triplete de una SU(3) y u, d de otra o neutros | **se conserva**: una pesada a primer orden en valores |
| Un top de primer orden con Q en triplete | no lo tiene ninguna cuerda guardada |

El precio es claro: con Q en triplete, en lo guardado, la masa del top necesita al menos un valor encendido, y tiene que ser grande.

## 7. Límites

- Una cuerda de seis familias, una lectura, nivel árbol. Las reglas del apartado 2 sí son generales, con el nivel 1 que declaran.
- D = 0 es exacto en la dirección usada. F = 0 solo hasta cuatro campos, con una regla necesaria sobre los números derechos.
- La mezcla con M es una matriz de juguete con los términos reales y M libre.
- La prueba de V_cb supone una sola entrada directa. Con más entradas no hay predicción.
- Los bosones de familia: sin efectos de mezcla de masas ni de QCD más allá de los que lleva el límite de UTfit.
- No he mirado qué hace la SU(2) de familias si queda sin romper.
- De las 32 frases, esta cuerda incumple tres familias y «solo nuestras fuerzas».
- Ejecutado: `build_triplet.py` con sus cinco opciones y `ruff` sobre ese archivo. Ni pytest ni Lean. `stored` lee `three.pkl`, que escribe `core_441_writings.py three` y no está en git.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R17177 | In E8 x E8 x E6 with exp(2 pi i Y) one Higgs component gives exactly two equal first-order masses g h for down quarks and for leptons, inside one hidden triplet, with three different hidden indices; no term mixes the two trios | numerical |
| R17178 | In the same string every first-order up mass joins a net quark with one of the class that has mirrors; no neutral field feels an SU(5) that contains colour, weak force and Y | numerical |
| R17179 | For a level-one hidden SU(3) the first-order masses of Q in 3 are (0, m, m) with partner 3, (m, m, m) with partner 3b, (0, 0, m) with neutral partner or a triplet of another SU(3) | symbolic |
| R17180 | While an SU(2) of families is unbroken and the Higgs is neutral under it, masses are (a, a, B) to all orders for partner 3, and two quarks are massless for neutral partner; with several copies m3^2 <= m1^2 + m2^2 at first order | symbolic |
| R17181 | Four neutral fields with equal values break SU(3) -> SU(2) in both blocks with D = 0 for the whole group and F = 0 through four fields | numerical |
| R17182 | With that value and a mirror mass M the up masses are (g h sin 2 theta, 0, 0), tan theta = g n / M, if the Higgs has the hidden index of the value, and (m, m, 0) if not | symbolic; numerical check |
| R17183 | The mirror mass M does not arise with one or two neutral values, so the string has the shape of one heavy up but not its size | numerical |
| R17184 | Of the four Hd singlets of the family SU(2), the one that gives no first-order mass to light d is the one eaten by SU(6) -> SU(5); the other three give (m, m, 0) in 3 of 9 pairings with the light copy of d | numerical |
| R17185 | Antisymmetric first-order part plus one direct entry gives a down-side 1-2 mixing of 0.22 and V_cb between 0.073 and 0.194, against 0.0411 measured | numerical, published masses; hypothesis on the entry |
| R17186 | If Q and d* are triplets of the same sense, one family boson gives K0 - K0bar at tree level even with equal boson masses, and its mass over coupling must exceed 1.0e7 GeV | symbolic with a published limit |
| R17187 | In the 2010 stored readings whose three mirror-free Q are one hidden SU(3) triplet no first-order up term exists; the 75 readings that have one are all among the 141 others; the 129 down terms are all 3 x 3b x 1 | numerical |
| R17188 | In 1286 of those 2010 readings any one neutral value that closes Q u H by charge gives mass to one Q only; 184 of them, in eight strings, have levels (2, 2) and k_Y / k_2 = 5/3 | numerical, charges only |

R17189 a R17196 quedan libres.

## 9. Siguiente paso exacto

Tomar las ocho cuerdas de la sección 5 y cruzarlas con las 50 clases de `core-level2` que ya tienen D = 0 y copias unidas. Pregunta de sí o no para cada una: ¿puede tener valor, con D = 0, el campo neutro que da masa a un solo Q, y pasa los números derechos? Es una lista cerrada y ya guardada. Si alguna pasa, es una cuerda con familias en triplete, una pesada y fuerzas que casan. Si no pasa ninguna, el criterio se cierra para lo guardado.

## 10. Estado para el mapa

- Cuerda E8 × E8 × E6 con exp(2πiY) en los dos E8: **en reserva**, laboratorio. Dos masas down iguales y un SU(5) que los neutros no rompen.
- Familias como triplete oculto con el mismo triplete para Q y d*: **apartado**.
- Familias como triplete oculto con SU(3) distintas para Q y u: **abierto**, ocho cuerdas.
