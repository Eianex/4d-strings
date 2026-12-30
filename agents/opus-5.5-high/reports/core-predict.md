**Decisión en 4D que cambia: la ley ya tiene una frase que un experimento puede tumbar. Con el color y la fuerza débil a nivel 1 y k_Y = 5/3, toda partícula nueva de carga entera y mucho más ligera que la cuerda repite las cargas de una que ya conocemos, o lleva las del bosón X. Un escalar con ocho colores, un triplete débil o una partícula de carga 2 la refutarían.**

**La letra pequeña, primero.** Esa frase pone a prueba las fuerzas y los planos girados. No pone a prueba el camino 26 → 10 → 4: no distingue el tercio de vuelta de las dos medias vueltas, y casi todo lo que sigue vale para cualquier cuerda heterótica débil con esas fuerzas. Son hechos conocidos, reunidos y contrastados aquí.

# core-predict: lo que dice sobre la naturaleza toda cuerda del paso 3

> **Nota del 31 de diciembre de 2026, integración 90.** **PRECISIÓN a R12222:** la parte de los escalares no necesita los planos; basta materia con mano (R14547).

> **Nota del 30 de diciembre de 2026, integración 87.** R12228 es una cuenta a un lazo. A dos lazos, color menos débil pasa de 0,6 a 1,34 ± 0,06 a 2,7 · 10¹⁷ GeV (R14121).

> **Nota del 30 de diciembre de 2026, integración 76.** **CORRECCIÓN al §8** (R12689, `core-trunk`): el tronco sí tiene una prohibición propia, aparte de la lista de nivel 1: ninguna escalera de copias del gluon a nuestro alcance. Pone a prueba «cuerda débil», no el camino 26 → 10 → 4.

> **Nota del 30 de diciembre de 2026, integración 74.** Todo lo prohibido aquí pertenece a la rama de nivel 1, que es un dato de entrada y no algo medido (R12427). A nivel (2, 2, 10/3) caben 20 clases, entre ellas un octete, un triplete débil y una carga 2 dentro de un triplete: ya no tumbarían la ley, solo esa rama (R12420, R12421, R12431).

> **Nota del 30 de diciembre de 2026, integración 73.** La lista cerrada tiene ya consecuencia: la materia con mano viene en familias enteras, si no hay una fuerza oculta que ate (R12240). R12222 se ha rehecho a mano dentro de la línea y se sostiene (R12250); falta una revisión de fuera.

> **Nota del 30 de diciembre de 2026, integración 72.** Este informe se llama a sí mismo CORE-76. Todo depende de los niveles (1, 1, 5/3), que son impuestos. R12222 sin supersimetría está sin revisar.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-76. IDs R12220 a R12231, solo propuestas. Rama `opus-5.5-high/core-predict`. Un autor, sin revisar, a nivel árbol salvo donde se diga. Programa: [core_predict.py](../scripts/core_predict.py), menos de un minuto. Salida: [core_predict.txt](../data/core_predict.txt).

**Palabras.** *Nivel*: cuántas copias de la fuerza básica forman la nuestra; aquí, una. *k_Y*: lo mismo para la hipercarga Y; 5/3 es el valor de SU(5). *Doblete, triplete*: partícula que la fuerza débil o el color ve con dos o tres caras. *Carga libre*: la carga eléctrica que queda después de atar el color con quarks. *Mano*: sentido de giro respecto al movimiento. *M_s*: masa básica de la cuerda, 1,22 · 10¹⁸ g GeV, con g la intensidad común de las fuerzas; unos 8,6 · 10¹⁷ GeV con g² = 0,5.

**Hipótesis comunes a todo.** Supercuerda a la derecha, los tres planos girados, espacio de cuatro dimensiones, acoplo débil. Color, fuerza débil e hipercarga con niveles (1, 1, 5/3). Vale para los dos caminos. **No** incluye M51 (nivel 2), M30 (k_Y = 3), M46 y M47 (3/2) ni M54 (7/3).

## 1. En una página

Ordenadas por lo directa que sería la contradicción.

| # | Consecuencia | ¿Qué la refuta? | ¿Hay experimento? |
|---|---|---|---|
| 1 | Lista cerrada de cargas ligeras: las conocidas y la de X | Un octete escalar, un triplete débil escalar, un sextete, un quark de carga 5/3 o una partícula de carga 2, si son elementales | **Sí, el LHC**, ahora |
| 2 | Si hay una carga fraccionaria sin atar, no hay monopolo magnético de una sola unidad de Dirac | Un monopolo de una unidad | Sí se buscan; la ley no dice que haya que ver ninguno |
| 3 | Existen partículas de carga libre fraccionaria | Directamente, nada: pueden ser pesadas y no haberse fabricado | Verlas apoyaría la idea; no verlas no la refuta |
| 4 | Las tres fuerzas y la gravedad se igualan en la escala de la cuerda | Nada directo: la materia pesada de más ajusta la cuenta | Solo indirecto |
| 5 | Un dilatón que tira unas mil veces más que la gravedad | Nada, si pesa mucho. Si fuera ligero, ya estaría excluido | Ya da un mínimo: 5 meV |

**Lo que no se puede prometer.** Que el LHC no vea nada raro no confirma la ley. El Modelo Estándar dice lo mismo. La consecuencia 1 es una prohibición: sirve para perder, no para ganar.

| Enunciado | Tipo | Límite |
|---|---|---|
| Las hipótesis de arriba, sobre todo nivel 1 y k_Y = 5/3 | IMPUESTO | el nivel 2 escapa de 1, 2 y 3 |
| Tres fuerzas medidas, materia con mano, ninguna carga fraccionaria vista | OBSERVADO | – |
| Lista cerrada de cargas ligeras | **DEDUCIDO** | *a mano y exacto*; masas del orden de M_s si se la salta |
| Ningún octete ni triplete débil escalar | **DEDUCIDO** de los tres planos girados | *a mano*; los atados de una fuerza oculta escapan |
| Hay cargas fraccionarias | DEDUCIDO | *literatura* (Schellekens) y ya en el registro |
| La ley predice un número medible | **no encontrado** | – |

**Lo primero que falla.** Nada de esto prueba el paso de 26 a 10 y a 4. Lo único que usa el paso 3 de verdad es la prohibición de octetes y tripletes: *uno ligero querría decir que hay una dirección interna quieta*, y entonces la materia no tendría mano.

## 2. La lista cerrada (R12220 a R12223)

**La cuenta, por pasos.**

1. Una partícula sin masa tiene por la izquierda energía −1 + peso + vibraciones = 0. Por tanto **su peso no pasa de 1**.
2. El peso es la suma de lo que cuesta cada carga. A nivel 1:

        peso = (1/3 si tiene color) + (1/4 si siente la fuerza débil) + Y² ÷ (5/3) + (cargas ocultas)

3. A nivel 1 no hay más opciones: el color solo admite 1 o 3 caras, y la débil 1 o 2.
4. Pido carga libre entera y miro qué Y caben.

| Color | Débil | Y | Cargas | Peso | ¿Quién es? |
|---|---|---|---|---|---|
| 1 | 1 | 0 | 0 | 0 | neutro |
| 1 | 1 | 1 | 1 | 3/5 | e |
| 1 | 2 | 1/2 | 1 y 0 | 1/4 + 3/20 = 2/5 | L, Higgs |
| 3 | 1 | −1/3 | −1/3 | 1/3 + 1/15 = 2/5 | d |
| 3 | 1 | 2/3 | 2/3 | 1/3 + 4/15 = 3/5 | u |
| 3 | 2 | 1/6 | 2/3 y −1/3 | 1/3 + 1/4 + 1/60 = 3/5 | Q |
| 3 | 2 | −5/6 | −1/3 y −4/3 | 1/3 + 1/4 + 5/12 = 1 | las cargas del bosón X de SU(5) |

**No hay ninguna más**, salvo la antipartícula de cada una. La naturaleza usa seis de las siete. La última cabe justo.

**Lo que no cabe.** Masa² = 4 × (peso − 1) × M_s², como poco.

| Partícula | Peso | Masa mínima | Cabría con k_Y de al menos |
|---|---|---:|---:|
| Doblete con cargas 1 y 2 | 8/5 | 1,55 M_s | 3 |
| Quark de carga −4/3 sin fuerza débil | 7/5 | 1,26 M_s | 8/3 |
| Quark doblete con cargas 5/3 y 2/3 | 7/5 | 1,26 M_s | 49/15 |
| Carga 2 sin fuerza débil | 12/5 | 2,37 M_s | 4 |
| Quark de carga 5/3 sin fuerza débil | 2 | 2,00 M_s | 25/6 |
| Sextete de color, triplete débil con hipercarga | no existe a nivel 1 | del orden de M_s | nunca a nivel 1 |

**Octetes y tripletes sin hipercarga: aquí entra el paso 3.**

1. Ocho colores a nivel 1 solo se hacen con la propia corriente del gluon, que ya pesa 1. No queda sitio para nada más a la izquierda.
2. Si la partícula es un escalar, su lado derecho es una vibración de peso 1/2 sin nada enfrente. Una vibración así es la compañera de una *dirección interna quieta*.
3. Con una dirección interna quieta, cada partícula tiene una gemela de la otra mano (R11820). No habría materia con mano.
4. **Con los tres planos girados no hay octete escalar ni triplete débil escalar.** Lo mismo con un fermión, salvo que haya supersimetría: entonces hay exactamente un gluino y un wino, los compañeros de las fuerzas.

*A mano; se conocía para la supersimetría y el nivel 1 en general. El paso a «sin supersimetría» es mío y no está revisado.*

**Contra cuerdas guardadas** (*numérico*). En las once revisadas, M30, M33, M36, M37, M38, M43, M44, M46, M47, M54 y M56, ninguna de sus partículas sin masa se sale de 1 o 3 colores ni de 1 o 2 caras débiles. Sus partículas de carga entera son siempre las seis conocidas. Ninguna tiene la séptima. Era obligado: es un control del programa y de los datos, no un descubrimiento.

**Qué se ha buscado ya.**

- Quark de carga 5/3: ninguno por debajo de unos 1,46 TeV si decae en W y top ([arXiv:2212.05263](https://arxiv.org/abs/2212.05263); antes, [arXiv:1810.03188](https://arxiv.org/abs/1810.03188)).
- Partículas de carga 2 que decaen en dos leptones iguales: ninguna señal en ATLAS ([arXiv:2211.07505](https://arxiv.org/abs/2211.07505)).

**Cuatro salidas, para no exagerar.**

- *Nivel 2.* Si nuestro color es la parte común de dos copias, caben octetes y tripletes. M51 los tiene.
- *Partículas atadas.* Una fuerza oculta puede atar dos piezas y dar cualquier carga. La frase habla de partículas elementales.
- *Valores grandes.* Un campo encendido del tamaño de M_s podría aligerar un estado pesado.
- *Otras cuerdas.* La regla es de la heterótica de nivel 1. [Halverson y Langacker](https://arxiv.org/abs/1801.03503) la enuncian en general como ausencia de representaciones grandes, y recuerdan que un triplete débil sin hipercarga sale en otras construcciones.

## 3. Cargas fraccionarias (R12224 a R12226)

**Por qué tienen que existir.**

1. Un solo vector v mide la carga libre de cualquier estado. Su cuadrado es k_Y/2 + 1/2 + 2/3 = 5/6 + 1/2 + 2/3 = **2**.
2. Si toda carga libre fuera entera, v sería una carga permitida de la cuerda. Es la regla que hace consistente la suma de todos los lazos.
3. Una carga con cuadrado 2 es un portador de fuerza sin masa. Es el X, el que convertiría el color y la débil en un solo SU(5).
4. No vemos SU(5) entero. **Luego hay cargas fraccionarias**, a alguna masa.

Es el resultado de [Schellekens](https://inspirehep.net/literature/283756) (1990; de él he abierto el resumen, y la demostración contada en [Dienes](https://arxiv.org/abs/hep-th/9602045), sección 5.4). En el registro ya estaba en R2100 a R2102. Aquí no hay nada nuevo.

**¿Cuáles? La regla general no lo dice.** Los múltiplos n × v tienen peso entero para todo n: 1, 2, 4, 7, 11, 15. Así que 1/2, 1/3 y 1/6 son todas posibles, y la consistencia tampoco prohíbe otras.

| Cuerdas | Cargas libres entre las partículas sin masa |
|---|---|
| Las siete con k_Y = 5/3: M33, M36, M37, M38, M43, M44, M56 | siempre múltiplos de 1/2 |
| M46 y M47, k_Y = 3/2 | 1/3 y **1/4** |
| M54, k_Y = 7/3 | 1/2, 1/3 y 1/6 |
| M30, k_Y = 3 | ninguna sin masa; tienen que estar entre las pesadas, porque v² = 8/3 |

Una corrección a la idea del encargo: **«1/2, 1/3 o 1/6» no es una regla.** El 1/4 aparece aunque la operación sea de orden 2 × 3, porque la hipercarga no tiene por qué seguir a la operación. Que el 5/3 dé siempre 1/2 es lo observado en siete cuerdas; no lo he demostrado.

**¿Es estable la más ligera?** Sí, si el electromagnetismo queda entero. Las cargas fraccionarias no se suman a partir de las enteras. Sus hijas tendrían que incluir otra fraccionaria más ligera, y no la hay. Excepción: una fuerza oculta que las ate en paquetes de carga entera. En M56, 28 componentes no tienen esa atadura (R11888).

**¿Tiene la masa un tope?** Sí en cada cuerda, pero no he hallado un número general.

- En todas las listas guardadas con 5/3 hay fraccionarias sin masa a nivel árbol: 507 de 507 lecturas de `core-direct` y 223 de 223 contenidos guardados de hijas de M43. El mínimo es 32 componentes. Pesan lo que les den los campos encendidos.
- M30 enseña que puede no haber ninguna sin masa. El argumento general solo dice «alguna». Si SU(5) se rompe con una línea en un toro grande de radio R, las fraccionarias son cuerdas enrolladas y pesan más cuanto mayor es R (*argumento físico*).

**Qué se vería.** Un trazo con menos ionización de la normal en un detector, o materia con una fracción de carga que no se va.

- LHC: excluidas de 1/3 a 0,9 hasta masas de 640 GeV en el modelo de producción supuesto ([arXiv:2402.09932](https://arxiv.org/abs/2402.09932)).
- Materia corriente: menos de 1,17 · 10⁻²² por nucleón en aceite de silicona ([hep-ex/0204003](https://arxiv.org/abs/hep-ex/0204003)).
- Una reliquia estable y corriente está excluida casi a cualquier masa. La salida es que el universo nunca estuviera tan caliente como para fabricarlas ([arXiv:1801.03503](https://arxiv.org/abs/1801.03503), [arXiv:1107.3131](https://arxiv.org/abs/1107.3131)).

**Cuánto calor admite** (*estimación propia*: parejas creadas por las fuerzas a α = 1/25, y el límite del aceite tomado como abundancia media del universo, que es lo más discutible).

| Masa de la fraccionaria | Temperatura máxima |
|---:|---:|
| 10⁸ GeV | 2 · 10⁶ GeV |
| 10¹² GeV | 2 · 10¹⁰ GeV |
| 10¹⁶ GeV | 3 · 10¹⁴ GeV |

La regla para recordar: **la temperatura máxima es la masa dividida por unas 40.** Si algún día se mide que el universo estuvo a una temperatura T, toda cuerda de esta clase debe tener sus fraccionarias sueltas por encima de 40 T.

## 4. El monopolo de una unidad (R12227)

**El mismo vector v, leído de otra manera.**

1. Un monopolo magnético y una carga q solo conviven si q × (unidades del monopolo) es entero. Es la regla de Dirac.
2. Si existe una partícula de carga 1/2, el monopolo lleva al menos 2 unidades. Con 1/3, al menos 3.
3. El monopolo de una unidad tiene como carga magnética el propio v. Puede existir cuando v está permitido, es decir, cuando hay SU(5).

**Consecuencia:** en estas cuerdas, con alguna carga fraccionaria sin atar, *no existe el monopolo de una unidad de Dirac*. Es lo que dicen [Wen y Witten](https://inspirehep.net/literature/214221) (1985; abierto el resumen): el mínimo magnético es un múltiplo de la unidad, y la carga eléctrica mínima se divide por el mismo número.

**Por qué importa.** Sirve aunque la partícula fraccionaria sea pesadísima y no se haya fabricado ninguna. Un solo monopolo de una unidad tumbaría M56, porque sus 28 componentes de carga 1/2 no llevan ninguna carga oculta que confine (con los demás U(1) rotos por los valores). Hay búsquedas en marcha: ATLAS separa monopolos de una y de dos unidades hasta 4 TeV ([arXiv:2308.04835](https://arxiv.org/abs/2308.04835)); MACRO ([hep-ex/0207020](https://arxiv.org/abs/hep-ex/0207020)) e IceCube ([arXiv:2109.13719](https://arxiv.org/abs/2109.13719)) miran el cielo.

**Límites.** Si todas las fraccionarias están atadas por una fuerza oculta, o si queda un fotón oculto sin masa bajo el que estén cargadas, el monopolo puede llevar también flujo oculto y una unidad vuelve a ser posible. Y la ley no dice cuántos monopolos quedan: lo normal es ninguno a la vista.

## 5. La gravedad y las tres fuerzas (R12228, R12229)

**La relación.** La intensidad de cada fuerza y la de la gravedad salen de la misma cuerda. En la escala de la cuerda,

        α_color = α_débil = (5/3) × α_Y = 8 × G × M_s²

Con la corrección de un lazo, la escala donde las tres deben encontrarse es 5,27 · 10¹⁷ × g GeV (Kaplunovsky, [hep-th/9205070](https://arxiv.org/abs/hep-th/9205070); el número lo he leído en Dienes). No queda sitio para elegirla.

**Lo que dicen las fuerzas medidas** (*numérico, un lazo*).

| Materia por debajo de la cuerda | Escala de la cuerda | 1/α hipercarga, débil, color | Diferencia mayor |
|---|---:|---|---:|
| solo la conocida | 2,7 · 10¹⁷ GeV | 35,8 · 47,6 · 48,1 | **12,4** |
| y supercompañeras a 1 TeV | 3,7 · 10¹⁷ | 22,2 · 25,5 · 27,1 | **4,9** |
| y supercompañeras a 10⁷ GeV | 3,3 · 10¹⁷ | 26,0 · 31,6 · 32,9 | 7,0 |
| y supercompañeras a 10¹⁰ GeV | 3,1 · 10¹⁷ | 28,8 · 36,2 · 37,3 | 8,5 |

- **Curiosidad, no prueba:** con solo la materia conocida, la débil y el color se encuentran a 1,0 · 10¹⁷ GeV, a un factor 2,7 de la cuerda. La que no llega es la hipercarga, que pediría k_Y ≈ 1,25.
- **La tensión es de la clase, no de M56.** Aparece en cualquier cuerda con niveles (1, 1, 5/3) si por debajo solo hay lo conocido, con o sin supercompañeras. Vale para los dos caminos. Es un problema viejo y conocido.
- **Lo que pide:** materia de más con masa intermedia que no forme piezas enteras de SU(5), o correcciones grandes a la escala de la cuerda. Con supercompañeras a 1 TeV faltan 3,3 unidades entre hipercarga y débil: hacen falta sobre todo dobletes.
- **M56.** Que ninguno de sus 12 juegos guardados cumpla es de esos juegos. El juego de 27 valores sí cumple, hasta 10⁹ GeV (R11805), pero con 14 tamaños libres. Que quepa no es una predicción.

**¿La puede contradecir un experimento?** No directamente. Habría que conocer toda la materia hasta 10¹⁷ GeV.

## 6. El dilatón (R12230, R12231)

El paso 3 deja 2 × 2 = 4 estados neutros: el gravitón con sus dos giros, el axión y el dilatón. Del axión se ocupó `core-axion`. El valor del dilatón es la intensidad de todas las fuerzas.

**Cuánto tira, por pasos.**

1. Si el dilatón cambia, cambia α, y con ella la escala donde el color se hace fuerte. De ahí sale casi toda la masa del protón.
2. Un cambio de α del 1 % mueve la masa del protón entre un 17 % y un 43 %, según cómo se muevan las demás masas.
3. La fuerza entre dos protones resulta entre **1200 y 7400 veces la gravedad** (*estimación propia*).

**Lo que mide el laboratorio.** Una fuerza extra tan intensa como la gravedad tiene que acabarse antes de 38,6 micrómetros ([arXiv:2002.11761](https://arxiv.org/abs/2002.11761)). Alcance corto quiere decir masa grande. **El dilatón pesa más de 5,1 meV.** Como tira mil veces más, el límite verdadero es algo mayor; no he leído la curva.

**Lo que pide el universo.** Si al principio el dilatón estaba lejos de su mínimo, llena el universo y al decaer estropea los núcleos ligeros. Tiene que decaer cuando aún hay más de 4,1 MeV ([arXiv:1511.00672](https://arxiv.org/abs/1511.00672)). Con su decaimiento en las 12 fuerzas sale **más de unos 70 TeV** (*estimación propia*; es el problema conocido de [hep-ph/9308325](https://arxiv.org/abs/hep-ph/9308325)). Es un límite condicionado a esa historia.

**Un dilatón sin masa** solo se salvaría si los lazos lo desacoplan, como proponen [Damour y Polyakov](https://arxiv.org/abs/hep-th/9401069). A nivel árbol MICROSCOPE lo descarta por muchos órdenes: los cuerpos caen igual hasta una parte en 10¹⁵ ([arXiv:2209.15487](https://arxiv.org/abs/2209.15487)).

**En M56.** Un gravitino de 10⁷ a 10⁹ GeV deja sitio de sobra. Pero `core-hidden56` no encontró qué sujeta el dilatón. **El problema de la ley es que no lo fija, no que choque con un dato.**

## 7. Qué es conocido y qué es nuestro

| Pieza | Origen |
|---|---|
| A nivel 1 solo hay representaciones pequeñas | conocido |
| La lista de siete con 5/3, las masas mínimas y los k_Y de cada excluida | cuenta directa con la fórmula conocida; no reclamo novedad |
| Octete o triplete ligero = dirección interna quieta, también sin supersimetría | conocido con supersimetría; la extensión es nuestra y está sin revisar |
| Hay cargas fraccionarias a 5/3 sin SU(5) | Schellekens, 1990 |
| El monopolo de una unidad no existe | Wen y Witten, 1985 |
| Escala de encuentro y su tensión | Kaplunovsky, 1988, y muchos después |
| Dilatón ligero excluido, mínimo cosmológico | conocido; los números son estimación nuestra |
| Que once cuerdas guardadas cumplan | nuestro; control |

## 8. Qué añade a la ley 26 → 10 → 4

1. **Una traducción del paso 3 a un hecho del LHC.** Dirección interna quieta quiere decir octetes o tripletes escalares ligeros. No verlos es coherente con que los seis giren. Ver uno elemental, a nivel 1, diría que uno no gira.
2. **Las partículas conocidas llenan la lista.** Con peso no mayor que 1 y cargas enteras caben siete tipos y la naturaleza usa seis. Eso sale de las fuerzas, es decir, del 5/3, y no del 2 × 3.
3. **No separa los dos caminos.** Ninguna de las cinco lo hace.

## 9. Correcciones y límites

- *Encargo:* las cargas posibles no se reducen a 1/2, 1/3 y 1/6; M46 y M47 tienen 1/4.
- *Encargo:* M51 no sirve de prueba de la carga fraccionaria. Es de nivel 2 y todas sus cargas son enteras.
- *Encargo y parte 74:* «ninguno de los 12 juegos cumple las fuerzas» es de los juegos, no de M56 ni de la ley.
- Ninguna corrección a resultados registrados.
- Las cargas de la tabla de la sección 3 son las de las partículas sin masa. Solo en M56 está calculada toda la red (R11887).
- Las fuerzas van a un lazo y sin correcciones de umbral. Esas correcciones pueden mover 1/α en algunas unidades.
- De casi todos los artículos he abierto solo el resumen. De Dienes y de Halverson y Langacker he leído las secciones citadas.
- **Ejecutado:** `core_predict.py` con `light`, `vector`, `strings`, `gravity`, `dilaton` y `relic`; `ruff` en ese archivo. Ni pytest ni Lean.

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12220 | At levels (1, 1, 5/3) every massless state of whole free charge has the charges of a neutral singlet, e, L or Higgs, d, u, Q or the (3,2) of Y = -5/6, or their conjugates | symbolic, exact enumeration |
| R12221 | Least tree-level masses of the excluded charges at k_Y = 5/3 near the symmetric point: 1.55 M_s for the doublet of charges 1 and 2, 1.26 M_s for the quark doublet of charges 5/3 and 2/3 and for the quark singlet of charge -4/3, 2.37 M_s for the singlet of charge 2; they fit from k_Y = 3, 49/15, 8/3 and 4 | symbolic |
| R12222 | At level one a massless scalar octet or weak triplet needs a free right-moving fermion, hence a still inner direction and matter without handedness; octet or triplet fermions need spacetime supersymmetry (then one gluino, one wino) | symbolic, by hand, not reviewed; known with supersymmetry |
| R12223 | Eleven stored strings (M30, M33, M36-M38, M43, M44, M46, M47, M54, M56) have only colour 1, 3 and weak 1, 2, and their whole-charged massless fields are the six known kinds | numerical, control |
| R12224 | The multiples n v of the free-charge vector at k_Y = 5/3 have weights 1, 2, 4, 7, 11, 15: consistency alone does not choose the charge quantum | symbolic |
| R12225 | Free charges among massless fields: 1/2 only in the seven stored strings with k_Y = 5/3; 1/3 and 1/4 at k_Y = 3/2 (M46, M47); 1/2, 1/3, 1/6 in M54; none in M30 (k_Y = 3), where v^2 = 8/3 puts them at massive levels | numerical |
| R12226 | An unbound stable fractional charge of mass M asks for a hottest temperature below about M/40, if the bulk-matter limit is read as a cosmic abundance | heuristic |
| R12227 | With an unbound free charge 1/N the least magnetic monopole has N Dirac units; one monopole of one unit would exclude M56 | literature (Wen-Witten) + R11888 |
| R12228 | One loop, levels (1, 1, 5/3): at the string scale the three inverse couplings differ by 12.4 with known particles only and by 4.9, 7.0, 8.5 with superpartners at 1e3, 1e7, 1e10 GeV | numerical |
| R12229 | That tension belongs to every string with these levels and only known matter below the string scale, not to M56, whose 27-value set meets with 14 free sizes | verdict |
| R12230 | The tree-level dilaton of step three pulls protons 1200 to 7400 times harder than gravity; torsion balances ask for more than 5.1 meV | heuristic + literature |
| R12231 | A dilaton that once filled the universe and decays into the twelve force carriers must weigh more than about 70 TeV | heuristic |

R12232 a R12239 quedan libres.

**Mapa.** Consecuencias comunes del paso 3: **abierto**, una prohibición comprobable en el LHC y ninguna predicción positiva. M56 y las demás: sin cambio.

## 11. Siguiente paso

Que otra persona de la línea, o Astra, revise a mano R12222: es la única pieza que une el paso 3 con algo que un acelerador puede ver. Después, una pregunta corta: ¿sale siempre 1/2 con k_Y = 5/3 y el giro 2 × 3, o la búsqueda lo ha escogido?
