**Decisión en 4D que cambia: el axión que siempre trae el paso 3 no sirve para explicar por qué la fuerza fuerte respeta la simetría CP. En M56, con m_S de 10⁷ GeV o más, la fuerza oculta lo fija antes y en otro sitio. Ese problema necesita un mecanismo propio, y no hay que contar con este axión como materia oscura.**

# core-axion: el cuarto estado del paso 3

> **Nota del 30 de diciembre de 2026, integración 80.** **PRECISIÓN** (R13190, `core-tests`): f y E/N no necesitan niveles iguales; dependen solo de las intensidades medidas a la escala de la cuerda. Los números de aquí son para niveles (1, 1, 5/3).

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-74. IDs R12160 a R12171, solo propuestas. Rama `opus-5.5-high/core-axion`. Un autor, un programa, sin revisar. Programa: [core_axion.py](../scripts/core_axion.py). Salida: [core_axion.txt](../data/core_axion.txt).

**Palabras.** *CP*: cambiar cada partícula por su antipartícula vista en un espejo. *θ*: ángulo que mide cuánto rompe CP la fuerza fuerte. *Axión*: campo sin carga cuyo valor es un ángulo. *f*: energía que convierte ese campo en ángulo; cuanto mayor es f, más débil es todo. *Valor*: campo neutro encendido en el vacío. *W*: función que reúne masas y acoplos cuando hay supercompañeros. *Condensado*: la energía que aparece cuando una fuerza oculta se hace fuerte. *Gravitino*: compañero del gravitón; su masa mide la rotura de la supersimetría. *m_S*: masa de los compañeros escalares. *C*: número propio de la fuerza oculta, 6 en SO(8) y N en SU(N).

## 1. En una página

**Qué es.**

1. El paso 3 deja quietas dos direcciones a cada lado. Una partícula neutra sin masa junta una vibración de cada lado: 2 × 2 = 4 estados.
2. Dos son el gravitón, con sus dos giros. El tercero es el dilatón, cuyo valor es la intensidad de las fuerzas. El cuarto es el axión.
3. El dilatón multiplica a la energía E² − B² de cada fuerza. El axión multiplica a E · B de la misma fuerza. Van en pareja, así que los dos sienten todas las fuerzas con el mismo peso, incluidas las ocultas.

**Qué se le pide.** La fuerza fuerte admite un término θ E · B. Daría al neutrón un dipolo eléctrico. No se ha visto: menos de 1,8 · 10⁻²⁶ e·cm ([arXiv:2001.11966](https://arxiv.org/abs/2001.11966)), que se traduce en θ menor que unos 10⁻¹⁰. Si θ es el valor de un campo, la fuerza fuerte tiene su mínimo de energía en θ = 0 y el campo rueda hasta ahí. Eso haría el axión.

**Por qué aquí no lo hace, por pasos.**

1. La energía con que la fuerza fuerte tira del axión es pequeña: (0,0755 GeV)⁴ = 3 · 10⁻⁵ GeV⁴.
2. Para que θ quede por debajo de 10⁻¹⁰, cualquier otro empujón tiene que ser 10¹⁰ veces menor: 3 · 10⁻¹⁵ GeV⁴.
3. En M56 siempre hay otra fuerza oculta que se hace fuerte ([core-hidden56](core-hidden56.md)). También tira del axión, y con mucha más energía.
4. Solo una simetría podría callarla: una que gire W. El lado derecho de estas cuerdas solo deja girar W **en tercios de vuelta**. Prohíbe los productos con W y con W², pero no con W³.
5. El empujón que queda con W³ es m⁵ / M_P, con m la masa del gravitino y M_P = 2,4 · 10¹⁸ GeV. Con m = 10⁸ GeV da 4 · 10²¹ GeV⁴. **Sobra un factor 10³⁶.**
6. Para que bastara, el gravitino tendría que pesar menos de unos 6 GeV.

**¿Y las otras fases?** Cada campo encendido trae otra fase, y alguna podría hacer de axión. En M56 las he contado en 14 juegos de valores. Al descontar las fuerzas rotas quedan de 2 a 15 por juego. Ninguna es ligera: el empujón más débil sobre la peor protegida supera lo permitido en un factor 10⁴⁹, con coeficientes de orden uno.

**Veredicto: silencio, no predicción.** Lo único que vale para todas las cuerdas de la ley es que el axión existe y siente igual todas las fuerzas del mismo nivel. No predice una masa ni promete θ = 0. Tampoco choca con ningún dato por existir. Lo que queda abierto es el mismo problema que tiene el Modelo Estándar: por qué θ es tan pequeño.

## 2. Qué se impone, se observa y se deduce

| Enunciado | Tipo | Confianza | Límite |
|---|---|---|---|
| Superstring a la derecha, giro (1,1,2)/6 sobre E6, supersimetría | IMPUESTO | – | versión B |
| M56, sus juegos de valores guardados | IMPUESTO | – | F = 0 solo hasta cuatro campos |
| Coeficientes de orden uno en los productos permitidos | IMPUESTO | – | no calculados |
| θ menor que 10⁻¹⁰ | OBSERVADO | *literatura* | – |
| 2 × 2 = 4: gravitón, dilatón, axión | DEDUCIDO | ya registrado (R10869) | – |
| Mismo acoplo por nivel | DEDUCIDO | *literatura*, comprobado en M56 (R11980) | – |
| W solo gira en tercios | DEDUCIDO | *exacto*; coincide con R10943 | sin operaciones que actúen también a la izquierda |
| Ninguna fase ligera en 14 juegos | DEDUCIDO | *numérico*, estimación de tamaños | coeficientes de orden uno |
| E/N = 8/3 sin fuerza oculta; 16/3 con SO(8) | DEDUCIDO | *simbólico* | solo si el axión quedara ligero |
| **Primer fallo: la fuerza oculta gana a la fuerte** | – | – | 10³⁶ a m = 10⁸ GeV |

## 3. Cuántas fases quedan en M56 (*numérico*)

**La cuenta, con el juego de 27 valores.** 27 fases, más 1 del axión universal, menos 13 que se comen las fuerzas rotas: 15.

**Quién las fija.** No existe ninguna simetría continua exacta aparte de las fuerzas. Por eso, para cada fase hay algún producto neutro de valores y valores conjugados que depende de ella. Tras romperse la supersimetría ese producto cuesta energía, m² M_P² × (producto). El programa encuentra, uno a uno, los productos más cortos independientes. Es una búsqueda exacta por enteros y se completó en todos los casos.

| Juego | Valores | Fases que quedan, con la universal | Campos de los productos que las fijan | Simetría de W | Empujón más débil sobre lo permitido |
|---|---:|---:|---|---|---:|
| 0 | 15 | 3 | 8, 18 | ninguna | 10⁵⁰ |
| 1 | 16 | 4 | 4, 5, 6 | ninguna | 10⁵⁸ |
| 2 | 15 | 3 | 4, 21 | ninguna | 10⁵⁰ |
| 3 | 15 | 3 | 6, 9 | ninguna | 10⁵⁹ |
| 4 | 16 | 4 | 4, 5, 6 | ninguna | 10⁶¹ |
| 5 | 15 | 3 | 4, 13 | tercios | 10⁶¹; la universal, sección 4 |
| 6 | 21 | 9 | de 4 a 6 | ninguna | 10⁶¹ |
| 7 | 16 | 4 | 4, 8, 33 | ninguna | 10⁴⁹ |
| 8 | 16 | 4 | 4, 4, 33 | ninguna | 10⁴⁹ |
| 9 | 14 | 2 | 21 | ninguna | 10⁴⁹ |
| 10 | 15 | 3 | 6, 13 | tercios | 10⁶¹; la universal, sección 4 |
| 11 | 15 | 3 | 11, 21 | ninguna | 10⁵² |
| 27 valores | 27 | 15 | de 4 a 7 | ninguna | 10⁶⁴ |
| 21 valores | 21 | 9 | de 4 a 6 | ninguna | 10⁶² |

Los productos listados fijan todas las fases menos una, la universal. Los números son para m = 10⁸ GeV. Con 10⁷ bajan en 100.

**¿Cuánta protección haría falta?** Un término de W con n valores de tamaño v pesa vⁿ:

| Tamaño de cada valor, en unidades de la cuerda | n mínimo para que no moleste |
|---:|---:|
| 0,05 | 57 |
| 0,1 | 74 a 76 |
| 0,27 (X = 1 en M56) | 129 a 133 |

El producto más largo que hace falta en los juegos tiene 33 campos. La idea de que la gravedad estropea estas simetrías es conocida ([hep-ph/9202003](https://arxiv.org/abs/hep-ph/9202003), leído el resumen). Aquí es peor de lo habitual porque f está pegada a la escala de la cuerda.

## 4. El axión universal frente a la fuerza oculta

**Caso corriente, 12 de los 14 juegos.** Ninguna simetría de W sobrevive. Un producto de 2 a 11 valores con la carga de W compite con el condensado y fija el ángulo. El axión pesa de unos GeV para arriba con m = 10⁸ GeV (*estimación*), no una fracción de neV. Desaparece de los experimentos y θ queda donde caiga.

**Caso mejor, juegos 5 y 10.** Queda la simetría de tercios.

1. W del condensado gira un ángulo ψ = φ / C, con φ el ángulo del axión.
2. Un solo condensado no tira de φ: la energía depende de |W|², que no cambia al girar. Es conocido que simetrías discretas pueden callar así la fuerza oculta ([hep-th/9608197](https://arxiv.org/abs/hep-th/9608197)).
3. La simetría deja pasar W⁴ junto a W. El cociente es W³ / M⁹.

| Gravitino | Empujón, unidad M_P | Sobre lo permitido | Vueltas de W que harían falta: 1/n con n de al menos |
|---|---:|---:|---:|
| 3 TeV | 0,1 GeV⁴ | 3 · 10¹³ | 4 |
| 10⁷ GeV | 4 · 10¹⁶ | 10³¹ | 6 |
| 10⁸ GeV | 4 · 10²¹ | 10³⁶ | 7 |
| 10⁹ GeV | 4 · 10²⁶ | 10⁴¹ | 8 |

Si la unidad natural es la escala de la cuerda, n sube a entre 5 y 10. **La cuerda da n = 3.**

**De dónde sale ese 3** (*exacto*). La regla de cada plano derecho permite sumar una raíz de ese plano por cada unidad de carga. Las raíces cierran a cero: 3 veces la carga de W es siempre neutra, y 1 o 2 veces no. Vale para toda cuerda con este lado derecho, M30, M43, M54, M58, M59 incluidas. Es lo que ya decía R10943 por otro camino.

**Segundo límite, aunque n fuera grande** (*heurístico*). Los instantones a la escala de la cuerda tiran del ángulo entero φ con peso e^(−2π/α). A 1/α = 17,5 la acción es 110. El empujón m² M_P² e^(−110) supera lo permitido en 3 · 10¹⁹ para 10⁸ GeV; si además lleva el producto de valores que piden las cargas de M56, en 10⁵. A 1/α = 25 ya no molesta: 0,1 y 4 · 10⁻¹⁶. Svrček y Witten piden una acción mayor que 200 sin ayuda de la supersimetría, y notan que el valor habitual, 157, no llega ([hep-th/0605206](https://arxiv.org/abs/hep-th/0605206), sección 2 y ecuación 3.12).

**Un problema de cosmología en el caso mejor.** Con la simetría de tercios el axión pesaría unos 4 keV a 10⁸ GeV, con f ≈ 1,6 · 10¹⁶ GeV. Si empieza en un ángulo cualquiera, sobra materia oscura en un factor 10¹¹. Pide un ángulo inicial menor que 3 · 10⁻⁶. *Estimación propia, con historia térmica corriente.*

## 5. Si algo lo protegiera: qué se buscaría

Nada de esto es una predicción de M56. Es lo que se vería si otra cuerda diera la protección que falta.

**f.** F = α M_P / (2π √2), fórmula de Svrček y Witten. Con α = 1/17,5 sale 1,6 · 10¹⁶ GeV.

**E/N**, el cociente entre su acoplo al fotón y al gluon:

1. Directo, a niveles iguales: (k_2 + k_Y) / k_3 = 1 + 5/3 = **8/3**. Vale para toda cuerda con esos niveles, sin mirar el vacío. Es el número de siempre de la unificación.
2. Si una fuerza oculta condensa, W gira con el axión, y con W gira la masa de los gluinos. Al quitar esa fase el acoplo al gluon baja de 1 a 1 − 3/C. El 3 es el del color.
3. Al fotón le tocan el wino y el higgsino cargados. Giran al revés y se cancelan. Queda 8/3.
4. **E/N = (8/3) · C / (C − 3).**

| Fuerza oculta | C | Acoplo al gluon | E/N |
|---|---:|---:|---:|
| ninguna | – | 1 | 8/3 |
| SO(8) | 6 | 1/2 | 16/3 |
| SO(7) | 5 | 2/5 | 20/3 |
| SO(6) | 4 | 1/4 | 32/3 |
| SO(5) o SU(3) | 3 | **0** | no siente la fuerza fuerte |

Supone que μ, la masa del higgsino, gira con W, y que los valores no giran. *Simbólico;* comprobado con 200 repartos de cargas al azar entre familias. La última fila es un aviso: con una fuerza oculta de C = 3 el axión universal no puede arreglar θ ni en el mejor caso. Es una corrección de alcance a R9653: aquel 8/3 suponía, y lo decía, que el axión no gira W.

**Masa y acoplo.** m = 5,69 µeV × 10¹² GeV / f_a ([arXiv:1812.01008](https://arxiv.org/abs/1812.01008)), y acoplo al fotón (α / 2π f_a)(E/N − 1,92) ([arXiv:1511.02867](https://arxiv.org/abs/1511.02867)).

| Caso, 1/α = 17,5 | f_a (GeV) | Masa | Frecuencia | Acoplo al fotón (GeV⁻¹) |
|---|---:|---:|---:|---:|
| Sin fuerza oculta | 1,6 · 10¹⁶ | 0,36 neV | 88 kHz | 5 · 10⁻²⁰ |
| Con SO(8) | 3,1 · 10¹⁶ | 0,18 neV | 44 kHz | 1,3 · 10⁻¹⁹ |

**Quién mira ahí.**

- DMRadio-GUT, en diseño, quiere cubrir de 0,4 a 120 neV ([arXiv:2203.11246](https://arxiv.org/abs/2203.11246)). Los dos casos quedan justo por debajo; con 1/α = 25 y sin fuerza oculta, 0,52 neV, entraría.
- CASPEr busca con espines nucleares axiones muy ligeros ([arXiv:1711.08999](https://arxiv.org/abs/1711.08999)).
- Los giros de agujeros negros estelares desfavorecen de 6 · 10⁻¹³ a 2 · 10⁻¹¹ eV ([arXiv:1411.2263](https://arxiv.org/abs/1411.2263)). Aquí la masa es unas diez veces mayor: no toca.

**Cosmología.** Con f tan grande hay que empezar en un ángulo de unos 2 a 3 · 10⁻³ para no pasarse de materia oscura (*estimación propia, factor 2*). Si lo fuera toda, Planck limita la expansión durante la inflación a menos de 1,1 a 1,5 · 10⁹ GeV ([arXiv:1807.06211](https://arxiv.org/abs/1807.06211), ecuación 89).

## 6. Qué es común y qué depende del vacío

| Común a las cuerdas de la versión B con k_Y = 5/3, k_3 = k_2 = 1 | Depende del vacío |
|---|---|
| El axión existe | Si es ligero |
| Siente igual todas las fuerzas, también las ocultas | Qué fuerza oculta condensa, y su C |
| E/N = 8/3 en el acoplo directo | E/N efectivo: 8/3, 16/3… |
| W gira como mucho en tercios por el lado derecho | Si esos tercios sobreviven |
| f = α M_P / (2π √2) | α |
| **Con condensado oculto y gravitino por encima de unos 6 GeV, no arregla θ** (coeficientes de orden uno, sin simetría que actúe también a la izquierda) | – |

**Qué lo desmentiría.** Una cuerda de la clase con una simetría exacta que gire W en 1/6 o menos en el vacío, o una cuenta que dé coeficiente cero al término W⁴.

## 7. Límites

- No he calculado ningún coeficiente. Haría falta que se anularan muchos a la vez para cambiar el veredicto.
- El dilatón está sin fijar en M56. Todo supone que algo lo fija sin girar W; si ese algo gira W, el axión se fija antes.
- La búsqueda de fases es sobre 14 juegos, no sobre todos. La regla de los tercios sí vale para todos los vacíos.
- En los juegos 5 y 10 queda un octete sin masa, con C = 5 y una fase más, la del octete. No la he seguido. Esos juegos ya estaban apartados por las fuerzas.
- No he buscado en M56 una simetría que actúe a los dos lados, como la Z4R de M45. Junto con los tercios giraría W en 1/6. A 10⁷ GeV se quedaría en el borde, y todavía pesaría el segundo límite.
- Otra salida sin axión: que CP sea exacta y la rompan solo los valores, sin tocar θ. No la he mirado.
- El argumento del condensado que calla con una simetría y el del instantón son conocidos. No afirmo novedad en nada.

**Comprobaciones ejecutadas:** `core_axion.py` con `order`, `phases`, `light`, `numbers`, y `ruff` sobre el archivo. Controles internos: rango de las fuerzas rotas igual a 13, como en core-m56; valores libres guardados iguales a las fases menos una en los 14 juegos; los juegos con simetría de tercios son 5 y 10, como en R11990. Sin pytest ni Lean. No hay segundo programa.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12160 | For every string with the right turn (1,1,2)/6 on E6 three times the class of W is neutral under the right side alone, and one or two times is not: a phase symmetry turns W by thirds at most (agrees with R10943) | symbolic, exact integers |
| R12161 | In 14 stored sets of values of M56, 13 phases are eaten and 2 to 15 remain counting the universal axion; no exact continuous symmetry protects any of them | numerical, exact charges |
| R12162 | In those sets neutral products of 4 to 33 values fix every phase but the universal one, with a push at least 1e49 times above what theta < 1e-10 allows at a gravitino of 1e8 GeV | numerical, order-one coefficients |
| R12163 | In 12 of the 14 sets products of 2 to 11 values with the charge of W pin the universal axion far above the scale of the strong force (a few GeV of mass or more at a gravitino of 1e8 GeV) | numerical, order-one coefficients |
| R12164 | With the order-three symmetry of W left (sets 5 and 10) the hidden condensate still pushes the universal axion by about m^5 / M_P, 1e36 times too much at 1e8 GeV; harmless only below about 6 GeV | heuristic |
| R12165 | A term of W with n values of string size 0.05, 0.1, 0.27 is harmless for theta only from n about 57, 75, 130 | heuristic |
| R12166 | At 1/alpha = 17.5 effects of weight exp(-2 pi / alpha) alone spoil the universal axion at 1e8 GeV, with or without the product of values that the charges of M56 ask; at 25 they do not | heuristic |
| R12167 | The universal axion has E/N = (k_2 + k_Y) / k_3 = 8/3 at levels 1, 1, 5/3 for any vacuum, if W does not turn with it | literature |
| R12168 | If one hidden group of number C condenses and nothing else turns W, the axion couples to gluons with 1 - 3/C and E/N = (8/3) C / (C - 3): 16/3 for SO(8); no gluon coupling for C = 3 | symbolic |
| R12169 | With SO(8) and 1/alpha = 17.5 a protected universal axion would have f_a = 3.1e16 GeV, 0.18 neV and photon coupling 1.3e-19 / GeV, just below the range planned by DMRadio-GUT | numerical, conditional |
| R12170 | A universal axion protected only by thirds weighs about 4 keV at 1e8 GeV and overproduces dark matter unless its first angle is below about 3e-6 | heuristic |
| R12171 | The fourth state of step three is universal but does not explain the absence of a neutron dipole in M56: no prediction and no conflict by itself | verdict |

R12172 a R12179 quedan libres.

**Mapa.** M56: **candidata**, sin cambio; se añade a su lista de problemas abiertos la ausencia de CP en la fuerza fuerte.

## 9. Siguiente paso exacto

Una pregunta corta sobre M45, que ya tiene Z4R exacta. ¿Hay valores con D = 0 que conserven a la vez Z4R y los tercios? Si los hay, W gira en 1/6 y el empujón baja a m⁸ / M_P⁴. A 10⁷ GeV eso da una milésima de lo permitido, y a 10⁸ GeV lo supera en 10⁵ (unidad M_P; con la escala de la cuerda falla ya a 10⁷). Si no los hay, el axión universal queda cerrado para esta línea y conviene mirar la salida sin axión: CP exacta en la cuerda, rota solo por los valores.
